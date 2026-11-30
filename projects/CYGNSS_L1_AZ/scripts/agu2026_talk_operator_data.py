"""Cache the arrays behind the AGU 2026 talk's operator figure (slide 3).

Runs the loading cells of notebooks/cygl1_operator_story_figure.ipynb unchanged (needs the private CYGNSS_operator / IGOT code),
with its output and temporary-DEM folders redirected, and saves what the figure needs to output/agu2026_talk/operator_panels.npz.
Usage (needs GDAL): /Users/amfox/mamba/envs/cygnss/bin/python scripts/agu2026_talk_operator_data.py <temporary folder>
"""
import json, sys
from pathlib import Path

PROJ = Path(__file__).resolve().parents[1]
tmp = Path(sys.argv[1]).resolve(); tmp.mkdir(parents=True, exist_ok=True)
out = PROJ / "output" / "agu2026_talk"; out.mkdir(parents=True, exist_ok=True)

cells = json.loads((PROJ / "notebooks" / "cygl1_operator_story_figure.ipynb").read_text())["cells"]
src = {i: "".join(c["source"]) for i, c in enumerate(cells) if c["cell_type"] == "code"}
for old, new in (('OUT_DIR = GA_PROJ / "output/operator_story_20201116_0000z"', f'OUT_DIR = Path(r"{tmp}") / "story"'),
                 ('TEMP_DEM_ROOT = Path("/private/tmp/cygl1_operator_story_dem")', f'TEMP_DEM_ROOT = Path(r"{tmp}") / "dem"')):
    assert src[1].count(old) == 1, old
    src[1] = src[1].replace(old, new)

g = {"__name__": "story_cells"}
for i in (1, 3, 5):
    exec(compile(src[i], f"story_cell{i}", "exec"), g)
# tile_boxes() only
code = src[9]; a = code.index("def tile_boxes"); b = code.index("def draw_tiles")
exec(compile(code[a:b], "story_tile_boxes", "exec"), g)

np, f, meta = g["np"], g["fields"]["err275"], g["meta"]
p = f["product"]; idx = np.asarray(p["tile_indices0"], int)
boxes = g["tile_boxes"](f["mapping"]); bt = np.array(sorted(boxes))
step = 2                                                   # every second pixel is plenty for a slide
frac = f["contrib_pix"] / f["H"]
assert abs(np.nansum(frac) - 1) < 1e-6
# Which of the 15 crop bins each pixel contributes most to (same kernel function as compute_waf_kernel; bins overlap)
from cygnss_operator.operator_api import _bin_kernel
cache, K = g["components"].cache, g["K"]
best, bin_id, total = np.zeros(K.shape), np.full(K.shape, -1, dtype="i1"), np.zeros(K.shape)
for n, (r, c) in enumerate((r, c) for r in range(g["crop"][0].start, g["crop"][0].stop) for c in range(g["crop"][1].start, g["crop"][1].stop)):
    k = _bin_kernel(cache, cache.i_vec[r], cache.j_vec[c]); total += k
    m = k > best; best[m] = k[m]; bin_id[m] = n
assert np.allclose(total, K, rtol=1e-10, atol=0), "the 15 bin kernels do not add up to K"
share = best[K > 0] / K[K > 0]
print("15 bins sum to K; median share of a pixel's kernel from its main bin: %.0f%%" % (100 * np.median(share)))
# pixel weights c_p sum to C_t in each tile, and sum_t C_t R_t = H
cp, mp = f["coeff_pix"], f["mapping"]; okp = np.isfinite(cp)
Ct = np.bincount(mp[okp], weights=cp[okp], minlength=f["C_t"].size)
has = np.isfinite(f["C_t"])
assert np.allclose(Ct[has], f["C_t"][has], rtol=1e-9) and np.all(Ct[~has] == 0)
assert np.isclose(np.nansum(f["C_t"] * f["R_t"]), f["H"], rtol=1e-9)
# F = fixed IGOT scattering factor (geometry, slope, small-scale loss) x tile vegetation; c_p = scale x K x F
F = g["sigma_factor"] * g["paint"](f["A_t"], mp)
kf, big = g["domain_scale"] * K[okp] * F[okp], cp[okp] > 1e-300      # below this, floats lose precision (subnormal)
assert np.allclose(kf[big], cp[okp][big], rtol=1e-12, atol=0) and kf[~big].max() < 1e-299
F_ref = np.nanpercentile(F[okp & (F > 0)], 99.5)
print("c_p = K x F (times a constant), c_p sums to C_t, and sum C_t R_t = H")
np.savez_compressed(
    out / "operator_panels.npz", ddm=g["components"].observed_ddm, crop=[g["crop"][0].start, g["crop"][0].stop, g["crop"][1].start, g["crop"][1].stop],
    extent=g["dem_extent"], dem=g["dem"][::step, ::step], contrib=frac[::step, ::step].astype("f4"),
    coeff=(cp / np.nanmax(cp))[::step, ::step].astype("f4"), F=(F / F_ref)[::step, ::step].astype("f4"), R_t=f["R_t"], C_t=f["C_t"], sp=[meta["sp_lon"], meta["sp_lat"]],
    bin_id=bin_id[::step, ::step], kernel=(K / K.max())[::step, ::step].astype("f4"),
    box_tile=bt, box=np.array([boxes[t] for t in bt]), support=idx, share=f["share_t"], dsfmc=f["tv"]["sfmc_response"],
    owner=int(idx[np.argmax(p["coefficient_weights"])]), y_db=p["observed_y_db"], h_db=10 * np.log10(f["H"]),
    time=str(meta["ddm_time"]), sc=int(meta["sc_num"]), inc=float(g["components"].incidence_angle_deg))
print("saved", out / "operator_panels.npz", "| y %.2f dB, H %.2f dB, owner share %.0f%%" %
      (p["observed_y_db"], 10 * np.log10(f["H"]), 100 * np.nanmax(f["share_t"])))
