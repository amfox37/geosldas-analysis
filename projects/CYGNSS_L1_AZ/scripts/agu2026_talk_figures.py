"""Figures and slide mockup for the AGU 2026 talk "Reflections versus Retrievals" (10 min including questions).

Made for a 20 x 11.25 in slide: insert every figure at 100%. The layout code works at 13.33 x 7.5 in (same 16:9 shape), and
every file is saved SCALE = 1.5 times larger, so 18 pt in the code is 27 pt on the slide. PNG (300 dpi) and PDF files and
mockup.pdf go in output/agu2026_talk/v4/, with final sizes in figure_sizes.csv. Numbers are recomputed from local products
and checked against the project reports. operator_panels.npz comes from agu2026_talk_operator_data.py.
Usage: /Users/amfox/mamba/envs/regrid/bin/python scripts/agu2026_talk_figures.py
"""
import warnings
from pathlib import Path
import numpy as np, pandas as pd, xarray as xr
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.collections import PolyCollection
from matplotlib.patches import FancyBboxPatch, Rectangle
import cartopy.crs as ccrs, cartopy.feature as cfeature
import fitz                                   # PyMuPDF, to enlarge the PDFs as vectors
from PIL import Image
from scipy.io import loadmat

warnings.filterwarnings("ignore", message="Mean of empty slice")
PROJ = Path(__file__).resolve().parents[1]
DATA = PROJ / "output" / "agu2026_talk"
OUT = DATA / "v4"; OUT.mkdir(parents=True, exist_ok=True)
STATS = PROJ / "output" / "cygl1_fixedop_2020_2022_stats"
ISMN = PROJ / "output" / "ismn_fixedop_20200101_20221231"
BD = PROJ / "output" / "benefit_drivers"
C = {"L1": "#D55E00", "L3": "#0072B2", "SMAP": "#009E73"}                 # project colours (Okabe-Ito)
TAG = {"L1": "full_xc015_coh040216_fixedop", "L3": "l3_fixedop", "SMAP": "smap_fixedop"}
INK, GREY = "#222222", "#6b6b6b"
TERM = {"K": "#33658a", "F": "#7b3294", "c": "#555555", "R": C["L1"]}      # operator terms: same colours on slides 4 and 5
NB = 4000
plt.rcParams.update({"font.family": "Arial", "font.size": 18, "axes.titlesize": 19, "axes.labelsize": 18, "xtick.labelsize": 16,
                     "ytick.labelsize": 16, "legend.fontsize": 16, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.linewidth": 1.2, "pdf.fonttype": 42, "mathtext.fontset": "custom", "mathtext.rm": "Arial",
                     "mathtext.it": "Arial:italic", "mathtext.bf": "Arial:bold"})
SIZES = {}                                      # layout sizes; multiply by SCALE for the size on the slide
SLIDE, SCALE = (20.0, 11.25), 1.5

def save(fig, name):
    fig.canvas.draw()
    W, H = fig.get_size_inches() * fig.dpi
    for t in fig.findobj(matplotlib.text.Text):
        if t.get_visible() and t.get_text().strip():
            b = t.get_window_extent()
            assert b.x0 > -2 and b.y0 > -2 and b.x1 < W + 2 and b.y1 < H + 2, (name, "text outside figure", t.get_text())
    w, h = fig.get_size_inches(); final = (w * SCALE, h * SCALE)
    png, pdf = OUT / f"{name}.png", OUT / f"{name}.pdf"
    fig.savefig(png, dpi=300 * SCALE, facecolor="white", pil_kwargs={"dpi": (300, 300)})       # more pixels, still tagged 300 dpi
    fig.savefig(pdf, dpi=300 * SCALE, facecolor="white"); enlarge_pdf(pdf, final)
    with Image.open(png) as im:
        assert all(abs(px / d - f) < 0.01 for px, d, f in zip(im.size, im.info["dpi"], final)), (name, im.size, im.info["dpi"], final)
    SIZES[name] = (w, h); plt.close(fig)
    print("wrote", name, "%.2f x %.2f in on the slide" % final)

def enlarge_pdf(path, size_in):
    """Put each page on a page of size_in (inches), keeping vectors and text."""
    with fitz.open(path) as src, fitz.open() as out:
        for k in range(len(src)):
            page = out.new_page(width=size_in[0] * 72, height=size_in[1] * 72)
            page.show_pdf_page(page.rect, src, k)
        data = out.tobytes(garbage=4, deflate=True)
    path.write_bytes(data)
    with fitz.open(path) as chk:
        assert all(abs(p.rect.width / 72 - size_in[0]) < 0.01 and abs(p.rect.height / 72 - size_in[1]) < 0.01 for p in chk), path

def close(a, b, tol, what):
    assert abs(a - b) <= tol, f"{what}: {a} vs report {b}"

# ---------------------------------------------------------------- data
tab = pd.read_csv(BD / "analysis_table.csv")
tiles = pd.read_csv(STATS / "tile_coords.csv")
area = tab[tab.in_l1_mask.astype(bool)].copy()
assert len(area) == 552
iv = pd.read_csv(BD / "discover" / "tc_iv_per_tile.csv").set_index("tile_axis_index")
area = area.join(iv[["i_indg", "j_indg"]], on="tile_axis_index")

def stats(kind, arm):
    pre = "DA_paired" if kind == "DA" else "OL_paired_monitor_xmask"
    return xr.open_dataset(STATS / "stats" / f"temporal_stats_{pre}_{TAG[arm]}_20200101_20221231.nc4")

GROUP = {"SMAP Tb": [4, 5, 6, 7], "SMOS Tb": [0, 1, 2, 3], "ASCAT": [8, 9, 10]}

def pooled_sd(ds, s, idx):
    n, mu, sd = (np.asarray(ds[v].values[idx, s], float) for v in ("N_data", "OmF_mean", "OmF_stdv"))
    ok = (n > 0) & np.isfinite(mu) & np.isfinite(sd)
    n, mu, sd = n[ok], mu[ok], sd[ok]; m = (n * mu).sum() / n.sum()
    return np.sqrt((n * (sd ** 2 + mu ** 2)).sum() / n.sum() - m ** 2)

omf = {}
for arm in TAG:
    da, ol = stats("DA", arm), stats("OL", arm)
    for g, sp in GROUP.items():
        omf[arm, g] = np.mean([100 * (pooled_sd(da, s, area.tile_axis_index.values) / pooled_sd(ol, s, area.tile_axis_index.values) - 1) for s in sp])
for (arm, g), v in {("L1", "SMAP Tb"): -1.66, ("L1", "SMOS Tb"): -1.35, ("L1", "ASCAT"): 3.21,
                    ("L3", "SMAP Tb"): -1.76, ("L3", "SMOS Tb"): -1.36, ("L3", "ASCAT"): -4.24}.items():
    close(omf[arm, g], v, 0.011, f"O-F {arm} {g}")
print("O-F, L1 area:", {k: round(v, 2) for k, v in omf.items()})

# in situ: same selection as paper Fig. 9
st = pd.read_csv(ISMN / "ismn_skill_stations.csv")
cnt = pd.read_csv(ISMN / "tile_l1_obs_count_2020_2022.csv").set_index("tile_index").n_l1_obs
st = st[st.tile_index.map(cnt) >= 100]

def insitu(dom, arm, metric="R", seed=1):
    w = st[st.domain == dom].pivot_table(index=["station_key", "tile_index"], columns="run", values=metric).dropna()
    d = w[{"L1": "L1coh"}.get(arm, arm)] - w["OL"]
    g = [x.to_numpy() for _, x in d.groupby(level="tile_index")]
    rng = np.random.default_rng(seed)
    b = [np.concatenate([g[k] for k in rng.integers(0, len(g), len(g))]).mean() for _ in range(NB)]
    return d.mean(), *np.percentile(b, [2.5, 97.5]), np.array([x.mean() for x in g]), len(d)
INS = {(dom, a): insitu(dom, a) for dom in ("surface", "rz") for a in C}
for k, v in {("rz", "L1"): 0.0435, ("rz", "L3"): 0.0117, ("rz", "SMAP"): 0.0661, ("surface", "L1"): 0.0066,
             ("surface", "L3"): 0.0045, ("surface", "SMAP"): 0.0672}.items():
    close(INS[k][0], v, 1e-4, f"in situ {k}")
assert (INS["rz", "L1"][3] > 0).sum() == 17 and len(INS["rz", "L1"][3]) == 19

def block_ci(values, block, stat, seed=1):
    ok = np.isfinite(values).all(axis=0); v, b = values[:, ok], np.asarray(block)[ok]
    groups = [np.flatnonzero(b == u) for u in pd.unique(b)]
    rng = np.random.default_rng(seed)
    boot = [stat(v[:, np.concatenate([groups[k] for k in rng.integers(0, len(groups), len(groups))])]) for _ in range(NB)]
    return stat(v), *np.percentile(boot, [2.5, 97.5]), int(ok.sum())

# other satellite references, 2 x 2 degree blocks (as in the IV/TC report)
b2 = (np.floor(area.com_lat / 2) * 1000 + np.floor(area.com_lon / 2)).to_numpy()
REF = [("ascat", "ASCAT", "d_iv_R_ascatH121_{}_minus_OL"), ("smap", "SMAP L3", "d_iv_R_smapL3_{}_minus_OL"),
       ("tc", "Triple collocation", "d_tc_R2mod_{}_minus_OL")]
SAT = {}
for key, _, col in REF:
    for arm in ("L1", "L3"):
        x = iv.loc[area.tile_axis_index, col.format(arm)].to_numpy()[None, :]
        SAT[key, arm] = block_ci(x, b2, lambda v: v[0].mean())
for k, v in {("smap", "L1"): 0.0008, ("smap", "L3"): 0.0208, ("ascat", "L1"): -0.0025, ("ascat", "L3"): 0.0147,
             ("tc", "L1"): -0.0070, ("tc", "L3"): 0.0349}.items():
    close(SAT[k][0], v, 1e-4, f"satellite {k}")
print("other satellites:", {k: tuple(np.round(v, 4)) for k, v in SAT.items()})

# per-tile SMAP Tb change, grouped by how well CYGNSS tracks the model soil moisture
def tile_pct(arm, sp, nmin=50):
    d, o = stats("DA", arm), stats("OL", arm)
    D, O, n = d.OmF_stdv.values[:, sp], o.OmF_stdv.values[:, sp], d.N_data.values[:, sp]
    with np.errstate(all="ignore"):
        return np.nanmean(np.where((n >= nmin) & (O > 0), 100 * (D - O) / O, np.nan), axis=1)
for arm in ("L1", "L3"):
    area["smap_" + arm] = tile_pct(arm, GROUP["SMAP Tb"])[area.tile_axis_index.values]
b3 = (area.i_indg // 3 * 10000 + area.j_indg // 3).to_numpy()
def by_third(col):
    third = np.digitize(area[col], area[col].quantile([1 / 3, 2 / 3]).values); out = {}
    for k in range(3):
        sel = third == k; v = np.vstack([area.smap_L1, area.smap_L3])[:, sel]
        for name, f in (("L1", lambda x: np.median(x[0])), ("L3", lambda x: np.median(x[1])), ("diff", lambda x: np.median(x[0] - x[1]))):
            out[k, name] = block_ci(v, b3[sel], f)
    return out
# Published grouping: Spearman(raw O, operator soil-moisture term). Reproduced as a check only.
for k, v in {(0, "L1"): 0.07, (2, "L1"): -2.01, (0, "L3"): -1.83, (2, "L3"): -0.35}.items():
    close(by_third("op_rs_smterm")[k][0], v, 0.011, f"published third {k}")
# Shown in the talk: Spearman(raw O, own-tile open-loop surface soil moisture). No operator is involved; it ranks the tiles
# almost the same way (rank correlation 0.94), so the result is about the observations and model, not operator quality.
AGREE = "op_rs_sm_own"
assert round(area["op_rs_smterm"].corr(area[AGREE], method="spearman"), 2) == 0.94
TER = by_third(AGREE)
print("thirds by CYGNSS-model agreement:", {k: tuple(np.round(v, 2)) for k, v in TER.items()})

# ---------------------------------------------------------------- helpers
def edges(c):
    c = np.unique(np.round(np.asarray(c, float), 4)); m = 0.5 * (c[:-1] + c[1:])
    return c, np.r_[2 * c[0] - m[0], m, 2 * c[-1] - m[-1]]
XC, XE = edges(tiles.com_lon); YC, YE = edges(tiles.com_lat)

def base_map(fig, rect, extent=(-118.0, -106.2, 29.4, 38.4)):
    ax = fig.add_axes(rect, projection=ccrs.PlateCarree()); ax.set_extent(extent, crs=ccrs.PlateCarree())
    for feat, lw in ((cfeature.STATES, 0.8), (cfeature.BORDERS, 1.2), (cfeature.COASTLINE, 1.0)):
        ax.add_feature(feat.with_scale("50m"), linewidth=lw, edgecolor="0.25", facecolor="none", zorder=3)
    return ax

def fill(ax, lon, lat, val, **kw):
    ix, iy = np.searchsorted(XC, np.round(lon, 4)), np.searchsorted(YC, np.round(lat, 4))
    pc = PolyCollection([[(XE[i], YE[j]), (XE[i + 1], YE[j]), (XE[i + 1], YE[j + 1]), (XE[i], YE[j + 1])] for i, j in zip(ix, iy)],
                        transform=ccrs.PlateCarree(), linewidths=0, **kw)
    if val is not None:
        pc.set_array(np.ma.masked_invalid(np.asarray(val, float)))
    ax.add_collection(pc); return pc

# ---------------------------------------------------------------- slide 2: published Level-3 result
# Fox, Reichle and Liu (2026, JHM, doi:10.1175/JHM-D-26-0035.1), Fig. 6; same files, masks and averaging as
# cygnss_da_combined_revised_paper_figures.ipynb (cells 35-43). Blue = better here, as elsewhere in this talk (red in the paper).
def published_l3():
    src = PROJ.parent / "cygnss_da" / "notebooks" / "cygnss_da_combined_inputs"
    a, b = (loadmat(src / f"ASCL4_SMOSIC_{r}_M36_cd_TC_stats_201808_202405.mat", squeeze_me=True) for r in ("OLv8", "DAv8"))
    def clamp(x):
        x = x.astype(float).copy(); x[(x <= 0) | ~np.isfinite(x)] = np.nan; x[x > 1] = 1.0; return x
    ok = (a["N_sm"] >= 50) & (b["N_sm"] >= 50)
    for k in ("R2_TC_mod", "sigma2_mod"):
        ok &= np.isfinite(a[k]) & np.isfinite(b[k])
    dr2 = np.where(ok, clamp(b["R2_TC_mod"]) - clamp(a["R2_TC_mod"]), np.nan)
    s0, s1 = a["sigma2_mod"], b["sigma2_mod"]
    good = ok & (s0 > max(1e-8, np.nanpercentile(s0, 10)))
    red = np.full(s0.shape, np.nan); red[good] = 100 * (1 - s1[good] / s0[good])
    close(np.nanmean(dr2), 0.036, 0.0005, "published dR2"); close(np.nanmean(red), 21.9, 0.05, "published error variance")
    improved = 100 * np.mean(dr2[np.isfinite(dr2)] > 0); assert 73 < improved < 79
    from scipy.spatial import cKDTree
    dist, idx = cKDTree(np.c_[a["lons"], a["lats"]]).query(np.c_[area.com_lon, area.com_lat])
    assert dist.max() < 0.25 and len(set(idx)) == len(idx)
    print(f"published L3 run on our L1 area ({len(idx)} tiles): dR2 {np.nanmean(dr2[idx]):+.3f} (n={np.isfinite(dr2[idx]).sum()}), "
          f"error variance {-np.nanmean(red[idx]):.1f}% (n={np.isfinite(red[idx]).sum()}); globally {improved:.1f}% of cells improve in R2")
    return a["lons"], a["lats"], red

def fig_published():
    lon, lat, red = published_l3()
    xs, ys = np.unique(np.round(lon, 4)), np.unique(np.round(lat, 4))
    assert xs.size == 964 and ys.size == 406
    grid = np.full((ys.size, xs.size), np.nan)
    grid[np.searchsorted(ys, np.round(lat, 4)), np.searchsorted(xs, np.round(lon, 4))] = red
    W, H = 12.4, 4.55
    fig = plt.figure(figsize=(W, H))
    ax = fig.add_axes([0.005, 0.185, 0.99, 0.80], projection=ccrs.PlateCarree()); ax.set_extent([-125, 165, -40, 40], crs=ccrs.PlateCarree())
    ax.add_feature(cfeature.LAND.with_scale("110m"), facecolor="0.87", zorder=0); ax.add_feature(cfeature.COASTLINE.with_scale("110m"), linewidth=0.8, zorder=3)
    pc = ax.pcolormesh(xs, ys, np.ma.masked_invalid(grid), cmap="RdBu", vmin=-75, vmax=75, shading="nearest", transform=ccrs.PlateCarree(), rasterized=True, zorder=1)
    ax.add_patch(Rectangle((-118, 29), 12, 11, fill=False, ec=C["L1"], lw=4, transform=ccrs.PlateCarree(), zorder=6))
    ax.annotate("Our Level-1\nstudy area", xy=(-112, 29), xytext=(-105, 3), ha="center", va="center", fontsize=17, fontweight="bold",
                color=C["L1"], arrowprops=dict(arrowstyle="-", lw=2.5, color=C["L1"]), zorder=7)
    cb = fig.colorbar(pc, cax=fig.add_axes([0.28, 0.145, 0.44, 0.035]), orientation="horizontal", extend="both", ticks=[-50, 0, 50])
    cb.ax.tick_params(labelsize=14, pad=2)
    cb.set_label("Reduction in soil moisture error variance (%; blue: better)", fontsize=16, labelpad=1)
    save(fig, "slide02_published_l3")

# ---------------------------------------------------------------- slide 3: L1 and L3 pathways
def fig_paths():
    W, H = 12.3, 4.4
    fig = plt.figure(figsize=(W, H)); ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, W); ax.set_ylim(0, H); ax.axis("off")
    def box(x, y, w, text, col, face="white", h=1.15):
        ax.add_patch(FancyBboxPatch((x, y - h / 2), w, h, boxstyle="round,pad=0,rounding_size=0.12", fc=face, ec=col, lw=2.5))
        ax.text(x + w / 2, y, text, ha="center", va="center", fontsize=17, linespacing=1.2)
    def arrow(p, q, col):
        ax.annotate("", xy=q, xytext=p, arrowprops=dict(arrowstyle="-|>", lw=3, color=col, mutation_scale=22, shrinkA=0, shrinkB=0))
    y3, y1 = 3.2, 1.1
    box(0.15, 2.15, 2.1, "CYGNSS\ndelay-Doppler\nmap", GREY, "#f2f2f2", 1.5)
    arrow((2.25, 2.45), (3.2, y3), C["L3"]); arrow((2.25, 1.85), (3.2, y1), C["L1"])
    box(3.2, y3, 2.7, "Retrieval\n(UCAR/CU)", C["L3"]); arrow((5.9, y3), (6.7, y3), C["L3"])
    box(6.7, y3, 2.5, "Soil moisture\n(Level 3)", C["L3"])
    box(3.2, y1, 2.7, "Reflectivity, 3×5 bins\n(Level 1)", C["L1"])
    box(6.7, y1, 2.5, "Compare with\nH(model state)", C["L1"], "#fff1e6"); arrow((5.9, y1), (6.7, y1), C["L1"])
    box(10.0, 2.15, 2.15, "GEOS LDAS\nensemble\nKalman filter", GREY, "#f2f2f2", 1.5)
    arrow((9.2, y3), (10.0, 2.5), C["L3"]); arrow((9.2, y1), (10.0, 1.8), C["L1"])
    ax.text(3.2, 4.08, "Retrievals: the physics is in the retrieval", color=C["L3"], fontsize=18, fontweight="bold", va="center")
    ax.text(3.2, 0.22, "Reflections: the physics is in the observation operator", color=C["L1"], fontsize=18, fontweight="bold", va="center")
    save(fig, "slide03_l1_vs_l3_paths")

# ---------------------------------------------------------------- slide 4: IGOT physics
# As coded in IGOT comp_sigma0 (Melebari et al. 2023, eqs. 46-47) with vegetation applied per tile in production.
# Roughness values: run_config.ini of the bundled production group (sig_slope_deg = 0.4, sig_short = 0.01 m).
def fig_igot():
    W, H = 12.4, 4.75
    fig = plt.figure(figsize=(W, H)); ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, W); ax.set_ylim(0, H); ax.axis("off")
    ax.text(0.08, 4.56, "IGOT: Improved Geometric Optics with Topography. Melebari et al. (2023), Remote Sens., doi:10.3390/rs15071880",
            fontsize=14, va="center", color="#444444")
    y = 3.55
    ax.text(0.08, y, r"$H = 10\,\log_{10}\,\Sigma$", fontsize=21, va="center")
    ax.text(1.62, y - 0.40, "pixels", fontsize=13, va="center", ha="center", color=GREY)
    items = [(1.40, r"$K$", "Footprint", "K"), (1.25, r"$A$", "Vegetation", "F"), (1.25, r"$G$", "Geometry", "F"), (1.50, r"$P(\mathrm{slope})$", "Slope match", "F"),
             (1.75, r"$e^{-(q_z\sigma_S)^2}$", "Small-scale loss", "F"), (1.60, r"$\Gamma(m_v)=R_t$", "Soil reflectivity", "R")]
    x, pos = 2.10, []
    for i, (w, sym, lab, key) in enumerate(items):
        ax.add_patch(FancyBboxPatch((x, y - 0.36), w, 0.72, boxstyle="round,pad=0,rounding_size=0.1", lw=2.8, ec=TERM[key],
                                    fc="#fff1e6" if key == "R" else "white"))
        ax.text(x + w / 2, y, sym, ha="center", va="center", fontsize=20 if key != "R" else 18)
        ax.text(x + w / 2, y - 0.54, lab, ha="center", va="center", fontsize=15, color=TERM[key], fontweight="bold")
        if i:
            ax.text(x - 0.125, y, "×", ha="center", va="center", fontsize=20)
        pos.append((x, x + w)); x += w + 0.25
    def bracket(x0, x1, yb, text, col, down=True):
        d = 0.09 if down else -0.09
        ax.plot([x0, x0, x1, x1], [yb + d, yb, yb, yb + d], color=col, lw=2.2, solid_joinstyle="miter")
        ax.text((x0 + x1) / 2, yb - 0.18 if down else yb + 0.16, text, ha="center", va="center", fontsize=16, color=col, fontweight="bold")
    bracket(pos[1][0], pos[5][1], 4.03, "σ$_0$ : surface scattering", INK, down=False)
    bracket(pos[1][0], pos[4][1], 2.74, "F : fixed part of the scattering", TERM["F"])
    bracket(pos[0][0], pos[4][1], 2.30, "c$_p$ = K × F : pixel weight, fixed for each observation", TERM["c"])
    ax.text(sum(pos[5]) / 2, 2.60, "one per tile;\nchanges with model", ha="center", va="center", fontsize=14, color=TERM["R"], linespacing=1.15)
    # three roughness scales (sketches, not to scale)
    t = np.linspace(0, 1, 400)
    prof = [0.24 * np.sin(2 * np.pi * 1.1 * t + 0.4) + 0.10 * np.sin(2 * np.pi * 2.7 * t),
            0.16 * (t - 0.5) + 0.06 * np.sin(2 * np.pi * 4 * t) + 0.035 * np.sin(2 * np.pi * 7.3 * t + 1),
            0.06 * np.sin(2 * np.pi * 13 * t) + 0.045 * np.sin(2 * np.pi * 21 * t + 0.7)]
    text = [("Terrain: ~30 m DEM", "sets delay (in K) and slope (in P)"), ("Slopes below the DEM: 0.4°", "sets the spread in P(slope)"),
            ("Microwave scale: 1 cm", "σ$_S$ in the small-scale loss")]
    ax.text(0.08, 1.74, "Three roughness scales", fontsize=17, fontweight="bold", va="center")
    for k, (q, (head, note)) in enumerate(zip(prof, text)):
        x0 = 0.45 + 4.1 * k; base = 1.13; xs, q = x0 + 0.4 + 2.5 * t, 0.75 * q
        ax.fill_between(xs, base - 0.30, base + q, color="#d9c7a8", lw=0); ax.plot(xs, base + q, color="#6b4e1f", lw=2.3)
        ax.text(x0 + 1.65, 0.60, head, ha="center", va="center", fontsize=16, fontweight="bold")
        ax.text(x0 + 1.65, 0.24, note, ha="center", va="center", fontsize=14, color="#444444")
    save(fig, "slide04_igot")

# ---------------------------------------------------------------- slide 5: operator
def fig_operator():
    z = np.load(DATA / "operator_panels.npz"); ext = z["extent"]
    W, H = 12.7, 3.45; sz, y0 = 1.78, 0.82
    XL, YL = (-114.11, -113.30), (33.67, 34.34)                  # same (about square) area in all five maps
    fig = plt.figure(figsize=(W, H))
    left = [0.36 + k * 2.08 for k in range(6)]
    axes = [fig.add_axes([x / W, y0 / H, sz / W, sz / H]) for x in left]
    boxes = dict(zip(z["box_tile"].tolist(), z["box"])); owner = int(z["owner"])
    vis = {t: (max(w, XL[0]), min(e, XL[1]), max(so, YL[0]), min(n, YL[1])) for t, (w, e, so, n) in boxes.items()
           if e > XL[0] and w < XL[1] and n > YL[0] and so < YL[1]}                      # visible part of each tile
    # one colour per bin: hue = Doppler, lightness = delay
    hues = [matplotlib.colors.to_rgb(c) for c in ("#3b5bdb", "#0b9e8e", "#e0a800", "#e8590c", "#a61e8f")]
    bins = np.array([[(1 - f) * np.array(h) + f for h in hues] for f in (0.0, 0.33, 0.62)]).reshape(15, 3)
    # 1. DDM in grey with the 15 bins in colour
    d = np.where(z["ddm"] > 0, z["ddm"], np.nan); a = axes[0]
    a.imshow(10 * np.log10(d), origin="lower", cmap="Greys", aspect="auto", vmin=-45, vmax=-15)
    r0, r1, c0, c1 = z["crop"]
    for n in range(15):
        a.add_patch(Rectangle((c0 + n % 5 - 0.5, r0 + n // 5 - 0.5), 1, 1, fc=bins[n], ec="white", lw=0.8))
    a.add_patch(Rectangle((c0 - 0.5, r0 - 0.5), c1 - c0, r1 - r0, fill=False, ec=INK, lw=2.5))
    a.set_xlabel("Doppler", fontsize=15, labelpad=3); a.set_ylabel("Delay", fontsize=15, labelpad=1)
    # 2. each ground pixel in the colour of its main bin
    rgba = np.zeros(z["bin_id"].shape + (4,)); on = z["bin_id"] >= 0
    rgba[on, :3] = bins[z["bin_id"][on]]; rgba[on, 3] = 1
    for a in axes[1:4]:
        a.imshow(z["dem"], extent=ext, origin="upper", aspect="auto", cmap="Greys", alpha=0.45)
    axes[1].imshow(rgba, extent=ext, origin="upper", aspect="auto", interpolation="nearest")
    # 3. fixed IGOT scattering F, 4. pixel weights c_p = K x F (they sum to C_t); both on a log scale
    logs = []
    for a, key in ((axes[2], "F"), (axes[3], "coeff")):
        v = np.log10(np.where(z[key] > 0, z[key], np.nan))
        logs.append(a.imshow(np.ma.masked_invalid(np.where(v > -3, np.minimum(v, 0), np.nan)), extent=ext, origin="upper", aspect="auto",
                             interpolation="nearest", cmap="magma", vmin=-3, vmax=0))
    # 5. tile reflectivity R_t, 6. share of the sum
    def tile_fill(a, vals, cmap, lo, hi, only=None):
        norm = matplotlib.colors.Normalize(lo, hi)
        for t, (w, e, so, n) in boxes.items():
            if (only is None or t in only) and np.isfinite(vals[t]):
                a.add_patch(Rectangle((w, so), e - w, n - so, fc=plt.get_cmap(cmap)(norm(vals[t])), ec="none", zorder=1))
        return matplotlib.cm.ScalarMappable(norm, cmap)
    rv = np.array([z["R_t"][t] for t in vis]); rv = rv[np.isfinite(rv)]
    rlo, rhi = np.floor(rv.min() * 50) / 50, np.ceil(rv.max() * 50) / 50
    im5 = tile_fill(axes[4], z["R_t"], "YlGnBu", rlo, rhi)
    share = 100 * z["share"]; sup = set(z["support"].tolist())
    tile_fill(axes[5], share, "Blues", 0, 100, sup)
    for t in sup & set(vis):
        if share[t] >= 1:
            w, e, so, n = vis[t]
            axes[5].text((w + e) / 2, (so + n) / 2, f"{share[t]:.0f}%", ha="center", va="center", fontsize=16, zorder=8,
                         fontweight="bold" if t == owner else "normal", color="white" if share[t] > 50 else INK)
    for a in axes[1:]:
        for t, (w, e, so, n) in boxes.items():
            a.add_patch(Rectangle((w, so), e - w, n - so, fill=False, ec=INK, lw=3.0 if t == owner else 0.7, zorder=6 if t == owner else 4))
        a.set_xlim(*XL); a.set_ylim(*YL)
    for a in axes[1:4]:
        a.plot(*z["sp"], "x", color=INK, ms=8, mew=2.2, zorder=7)
    heads = [("DDM", "15 bins", INK), ("K", "Footprint", TERM["K"]), ("F", "Fixed scattering", TERM["F"]), ("c$_p$", "Pixel weight", TERM["c"]),
             ("R$_t$", "Soil reflectivity", TERM["R"]), ("C$_t$R$_t$", "Share of sum", INK)]
    mid = lambda k: (left[k] + sz / 2) / W
    for k, (a, (sym, name, col)) in enumerate(zip(axes, heads)):
        a.set_xticks([]); a.set_yticks([])
        fig.text(mid(k), (y0 + sz + 0.60) / H, sym, fontsize=20, fontweight="bold", color=col, ha="center", va="center")
        fig.text(mid(k), (y0 + sz + 0.22) / H, name, fontsize=16, color=col, ha="center", va="center")
        for sp in a.spines.values():
            sp.set_visible(True); sp.set_linewidth(3.5 if 0 < k < 5 else 1.0); sp.set_edgecolor(col); sp.set_zorder(10)
    fig.text(mid(1), 0.42 / H, "same colours as DDM\n(main bin shown)", fontsize=13, ha="center", va="center", color="#444444", linespacing=1.2)
    fig.text(mid(5), 0.42 / H, "H(x) =\n10 log$_{10}$ ΣC$_t$R$_t$", fontsize=14, ha="center", va="center", color="#444444", linespacing=1.25)
    rt = [rlo, (rlo + rhi) / 2, rhi]
    for k, im, ticks, labels, name, col in ((2, logs[0], [-3, -1.5, 0], ["0.001", "0.03", "1"], "relative", TERM["F"]),
                                            (3, logs[1], [-3, -1.5, 0], ["0.001", "0.03", "1"], "tile sum = C$_t$", TERM["c"]),
                                            (4, im5, rt, [f"{v:.2f}" for v in rt], "changes with model", TERM["R"])):
        cb = fig.colorbar(im, cax=fig.add_axes([(left[k] + 0.08) / W, 0.62 / H, (sz - 0.16) / W, 0.10 / H]), orientation="horizontal")
        cb.set_ticks(ticks, labels=labels); cb.ax.tick_params(labelsize=13, pad=1)
        cb.set_label(name, fontsize=14, labelpad=0, color=col, fontweight="bold")
    for k, sym in enumerate("›×=×="):
        fig.text(((left[k] + sz) + left[k + 1]) / 2 / W, (y0 + sz / 2) / H, sym, fontsize=28 if sym == "›" else 26, ha="center", va="center",
                 color=GREY if sym == "›" else INK, fontweight="normal" if sym == "›" else "bold")
    save(fig, "slide05_operator")

# ---------------------------------------------------------------- slide 6: domain
def fig_domain():
    W, H = 6.4, 5.5
    fig = plt.figure(figsize=(W, H))
    ax = base_map(fig, [0.02, 0.17, 0.96, 0.81], (-118.2, -105.8, 29.0, 40.1))
    # Observations assimilated in the L1 run (after every check). The L1 area used for evaluation is still set by the
    # unscreened counts (tab.n_l1_obs >= 100).
    n = np.nan_to_num(stats("DA", "L1").N_data.values[:, 12].astype(float))[tab.tile_axis_index.to_numpy()]; has = n > 0
    close(n.sum(), 370533, 0.5, "assimilated L1 obs on the map")
    inside = n[tab.in_l1_mask.astype(bool).to_numpy()]
    print(f"assimilated L1 obs: {n.sum():.0f} on {has.sum()} tiles; {100 * inside.sum() / n.sum():.1f}% in the 552-tile L1 area, "
          f"where the median is {np.median(inside):.0f} and the minimum is {inside.min():.0f} per tile")
    fill(ax, tab.com_lon[~has], tab.com_lat[~has], None, facecolor="0.88")
    pc = fill(ax, tab.com_lon[has], tab.com_lat[has], n[has], cmap="YlOrBr", norm=matplotlib.colors.Normalize(0, np.percentile(n[has], 98)))
    s = st[st.domain == "surface"].drop_duplicates("station_key"); r = st[st.domain == "rz"].drop_duplicates("station_key")
    lon, lat = ("station_lon", "station_lat") if "station_lon" in st else ("lon", "lat")
    ax.plot(s[lon], s[lat], "o", ms=9, mfc="white", mec=INK, mew=1.5, transform=ccrs.PlateCarree(), zorder=5, label="Surface site")
    ax.plot(r[lon], r[lat], "o", ms=5, mfc=INK, mec=INK, transform=ccrs.PlateCarree(), zorder=6, label="Root-zone site")
    ax.legend(loc="upper left", fontsize=14, framealpha=0.95, handletextpad=0.2)
    cb = fig.colorbar(pc, cax=fig.add_axes([0.14, 0.125, 0.72, 0.028]), orientation="horizontal", extend="max")
    cb.ax.tick_params(labelsize=14); cb.set_label("L1 observations assimilated per tile, 2020–2022", fontsize=15)
    save(fig, "slide06_domain")

# ---------------------------------------------------------------- slide 6: L1 quality checks and selection
# Rules: CYGNSS_operator observation_qc.py and quality_rank(); cygl1_coherency_filter.py; GEOSldas qc_model_based_for_sat_sfmc.
def fig_selection():
    # Counts for one area (the model domain): the reader's picks before and after the coherency screen, then what reaches
    # ObsFcstAna, from the provenance audit on Discover (l1_provenance_audit/REPORT.md, sections 7-8). 1,095 days have data.
    import re
    audit = (PROJ / "l1_provenance_audit" / "results" / "attrib.out").read_text()
    def row(run):
        m = re.search(run + r": reader-selected (\d+) \| footprint leaves domain (\d+) \| no valid scaling clim (\d+) "
                      r"\| other \(model screen\) (\d+) \| in output (\d+)", audit)
        v = [int(x) for x in m.groups()]; assert v[0] - sum(v[1:4]) == v[4], run
        return v
    unscreened, screened = row("DA_L3_fixedop"), row("DA_L1_full_xc015_coh040216_fixedop")
    for arm, v in (("L3", unscreened), ("L1", screened)):                 # same totals as our own GEOSldas statistics
        close(float(np.nansum(stats("DA", arm).N_data.values[:, 12])), v[4], 0.5, f"{arm} L1 obs")
    n = [unscreened[0] / 1095, screened[0] / 1095, screened[4] / 1095]
    assert round(100 * n[1] / n[0]) == 79 and round(100 * n[2] / n[1]) == 80
    W, H = 6.2, 3.65
    fig = plt.figure(figsize=(W, H)); ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, W); ax.set_ylim(0, H); ax.axis("off")
    ax.text(0.05, 3.47, "Choosing the Level-1 observations", fontsize=18, fontweight="bold", color=C["L1"], va="center")
    steps = [("1. Quality checks", "Including <1% water, SNR > 2 dB, incidence < 65°", None),
             ("2. Best one per tile, every 3 h", "Fewest quality flags, then best score", n[0]),
             ("3. Coherency ratio 0.40–2.16", "Both tails have larger errors; 79% kept", n[1]),
             ("4. GEOSldas checks", "Removes rain, snow, near-freezing; 80% kept", n[2])]
    for k, (head, body, count) in enumerate(steps):
        y = 2.46 - 0.81 * k
        ax.add_patch(FancyBboxPatch((0.07, y), 4.72, 0.72, boxstyle="round,pad=0,rounding_size=0.1", fc="white", ec=C["L1"], lw=2))
        ax.text(0.18, y + 0.51, head, fontsize=16, fontweight="bold", va="center")
        ax.text(0.18, y + 0.20, body, fontsize=14, va="center", color="#444444")
        if count is not None:
            ax.text(5.5, y + 0.45, f"~{5 * round(count / 5):.0f}", fontsize=22, fontweight="bold", ha="center", va="center", color=C["L1"])
            ax.text(5.5, y + 0.13, "per day", fontsize=13, ha="center", va="center", color=GREY)
    save(fig, "slide06_l1_selection")

# ---------------------------------------------------------------- slide 7: O-F
def fig_omf():
    W, H = 12.0, 4.6
    fig = plt.figure(figsize=(W, H))
    axL = fig.add_axes([0.085, 0.13, 0.50, 0.70]); axR = fig.add_axes([0.69, 0.13, 0.29, 0.70])
    G = list(GROUP)
    for i, g in enumerate(G):
        for k, arm in enumerate(("L1", "L3")):
            v = omf[arm, g]; x = i + (k - 0.5) * 0.38
            axL.bar(x, v, 0.34, color=C[arm], label=f"{arm} assimilation" if i == 0 else None, zorder=2)
            axL.text(x, v + (0.18 if v > 0 else -0.18), f"{v:+.2f}".replace("-", "−"), ha="center", va="bottom" if v > 0 else "top", fontsize=16)
        v = omf["SMAP", g]; own = g == "SMAP Tb"
        axR.bar(i, v, 0.6, color="white" if own else C["SMAP"], edgecolor=C["SMAP"], hatch="//" if own else None, lw=2, zorder=2)
        axR.text(i, v + (0.6 if v > 0 else -0.6), f"{v:+.1f}".replace("-", "−"), ha="center", va="bottom" if v > 0 else "top", fontsize=17)
    for ax, lim in ((axL, 6), (axR, 20)):
        ax.axhline(0, color=INK, lw=1.4, zorder=3); ax.set_ylim(-lim, lim); ax.set_xlim(-0.6, 2.6)
        ax.yaxis.grid(True, color="0.9"); ax.set_axisbelow(True); ax.spines["bottom"].set_visible(False)
        ax.set_xticks(range(3), G); ax.tick_params(axis="x", length=0)
    axL.set_ylabel("Change in O−F std. dev. (%)"); axL.legend(loc="upper left", frameon=False)
    axL.set_title("L1 and L3 assimilation", loc="left", fontweight="bold")
    axR.set_title("SMAP assimilation", loc="left", fontweight="bold", color=C["SMAP"])
    axR.text(-0.55, 18.8, "Note the larger scale\nHatched: assimilated data", fontsize=14, color=GREY, va="top")
    save(fig, "slide07_omf")

# ---------------------------------------------------------------- slide 8: in situ
def fig_insitu():
    W, H = 12.0, 4.7
    fig, axes = plt.subplots(1, 2, figsize=(W, H), sharey=True)
    fig.subplots_adjust(left=0.095, right=0.985, top=0.88, bottom=0.12, wspace=0.07)
    rng = np.random.default_rng(3)
    for ax, dom, name in zip(axes, ("surface", "rz"), ("Surface", "Root zone")):
        for i, arm in enumerate(C):
            m, lo, hi, t, ns = INS[dom, arm]
            ax.plot(i - 0.17 + rng.uniform(-0.09, 0.09, t.size), t, "o", ms=7, mfc=C[arm], mec="none", alpha=0.40, zorder=2)
            sig = lo > 0 or hi < 0
            ax.errorbar(i + 0.2, m, yerr=[[m - lo], [hi - m]], fmt="o", ms=14, color=C[arm], mfc=C[arm] if sig else "white", mew=2.5,
                        elinewidth=3, capsize=7, capthick=2.5, zorder=4)
        ax.axhline(0, color=INK, lw=1.4, zorder=1); ax.set_xlim(-0.55, 2.6)
        ax.set_xticks(range(3), [f"{a} DA" for a in C], fontsize=18); ax.tick_params(axis="x", length=0)
        ax.yaxis.grid(True, color="0.9"); ax.set_axisbelow(True); ax.spines["bottom"].set_visible(False)
        ax.set_title(f"{name}  ({ns} stations, {t.size} tiles)", loc="left", fontweight="bold")
    allv = np.concatenate([np.r_[v[3], v[1], v[2]] for v in INS.values()]); pad = 0.08 * np.ptp(allv)
    lo_y, hi_y = allv.min() - pad, allv.max() + pad
    axes[0].set_yticks([v for v in np.arange(-0.4, 0.61, 0.1).round(1) if lo_y < v < hi_y]); axes[0].set_ylim(lo_y, hi_y)
    axes[0].set_ylabel("Change in correlation (R)\nvs open loop")
    save(fig, "slide08_insitu")

# ---------------------------------------------------------------- slide 9: satellite references
def fig_sat():
    W, H = 12.0, 4.1
    fig = plt.figure(figsize=(W, H))
    axA = fig.add_axes([0.095, 0.15, 0.53, 0.69]); axB = fig.add_axes([0.74, 0.15, 0.25, 0.69])
    def pt(ax, x, key, arm):
        m, lo, hi, n = SAT[key, arm]; sig = lo > 0 or hi < 0
        ax.errorbar(x, m, yerr=[[m - lo], [hi - m]], fmt="o", ms=14, color=C[arm], mfc=C[arm] if sig else "white", mew=2.5,
                    elinewidth=3, capsize=7, capthick=2.5, zorder=3)
        up = (key, arm) == ("smap", "L1")                       # keep this label off the zero line
        ax.text(x + 0.07, m + (0.0024 if up else 0), f"{m:+.3f}".replace("-", "−"), fontsize=16, va="center", color=INK)
    for i, key in enumerate(("ascat", "smap")):
        for k, arm in enumerate(("L1", "L3")):
            pt(axA, i - 0.07 + (k - 0.5) * 0.44, key, arm)
    for k, arm in enumerate(("L1", "L3")):
        pt(axB, (k - 0.5) * 0.46, "tc", arm)
    axA.axvspan(0.5, 1.55, color="#f1f1f1", lw=0, zorder=0); axB.set_facecolor("#f1f1f1")
    nA, nS = (SAT[k, "L1"][3] for k in ("ascat", "smap")); nT = f'{SAT["tc", "L3"][3]}–{SAT["tc", "L1"][3]}'
    axA.set_xlim(-0.5, 1.55); axA.set_xticks([0, 1], [f"vs ASCAT ({nA} tiles)", f"vs SMAP L3 ({nS} tiles)"], fontsize=17)
    axB.set_xlim(-0.5, 0.65); axB.set_xticks([0], [f"ASCAT + SMAP L3 ({nT} tiles)"], fontsize=15)
    for ax in (axA, axB):
        ax.axhline(0, color=INK, lw=1.4, zorder=1); ax.tick_params(axis="x", length=0); ax.spines["bottom"].set_visible(False)
        ax.yaxis.grid(True, color="0.85"); ax.set_axisbelow(True)
    axA.set_ylim(-0.012, 0.032); axB.set_ylim(-0.035, 0.065)
    assert min(SAT[k, a][1] for k in ("ascat", "smap") for a in ("L1", "L3")) > -0.012 and max(SAT[k, a][2] for k in ("ascat", "smap") for a in ("L1", "L3")) < 0.032
    assert min(SAT["tc", a][1] for a in ("L1", "L3")) > -0.035 and max(SAT["tc", a][2] for a in ("L1", "L3")) < 0.065
    axA.set_yticks([-0.01, 0, 0.01, 0.02, 0.03]); axB.set_yticks([-0.02, 0, 0.02, 0.04, 0.06])
    axA.set_ylabel("Change vs open loop")
    axA.set_title("Anomaly correlation", loc="left", fontweight="bold"); axB.set_title("Triple collocation R²", loc="left", fontweight="bold")
    h = [plt.Line2D([], [], marker="o", ls="", ms=12, color=C[a], label=f"{a} DA") for a in ("L1", "L3")]
    axA.legend(handles=h, loc="upper left", frameon=False, handletextpad=0.1)
    save(fig, "slide09_satellite_references")

# ---------------------------------------------------------------- slide 10: where L1 helps
def fig_where():
    W, H = 12.7, 5.0
    fig = plt.figure(figsize=(W, H)); top = fig.add_axes([0, 0, 1, 1]); top.set_xlim(0, W); top.set_ylim(0, H); top.axis("off")
    y = 4.76
    def chip(x, w, text, col, face="white"):
        top.add_patch(FancyBboxPatch((x, y - 0.20), w, 0.40, boxstyle="round,pad=0,rounding_size=0.1", fc=face, ec=col, lw=2.5))
        top.text(x + w / 2, y, text, ha="center", va="center", fontsize=16)
    top.text(0.1, y, "In each tile:", fontsize=16, fontweight="bold", va="center")
    chip(1.50, 2.25, "CYGNSS reflectivity", C["L1"]); top.text(4.00, y, "vs", fontsize=16, ha="center", va="center")
    chip(4.25, 2.95, "open-loop surface moisture", GREY)
    top.annotate("", xy=(7.90, y), xytext=(7.32, y), arrowprops=dict(arrowstyle="-|>", lw=2.5, color=INK, mutation_scale=20))
    chip(8.02, 3.10, "rank correlation = agreement", INK, "#f2f2f2")
    for x, val, cmap, lim, title, ticks, lab in (
            (0.008, area[AGREE], "PuOr_r", 0.6, "Agreement", [-0.6, 0, 0.6], "rank correlation, 2020–2022"),
            (0.324, area.smap_L1 - area.smap_L3, "RdBu_r", 6, "SMAP Tb change: L1 − L3", [-6, 0, 6], "points (blue: L1 better)")):
        ax = base_map(fig, [x, 0.195, 0.305, 0.645])
        pc = fill(ax, area.com_lon, area.com_lat, val, cmap=cmap, norm=matplotlib.colors.Normalize(-lim, lim))
        ax.set_title(title, fontsize=17, fontweight="bold", pad=6)
        cb = fig.colorbar(pc, cax=fig.add_axes([x + 0.045, 0.14, 0.215, 0.03]), orientation="horizontal", extend="both", ticks=ticks)
        cb.ax.tick_params(labelsize=14); cb.set_label(lab, fontsize=15, labelpad=1)
    ax = fig.add_axes([0.71, 0.195, 0.28, 0.645])
    for arm, dx in (("L1", -0.2), ("L3", 0.2)):
        m, lo, hi = (np.array([TER[k, arm][j] for k in range(3)]) for j in range(3))
        ax.bar(np.arange(3) + dx, m, 0.36, color=C[arm], label=f"{arm} DA", zorder=2)
        ax.errorbar(np.arange(3) + dx, m, yerr=[m - lo, hi - m], fmt="none", ecolor=INK, elinewidth=2.2, capsize=5, capthick=2, zorder=3)
    ax.axhline(0, color=INK, lw=1.4, zorder=4); ax.set_xlim(-0.55, 2.55); ax.set_ylim(-3.6, 1.7)
    assert min(v[1] for k, v in TER.items() if k[1] != "diff") > -3.3 and max(v[2] for k, v in TER.items() if k[1] != "diff") < 1.2
    ax.set_xticks(range(3), ["Low", "Middle", "High"]); ax.set_yticks([-3, -2, -1, 0, 1]); ax.tick_params(axis="x", length=0)
    ax.set_xlabel("Agreement (thirds of tiles)", fontsize=16); ax.set_ylabel("SMAP Tb O−F change (%)", fontsize=16, labelpad=2)
    ax.yaxis.grid(True, color="0.9"); ax.set_axisbelow(True); ax.spines["bottom"].set_visible(False)
    ax.legend(loc="upper right", frameon=False, ncols=2, columnspacing=1, handletextpad=0.4, handlelength=1.1)
    ax.text(-0.5, -3.55, "lower = better", fontsize=14, color=GREY, va="bottom")
    save(fig, "slide10_where_l1_helps")

# ---------------------------------------------------------------- backup slide (was slide 11): room to improve
def fig_improve():
    W, H = 12.0, 3.5
    sm, geom = area.op_sd_smterm.median(), area.op_sd_geom.median()
    close(sm, 1.01, 0.01, "SM term std"); close(geom, 2.78, 0.01, "geometry term std")
    fig = plt.figure(figsize=(W, H))
    a = fig.add_axes([0.16, 0.22, 0.31, 0.60]); b = fig.add_axes([0.65, 0.22, 0.335, 0.60])
    for i, (lab, v, col) in enumerate((("Soil moisture", sm, C["L1"]), ("Geometry term", geom, "#8c8c8c"), ("Assumed obs. error", 2.75, "#c9c9c9"))):
        a.barh(i, v, 0.62, color=col); a.text(v + 0.06, i, f"{v:.1f}" if lab[0] != "A" else "2.75", va="center", fontsize=17)
    a.set_yticks(range(3), ["Soil moisture\nterm", "Geometry\nterm", "Assumed\nobs. error"]); a.set_ylim(2.5, -0.5); a.set_xlim(0, 3.4)
    a.set_xlabel("Standard deviation (dB)"); a.set_title("The signal is small", loc="left", fontweight="bold")
    # range of the mean scaled innovation across each variable (operator-skill report, Fig. 2 table)
    for i, (lab, lo, hi) in enumerate((("Signal-to-noise", -0.58, 0.90), ("Incidence angle", -0.74, 0.59), ("Spacecraft", -0.47, 0.38), ("Vegetation opacity", -0.10, 0.27))):
        b.plot([lo, hi], [i, i], lw=13, color=C["L1"] if i < 3 else "#e7b48f", solid_capstyle="butt")
    b.axvline(0, color=INK, lw=1.4); b.set_yticks(range(4), ["Signal-to-noise", "Incidence angle", "Spacecraft", "Vegetation opacity"]); b.set_ylim(3.6, -0.6)
    b.set_xlim(-1.1, 1.1); b.set_xlabel("Range of mean O−F after scaling (dB)"); b.set_title("Residual errors have structure", loc="left", fontweight="bold")
    a.set_xticks([0, 1, 2, 3]); b.set_xticks([-1, -0.5, 0, 0.5, 1], ["−1", "−0.5", "0", "0.5", "1"])
    for ax in (a, b):
        ax.xaxis.grid(True, color="0.9"); ax.set_axisbelow(True); ax.tick_params(axis="y", length=0)
    save(fig, "slide11_room_to_improve")

for f in (fig_published, fig_paths, fig_igot, fig_operator, fig_domain, fig_selection, fig_omf, fig_insitu, fig_sat, fig_where, fig_improve):
    f()

# ---------------------------------------------------------------- mockup
SLIDES = [
    ("Reflections versus Retrievals:\nComparing CYGNSS Level-1 and Level-3\nSoil Moisture Assimilation", "0:10", None,
     ["Andrew M. Fox, Rolf H. Reichle, James D. Campbell, Archana Kannan, Qing Liu, Mahta Moghaddam", "Affiliations, logos, session number"]),
    ("CYGNSS soil moisture retrievals already improve GEOS", "0:30", "slide02_published_l3",
     ["Level-3 assimilation, 2018–2024: 22% lower error variance and R² up 0.036, on average",
      "R² improves over about three-quarters of the area (tested with SMOS and ASCAT, not assimilated)",
      "Fox, Reichle and Liu (2026), J. Hydrometeorology, doi:10.1175/JHM-D-26-0035.1"]),
    ("Can we go further and assimilate the reflections?", "0:30", "slide03_l1_vs_l3_paths",
     ["Hypothesis: Level-1 keeps information that the retrieval loses", "An operator could also carry over to other GNSS-R missions"]),
    ("IGOT predicts the reflection from terrain, roughness and soil", "0:45", "slide04_igot",
     ["IGOT adds up scattered power from ~30 m pixels (geometric optics)", "Only soil reflectivity depends on the model's soil moisture"]),
    ("The same terms for one real observation", "0:40", "slide05_operator",
     ["K: delay makes rings and Doppler makes strips; terrain distorts the rings",
      "K × F = c$_p$, summed by tile to give C$_t$: once per observation (12.4 s)",
      "C$_t$ × R$_t$, summed over tiles, gives H(x): 0.035 ms per ensemble member"]),
    ("One open loop, three assimilation experiments", "0:50", "slide06_domain",
     ["36 km, 24 members, 2020–2022", "Open loop, then assimilate one at a time:", "L1 reflectivity, L3 soil moisture or SMAP Tb",
      "Same model; different sampling and errors"]),
    ("Satellite O−F: L1 and L3 tie on Tb, but split on ASCAT", "0:40", "slide07_omf",
     ["Negative: closer to the observations (tiles with L1 data; no intervals yet)", "SMAP DA improves Tb far more, but also moves away from ASCAT"]),
    ("In situ: L1 improves the root zone; SMAP is strongest overall", "0:50", "slide08_insitu",
     ["L1 root zone: 17 of 19 tiles improve; a few tiles supply much of the gain. Cause not yet known",
      "Small dots: tiles. Large: station mean, 95% interval (filled: excludes zero)"]),
    ("Against satellite soil moisture, L3 comes out ahead", "0:35", "slide09_satellite_references",
     ["Grey: uses SMAP, which is not fully independent of L3 (UCAR/CU is calibrated to SMAP)",
      "But L3 also wins against ASCAT alone. Filled: 95% interval excludes zero"]),
    ("L1 helps where CYGNSS tracks the model's soil moisture", "1:00", "slide10_where_l1_helps",
     ["High agreement: L1 beats L3 on SMAP Tb. Low agreement: L3 beats L1",
      "An association, not proof of cause: agreement is also higher at higher elevations"]),
    ("Conclusions and outlook", "1:00", None,
     ["Assimilating CYGNSS reflections directly is practical",
      "Hypothesis partly supported: L1 improves the root zone,\nbut L3 does better against satellite soil moisture",
      "L1 helps where CYGNSS tracks the model's soil moisture",
      "The soil moisture signal is small (~1 dB; assumed error 2.75 dB),\nso we need to reduce the noise and weight observations better",
      "Next: test IGOT's roughness, let the observation error vary,\nand try regions where soil moisture changes more"]),
    ("Backup: signal size and residual errors", "backup", "slide11_room_to_improve",
     ["IGOT uses one roughness everywhere (0.4° slope spread, 1 cm height)",
      "Residual O−F still depends on signal-to-noise, incidence angle and spacecraft"]),
]
total = sum(int(t.split(":")[0]) * 60 + int(t.split(":")[1]) for _, t, _, _ in SLIDES if t != "backup")
assert total == 450, total      # 7:30, leaving 30 s spare in the 8 min

too_wide = []
with PdfPages(OUT / "mockup.pdf") as pdf:
    for n, (title, t, name, bullets) in enumerate(SLIDES, 1):
        fig = plt.figure(figsize=(SLIDE[0] / SCALE, SLIDE[1] / SCALE)); bg = fig.add_axes([0, 0, 1, 1]); bg.set_xlim(0, 13.33); bg.set_ylim(0, 7.5); bg.axis("off")
        bg.text(12.95, 0.22, f"{n}  |  {t}", ha="right", fontsize=13, color=GREY)
        if n == 1:
            bg.text(6.67, 4.7, title, ha="center", va="center", fontsize=31, fontweight="bold", linespacing=1.3)
            for k, b in enumerate(bullets):
                bg.text(6.67, 3.0 - 0.6 * k, b, ha="center", fontsize=19 if k == 0 else 17, color=INK if k == 0 else GREY)
        else:
            bg.text(0.5, 6.95, title, fontsize=28, fontweight="bold", va="center")
            bg.plot([0.5, 12.83], [6.5, 6.5], color="0.8", lw=1.5)
            if name is None:
                y = 5.95
                for b in bullets:
                    bg.text(0.7, y, "•", fontsize=23, va="top"); bg.text(1.05, y, b, fontsize=23, va="top", linespacing=1.25)
                    y -= 0.41 * (b.count("\n") + 1) + 0.37
            else:
                w, h = SIZES[name]
                side = name == "slide06_domain"
                x0 = 13.33 - 0.3 - w if side else (13.33 - w) / 2
                y0 = 0.65 if side else 6.35 - h
                ax = fig.add_axes([x0 / 13.33, y0 / 7.5, w / 13.33, h / 7.5]); ax.imshow(plt.imread(OUT / f"{name}.png")); ax.axis("off")
                if side:
                    for k, b in enumerate(bullets):
                        bg.text(0.5, 6.13 - 0.44 * k, b, fontsize=19, va="center")
                    w2, h2 = SIZES["slide06_l1_selection"]
                    ax2 = fig.add_axes([0.35 / 13.33, 0.68 / 7.5, w2 / 13.33, h2 / 7.5])
                    ax2.imshow(plt.imread(OUT / "slide06_l1_selection.png")); ax2.axis("off")
                else:
                    gap = min(0.55, (y0 - 0.55) / len(bullets)); fs = 21 if len(bullets) < 3 else 19
                    for k, b in enumerate(bullets):
                        bg.text(0.6, y0 - 0.22 - gap * k, "•  " + b, fontsize=fs, va="center")
        fig.canvas.draw()
        for txt in bg.texts:
            e = txt.get_window_extent()
            limit = 13.33 - 0.3 - SIZES["slide06_domain"][0] - 0.1 if name == "slide06_domain" and txt.get_position()[0] < 1 and txt.get_position()[1] < 6.2 else 13.2
            if e.x1 > limit * fig.dpi or e.x0 < 0 or e.y0 < 0:
                too_wide.append((n, round(e.x1 / fig.dpi, 1), round(e.y0 / fig.dpi, 2), txt.get_text()))
        pdf.savefig(fig, dpi=150 * SCALE); fig.savefig(OUT / f"mockup_{n:02d}.png", dpi=75); plt.close(fig)
assert not too_wide, "text off slide (slide, right edge, bottom edge in inches):\n" + "\n".join(map(str, too_wide))
enlarge_pdf(OUT / "mockup.pdf", SLIDE)
pd.DataFrame([(k, round(w * SCALE, 2), round(h * SCALE, 2)) for k, (w, h) in sorted(SIZES.items())],
             columns=["figure", "width_in", "height_in"]).to_csv(OUT / "figure_sizes.csv", index=False)
print(f"mockup.pdf: {len(SLIDES)} slides including backup, {total // 60}:{total % 60:02d}")
