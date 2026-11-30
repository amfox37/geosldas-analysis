"""Is "SM-term skill" a measure of the L1 operator? (check added 2026-11-30)

rs_smterm = Spearman(raw O, SM term of H). Compare it with scores that use no operator or only its footprint weights, and with
scores for what the operator adds. Each score splits the 552 L1-area tiles into thirds; the table gives the median
change in SMAP Tb O-F std. dev. vs OL (%; negative = better) for L1 DA, L3 DA and their per-tile difference (points).
Intervals: 95% bootstrap over 3 x 3 tile blocks (4000 draws). Exploratory: many scores are compared, with no adjustment.
Usage: /Users/amfox/mamba/envs/regrid/bin/python scripts/operator_skill/agreement_vs_operator_check.py
"""
import warnings
from pathlib import Path
import numpy as np, pandas as pd, xarray as xr

warnings.filterwarnings("ignore", message="Mean of empty slice")
PROJ = Path(__file__).resolve().parents[2]
STATS = PROJ / "output" / "cygl1_fixedop_2020_2022_stats" / "stats"
t = pd.read_csv(PROJ / "output" / "benefit_drivers" / "analysis_table.csv")
ij = pd.read_csv(PROJ / "output" / "benefit_drivers" / "discover" / "tc_iv_per_tile.csv").set_index("tile_axis_index")[["i_indg", "j_indg"]]
t = t[t.in_l1_mask.astype(bool)].join(ij, on="tile_axis_index"); assert len(t) == 552

def change(tag, sp=(4, 5, 6, 7), nmin=50):
    da = xr.open_dataset(STATS / f"temporal_stats_DA_paired_{tag}_20200101_20221231.nc4")
    ol = xr.open_dataset(STATS / f"temporal_stats_OL_paired_monitor_xmask_{tag}_20200101_20221231.nc4")
    d, o, n = (x.values[:, list(sp)] for x in (da.OmF_stdv, ol.OmF_stdv, da.N_data))
    with np.errstate(all="ignore"):
        return np.nanmean(np.where((n >= nmin) & (o > 0), 100 * (d - o) / o, np.nan), axis=1)[t.tile_axis_index.values]
V = np.vstack([change("full_xc015_coh040216_fixedop"), change("l3_fixedop")])
BLOCK = (t.i_indg // 3 * 10000 + t.j_indg // 3).to_numpy()

def ci(sel, stat, n=4000, seed=1):
    sel = sel & np.isfinite(V).all(axis=0); v, b = V[:, sel], BLOCK[sel]
    groups = [np.flatnonzero(b == u) for u in pd.unique(b)]; rng = np.random.default_rng(seed)
    boot = [stat(v[:, np.concatenate([groups[k] for k in rng.integers(0, len(groups), len(groups))])]) for _ in range(n)]
    lo, hi = np.percentile(boot, [2.5, 97.5]); return f"{stat(v):+.2f} [{lo:+.2f}, {hi:+.2f}]"

SCORES = {"op_rs_smterm": "SM term of H (the published 'SM-term skill')", "op_rs_sm_fp": "model SM, footprint-weighted with C_t (no reflectivity model)",
          "op_rs_sm_own": "model SM of the tile (no operator)", "op_rs_H_minus_sm_fp": "rs_H minus the footprint-SM score",
          "op_pr_geom_inc": "geometry term beyond incidence angle", "op_rs_geom": "geometry term"}
print("Spearman with rs_smterm across tiles:", {k: round(t.op_rs_smterm.corr(t[k], method="spearman"), 2) for k in SCORES})
print("Spearman of rs_sm_own with altitude:", round(t.op_rs_sm_own.corr(t.op_alt_med, method="spearman"), 2))
rows = []
for col, name in SCORES.items():
    third = np.digitize(t[col], t[col].quantile([1 / 3, 2 / 3]).values)
    ok = np.isfinite(V).all(axis=0); r = pd.Series(V[0] - V[1])[ok].corr(t[col].reset_index(drop=True)[ok], method="spearman")
    for k, lab in enumerate(("low", "middle", "high")):
        s = third == k
        rows.append(dict(score=name, third=lab, L1=ci(s, lambda v: np.median(v[0])), L3=ci(s, lambda v: np.median(v[1])),
                         L1_minus_L3=ci(s, lambda v: np.median(v[0] - v[1])), rho_with_L1_minus_L3=round(r, 2)))
pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 70)
print(pd.DataFrame(rows).to_string(index=False))
