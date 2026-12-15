#!/usr/bin/env python3
"""ISMN in-situ skill over the L1 area for any set of runs, with tile-cluster bootstrap CIs.

Same station selection and statistics as ismn_deltas() in paper/make_paper_figures.py:
stations on tiles with >= --min-l1-obs unfiltered L1 obs (tile_l1_obs_count_2020_2022.csv),
paired per-station differences, 95% CI from resampling tiles (with all their stations).

Several ismn_skill_stations.csv files (from run_ismn_ol_da_skill.py) can be merged, e.g. a new
run set next to the old one. A run that appears in more than one file (normally OL) must have
identical values in each; otherwise the script stops.

Usage:
  ismn_l1area_compare.py --stations output/ismn_fixedop_20200101_20221231/ismn_skill_stations.csv \
      --stations output/ismn_c06a809_20200101_20221231/ismn_skill_stations.csv \
      --compare Z:OL --compare M:OL --compare M:Z --compare L1coh:OL --out table.csv
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

PROJ = Path(__file__).resolve().parents[1]
DEFAULT_COUNTS = PROJ / "output" / "ismn_fixedop_20200101_20221231" / "tile_l1_obs_count_2020_2022.csv"
METRICS = ("R", "anomR", "ubRMSE", "bias")
KEY = ["station_key", "domain", "run"]


def load(files):
    parts = [pd.read_csv(f) for f in files]
    st = parts[0]
    for p in parts[1:]:
        both = sorted(set(st.run) & set(p.run))
        for r in both:
            a = st[st.run == r].set_index(KEY[:2]).sort_index()
            b = p[p.run == r].set_index(KEY[:2]).sort_index()
            idx = a.index.intersection(b.index)
            diff = (a.loc[idx, list(METRICS)] - b.loc[idx, list(METRICS)]).abs().max().max()
            if len(idx) == 0 or diff > 1e-9:
                raise SystemExit(f"run {r} differs between input files (max |diff| {diff}, n common {len(idx)})")
        st = pd.concat([st, p[~p.run.isin(both)]], ignore_index=True)
    return st


def boot_ci(dlt, rng, nboot):
    by_tile = dlt.groupby("tile_index").d.agg(["sum", "count"])
    t = by_tile.index.values
    s, c = by_tile["sum"].to_numpy(), by_tile["count"].to_numpy()
    pick = rng.integers(0, t.size, size=(nboot, t.size))
    boot = s[pick].sum(1) / c[pick].sum(1)
    return np.percentile(boot, [2.5, 97.5]), t.size


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--stations", action="append", required=True, type=Path)
    ap.add_argument("--counts", type=Path, default=DEFAULT_COUNTS)
    ap.add_argument("--min-l1-obs", type=int, default=100)
    ap.add_argument("--compare", action="append", required=True, help="A:B, delta = A - B")
    ap.add_argument("--nboot", type=int, default=4000)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--out", type=Path, default=None, help="CSV for the delta table")
    a = ap.parse_args()

    st = load(a.stations)
    counts = pd.read_csv(a.counts).set_index("tile_index").n_l1_obs
    st = st[st.tile_index.map(counts).fillna(0) >= a.min_l1_obs]
    runs = list(dict.fromkeys([r for c in a.compare for r in c.split(":")]))
    rng = np.random.default_rng(a.seed)

    print(f"L1 area: tiles with >= {a.min_l1_obs} L1 obs; tile-cluster bootstrap, {a.nboot} draws")
    print("\nMean skill on stations common to all listed runs")
    for dom in ("surface", "rz"):
        s = st[(st.domain == dom) & st.run.isin(runs)]
        line = []
        for m in ("R", "anomR", "ubRMSE"):
            w = s.pivot_table(index=["station_key", "tile_index"], columns="run", values=m).dropna()
            line.append((m, w))
        n = len(line[0][1])
        print(f"  {dom} (n={n} stations, {line[0][1].index.get_level_values(1).nunique()} tiles)")
        print("    " + f"{'run':12s}" + "".join(f"{m:>10s}" for m, _ in line))
        for r in runs:
            print("    " + f"{r:12s}" + "".join(f"{w[r].mean():10.4f}" for _, w in line))

    rows = []
    for dom in ("surface", "rz"):
        s = st[st.domain == dom]
        for metric in ("R", "anomR", "ubRMSE"):
            wide = s.pivot_table(index=["station_key", "tile_index"], columns="run", values=metric)
            for comp in a.compare:
                x, y = comp.split(":")
                dlt = (wide[x] - wide[y]).dropna().reset_index()
                dlt.columns = ["station_key", "tile_index", "d"]
                (lo, hi), nt = boot_ci(dlt, rng, a.nboot)
                better = (dlt.d < 0).mean() if metric == "ubRMSE" else (dlt.d > 0).mean()
                rows.append(dict(domain=dom, metric=metric, comp=x, base=y, n_st=len(dlt), n_tile=nt,
                                 mean=dlt.d.mean(), lo=lo, hi=hi, sig=(lo > 0) or (hi < 0), better=better))
    res = pd.DataFrame(rows)
    print("\nPaired difference A - B (ubRMSE in m3/m3; negative = better for ubRMSE). * = 95% CI excludes 0")
    for _, r in res.iterrows():
        f = 1e3 if r.metric == "ubRMSE" else 1
        u = " (1e-3)" if r.metric == "ubRMSE" else ""
        print(f"  {r.domain:8s} {r.metric + u:14s} {r.comp:>8s} - {r.base:<8s} {r['mean'] * f:+8.4f} "
              f"[{r.lo * f:+.4f}, {r.hi * f:+.4f}]{'*' if r.sig else ' '}  better {100 * r.better:3.0f}%  "
              f"n={r.n_st}/{r.n_tile}")
    if a.out:
        res.to_csv(a.out, index=False)
        print(f"\nwrote {a.out}")


if __name__ == "__main__":
    main()
