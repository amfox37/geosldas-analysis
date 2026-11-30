"""Root-zone (and surface) in-situ result: how much does it depend on single tiles or networks, or on station weighting?

Same stations, mask (tiles with >= 100 L1 obs) and paired differences as ismn_deltas() in paper/make_paper_figures.py.
Positive = first-named run better (ubRMSE sign is flipped, 1e-3 m3 m-3). Prints tables; writes one CSV next to the inputs.
"""
from pathlib import Path
import numpy as np, pandas as pd

ISMN = Path(__file__).resolve().parents[1] / "output" / "ismn_fixedop_20200101_20221231"
st = pd.read_csv(ISMN / "ismn_skill_stations.csv")
counts = pd.read_csv(ISMN / "tile_l1_obs_count_2020_2022.csv").set_index("tile_index").n_l1_obs
st = st[st.tile_index.map(counts) >= 100]
net = st.drop_duplicates("station_key").set_index("station_key")["network"] if "network" in st else None
NB = 4000

def ci(by_tile_lists, stat, seed=1):
    rng = np.random.default_rng(seed); n = len(by_tile_lists)
    return np.percentile([stat([by_tile_lists[k] for k in rng.integers(0, n, n)]) for _ in range(NB)], [2.5, 97.5])
station_mean = lambda L: np.concatenate(L).mean()
tile_mean = lambda L: np.mean([x.mean() for x in L])

rows = []
for dom in ("rz", "surface"):
    for metric in ("R", "anomR", "ubRMSE"):
        wide = st[st.domain == dom].pivot_table(index=["station_key", "tile_index"], columns="run", values=metric).dropna()
        for a, b in (("L1coh", "OL"), ("L3", "OL"), ("L1coh", "L3")):
            d = wide[a] - wide[b]
            if metric == "ubRMSE":
                d = -1e3 * d
            g = [x.to_numpy() for _, x in d.groupby(level="tile_index")]
            tiles = [t for t, _ in d.groupby(level="tile_index")]
            loo = np.array([station_mean(g[:k] + g[k + 1:]) for k in range(len(g))])
            loo_ci = [ci(g[:k] + g[k + 1:], station_mean) for k in range(len(g))]
            lo, hi = ci(g, station_mean); tlo, thi = ci(g, tile_mean)
            k = int(np.argmin(loo))
            rows.append(dict(domain=dom, metric=metric, pair=f"{a}-{b}", n_st=len(d), n_tile=len(g), station_mean=d.mean(), lo=lo, hi=hi,
                             tile_mean=tile_mean(g), tlo=tlo, thi=thi, loo_min=loo.min(), loo_max=loo.max(),
                             loo_ci_gt0=sum(c[0] > 0 for c in loo_ci), most_influential=tiles[k], st_in_it=len(g[k]),
                             frac_st_pos=(d > 0).mean(), frac_tile_pos=np.mean([x.mean() > 0 for x in g])))
res = pd.DataFrame(rows)
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 30)
print(res.round(4).to_string(index=False))
res.to_csv(ISMN / "leave_one_tile_out_summary.csv", index=False)

if net is not None:
    print("\nby network / leaving a network out (root zone, station mean)")
    for metric in ("R", "ubRMSE"):
        wide = st[st.domain == "rz"].pivot_table(index=["station_key", "tile_index"], columns="run", values=metric).dropna()
        for a, b in (("L1coh", "OL"), ("L1coh", "L3")):
            d = wide[a] - wide[b]
            if metric == "ubRMSE":
                d = -1e3 * d
            nn = d.index.get_level_values("station_key").map(net)
            for name in sorted(set(nn)):
                keep = d[nn != name]
                gk = [x.to_numpy() for _, x in keep.groupby(level="tile_index")]
                l, h = ci(gk, station_mean)
                print(f"{metric:7s}{a}-{b:3s} {name:10s} n={int((nn == name).sum()):2d} mean {d[nn == name].mean():+.4f} | without it: "
                      f"{keep.mean():+.4f} [{l:+.4f}, {h:+.4f}] ({len(gk)} tiles)")
print("\nroot-zone dR by tile, L1 - OL (sorted)")
wide = st[st.domain == "rz"].pivot_table(index=["station_key", "tile_index"], columns="run", values="R").dropna()
t = (wide.L1coh - wide.OL).groupby(level="tile_index").agg(["mean", "count"]).sort_values("mean")
print(t.round(3).T.to_string())
