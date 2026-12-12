#!/usr/bin/env python3
"""Month-by-month O-F std of several DA arms vs their OL cross-mask baselines.

Reads spatial_stats_*.pkl files written by postproc_drivers/score_cygl1_arm.py
(arrays N_data, OmF_mean, OmF_stdv with shape (n_months, n_species)) and prints, per month and
pooled, the % change (DA-OL)/OL for the Tb group (8 SMOS/SMAP species), the SM group
(ASCAT A/B/C + CYGNSS L3) and CYGNSS L1, plus optional per-species detail.

An arm is given as LABEL=TAG, where TAG is the --arm-tag used for score_cygl1_arm.py; the script
looks for spatial_stats_DA_paired_<TAG>_<start>_<end>.pkl and
spatial_stats_OL_paired_monitor_xmask_<TAG>_<start>_<end>.pkl. If a multi-month pkl for the
requested range is missing, single-month pkls (<yyyymm>_<yyyymm>) are stitched together.

Usage:
  compare_arms_by_month.py --start 202001 --end 202003 \
      ref=full_xc015_coh040216_fixedop Z=meanonly_Z_c06a809 M=meanonly_M_c06a809 [--species]
"""
import argparse
import os
import pickle
import sys

import numpy as np

OUT = ("/gpfsm/dnb06/projects/p284/geosldas-analysis/projects/CYGNSS_L1_AZ/output/"
       "postproc_paired_density/stats_output/")
NAMES = ["SMOS_Tbh_A", "SMOS_Tbh_D", "SMOS_Tbv_A", "SMOS_Tbv_D",
         "SMAP_Tbh_A", "SMAP_Tbh_D", "SMAP_Tbv_A", "SMAP_Tbv_D",
         "ASCAT_A", "ASCAT_B", "ASCAT_C", "CYGNSS_SM_6hr", "CYGNSS_L1"]
GROUPS = [("Tb", list(range(0, 8))), ("SM", list(range(8, 12))), ("L1", [12])]


def months(start, end):
    y, m = int(start[:4]), int(start[4:])
    out = []
    while (y, m) <= (int(end[:4]), int(end[4:])):
        out.append(f"{y:04d}{m:02d}")
        y, m = (y + 1, 1) if m == 12 else (y, m + 1)
    return out


def load(kind, tag, start, end):
    """Return dict of arrays (n_months, n_species) for the requested months."""
    f = f"{OUT}spatial_stats_{kind}_{tag}_{start}_{end}.pkl"
    if os.path.exists(f):
        with open(f, "rb") as fh:
            d = pickle.load(fh)
        return {k: np.array(d[k], dtype=float) for k in ("N_data", "OmF_mean", "OmF_stdv")}
    rows = {k: [] for k in ("N_data", "OmF_mean", "OmF_stdv")}
    for ym in months(start, end):
        f1 = f"{OUT}spatial_stats_{kind}_{tag}_{ym}_{ym}.pkl"
        if not os.path.exists(f1):
            sys.exit(f"missing {f} and {f1}")
        with open(f1, "rb") as fh:
            d = pickle.load(fh)
        for k in rows:
            rows[k].append(np.array(d[k], dtype=float).reshape(-1, len(NAMES))[0])
    return {k: np.vstack(v) for k, v in rows.items()}


def pooled(N, mu, sd, rows, cols):
    N, mu, sd = N[np.ix_(rows, cols)], mu[np.ix_(rows, cols)], sd[np.ix_(rows, cols)]
    ok = (N > 0) & np.isfinite(mu) & np.isfinite(sd)
    if not ok.any():
        return np.nan
    N, mu, sd = N[ok], mu[ok], sd[ok]
    m = (N * mu).sum() / N.sum()
    return np.sqrt(max((N * (sd ** 2 + mu ** 2)).sum() / N.sum() - m ** 2, 0.0))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--start", required=True)
    ap.add_argument("--end", required=True)
    ap.add_argument("--species", action="store_true", help="also print per-species % for the pooled period")
    ap.add_argument("arms", nargs="+", help="LABEL=TAG")
    a = ap.parse_args()
    mlist = months(a.start, a.end)
    data = {}
    for spec in a.arms:
        lab, tag = spec.split("=", 1)
        data[lab] = (load("DA_paired", tag, a.start, a.end), load("OL_paired_monitor_xmask", tag, a.start, a.end))

    labs = list(data)
    print("O-F std, % change (DA-OL)/OL vs each arm's own OL cross-mask baseline")
    hdr = f"{'month':8s}" + "".join(f" | {g:>4s}: " + " ".join(f"{l:>7s}" for l in labs) for g, _ in GROUPS)
    print(hdr)
    for i, ym in enumerate(mlist + ["pooled"]):
        rows = list(range(len(mlist))) if ym == "pooled" else [i]
        s = f"{ym:8s}"
        for g, cols in GROUPS:
            s += f" | {g:>4s}: "
            vals = []
            for l in labs:
                da, ol = data[l]
                d = pooled(da["N_data"], da["OmF_mean"], da["OmF_stdv"], rows, cols)
                o = pooled(ol["N_data"], ol["OmF_mean"], ol["OmF_stdv"], rows, cols)
                vals.append(f"{100 * (d - o) / o:+7.2f}")
            s += " ".join(vals)
        print(s)
    if a.species:
        rows = list(range(len(mlist)))
        print("\nper species, pooled " + a.start + "-" + a.end)
        print(f"{'species':14s} " + " ".join(f"{l:>8s}" for l in labs))
        for j, n in enumerate(NAMES):
            vals = []
            for l in labs:
                da, ol = data[l]
                d = pooled(da["N_data"], da["OmF_mean"], da["OmF_stdv"], rows, [j])
                o = pooled(ol["N_data"], ol["OmF_mean"], ol["OmF_stdv"], rows, [j])
                vals.append(f"{100 * (d - o) / o:+8.2f}")
            print(f"{n:14s} " + " ".join(vals))


if __name__ == "__main__":
    main()
