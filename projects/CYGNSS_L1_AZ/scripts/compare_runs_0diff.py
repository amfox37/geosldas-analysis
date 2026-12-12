#!/usr/bin/env python3
"""Zero-diff check between two GEOSldas experiments for one month.

Compares variable VALUES (not file metadata) of
  - ana/ens_avg ldas_ObsFcstAna nc4 files (per 3-h analysis time),
  - cat/ens_avg collections (catch_progn_incr, inst3_1d_lndfcstana_Nt, tavg24_1d_lnd_Nt, ...),
  - restarts at the first of the following month (rs/ens*/), nc4 compared by variable,
    other files (e.g. .gz, binary seeds) compared after decompression / byte-wise.
Files are matched by the part of the name after the EXP_ID, so experiments with
different EXP_IDs can be compared.

Usage:
  compare_runs_0diff.py EXPDIR_A EXPDIR_B YYYYMM [--domain SMAP_EASEv2_M36_GLOBAL] [--ens 0,1,23]
"""
import argparse
import gzip
import os
import sys
from collections import defaultdict

import numpy as np
import netCDF4


def exp_id(expdir):
    return os.path.basename(os.path.normpath(expdir))


def files_by_suffix(d, eid):
    out = {}
    if not os.path.isdir(d):
        return out
    for f in sorted(os.listdir(d)):
        if f.startswith(eid + "."):
            out[f[len(eid) + 1:]] = os.path.join(d, f)
    return out


def nc_diff(fa, fb):
    """Return dict var -> (status, max_abs_diff, n_diff, n) for variables in either file."""
    res = {}
    with netCDF4.Dataset(fa) as a, netCDF4.Dataset(fb) as b:
        names = sorted(set(a.variables) | set(b.variables))
        for v in names:
            if v not in a.variables or v not in b.variables:
                res[v] = ("missing_in_" + ("A" if v not in a.variables else "B"), np.nan, -1, -1)
                continue
            va, vb = a.variables[v], b.variables[v]
            va.set_auto_mask(False)
            vb.set_auto_mask(False)
            xa, xb = np.asarray(va[...]), np.asarray(vb[...])
            if xa.shape != xb.shape:
                res[v] = ("shape %s vs %s" % (xa.shape, xb.shape), np.nan, -1, -1)
                continue
            if xa.dtype.kind in "fc":
                same = (xa == xb) | (np.isnan(xa) & np.isnan(xb))
            else:
                same = xa == xb
            nd = int((~same).sum())
            if nd == 0:
                res[v] = ("same", 0.0, 0, xa.size)
            else:
                if xa.dtype.kind in "fiuc":
                    d = np.abs(xa.astype("f8") - xb.astype("f8"))[~same]
                    mx = float(np.nanmax(d)) if d.size else np.nan
                else:
                    mx = np.nan
                res[v] = ("DIFF", mx, nd, xa.size)
    return res


def raw_same(fa, fb):
    opn = gzip.open if fa.endswith(".gz") else open
    with opn(fa, "rb") as a, opn(fb, "rb") as b:
        while True:
            ca, cb = a.read(1 << 20), b.read(1 << 20)
            if ca != cb:
                return False
            if not ca:
                return True


def is_nc(f):
    try:
        with open(f, "rb") as fh:
            m = fh.read(4)
        return m[:3] == b"CDF" or m == b"\x89HDF"
    except OSError:
        return False


def compare_dir(label, da, db, ea, eb, report):
    fa, fb = files_by_suffix(da, ea), files_by_suffix(db, eb)
    only_a, only_b = sorted(set(fa) - set(fb)), sorted(set(fb) - set(fa))
    common = sorted(set(fa) & set(fb))
    group_stats = defaultdict(lambda: {"files": 0, "files_diff": 0, "vars": defaultdict(lambda: [0, 0.0, 0])})
    raw_results = []
    for s in common:
        grp = s.split(".")[0] if not s.startswith("ens_avg.") else s.split(".")[1]
        g = group_stats[grp]
        g["files"] += 1
        if is_nc(fa[s]) and is_nc(fb[s]):
            r = nc_diff(fa[s], fb[s])
            if any(st != "same" for st, *_ in r.values()):
                g["files_diff"] += 1
            for v, (st, mx, nd, n) in r.items():
                if st != "same":
                    acc = g["vars"][v]
                    acc[0] += 1
                    acc[1] = np.nanmax([acc[1], mx]) if not np.isnan(mx) else acc[1]
                    acc[2] += max(nd, 0)
        else:
            same = raw_same(fa[s], fb[s])
            if not same:
                g["files_diff"] += 1
            raw_results.append((s, same))
    report.append("== %s" % label)
    report.append("   A: %s\n   B: %s" % (da, db))
    report.append("   common files %d, only in A %d, only in B %d" % (len(common), len(only_a), len(only_b)))
    for s in (only_a[:3] + only_b[:3]):
        report.append("     unmatched: %s" % s)
    for grp, g in sorted(group_stats.items()):
        report.append("   %-40s files %4d  differing %4d" % (grp, g["files"], g["files_diff"]))
        for v, (nf, mx, nd) in sorted(g["vars"].items()):
            report.append("      %-28s differs in %4d files, max|diff| %.4g, n values differing %d" % (v, nf, mx, nd))
    for s, same in raw_results:
        if not same:
            report.append("   raw/gz DIFF: %s" % s)
    return sum(g["files_diff"] for g in group_stats.values()) + len(only_a) + len(only_b)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("expA")
    ap.add_argument("expB")
    ap.add_argument("yyyymm")
    ap.add_argument("--domain", default="SMAP_EASEv2_M36_GLOBAL")
    ap.add_argument("--ens", default="0,1,23", help="ensemble members whose restarts to compare")
    args = ap.parse_args()

    ea, eb = exp_id(args.expA), exp_id(args.expB)
    y, m = args.yyyymm[:4], args.yyyymm[4:6]
    ny, nm = (int(y) + 1, 1) if m == "12" else (int(y), int(m) + 1)
    oa = os.path.join(args.expA, "output", args.domain)
    ob = os.path.join(args.expB, "output", args.domain)
    report = ["Zero-diff check %s vs %s, %s-%s (restarts at %04d-%02d-01)" % (ea, eb, y, m, ny, nm)]
    ndiff = 0
    for sub in ("ana/ens_avg", "cat/ens_avg"):
        ndiff += compare_dir(sub, os.path.join(oa, sub, "Y" + y, "M" + m), os.path.join(ob, sub, "Y" + y, "M" + m), ea, eb, report)
    for e in [int(x) for x in args.ens.split(",") if x]:
        sub = "rs/ens%04d" % e
        ndiff += compare_dir(sub, os.path.join(oa, sub, "Y%04d" % ny, "M%02d" % nm),
                             os.path.join(ob, sub, "Y%04d" % ny, "M%02d" % nm), ea, eb, report)
    report.append("RESULT: %s" % ("0-DIFF (all compared values identical)" if ndiff == 0 else "%d differing/unmatched files" % ndiff))
    print("\n".join(report))
    return 0 if ndiff == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
