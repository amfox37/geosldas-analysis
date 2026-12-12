#!/usr/bin/env python3
"""Fraction of soil-moisture updates silently dropped in an update_type-12 GEOSldas run.

Background: builds of GEOSldas_GridComp before commit 03543ad left `swe_incr` uninitialized
in update_type 12 when no snow-cover obs are assimilated; the per-tile gate
`swe_incr_ensavg < SWE_threshold` then randomly skipped tiles. In update_type 12 the
SWE/tp1 thresholds are +/-HUGE, so in a correct run every tile whose centre lies inside the
(xcompact, ycompact) lat/lon ellipse of an assimilated obs gets a nonzero increment
(verified on the fixed c06a809 build). This script counts, per month, in-ellipse
tile-times with a zero SRFEXC increment.

Usage:
  dropped_update_fraction.py EXPDIR YYYYMM [YYYYMM ...] [--xc 1.25 --yc 1.25]
"""
import argparse
import os

import numpy as np
import netCDF4


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("expdir")
    ap.add_argument("months", nargs="+")
    ap.add_argument("--xc", type=float, default=1.25)
    ap.add_argument("--yc", type=float, default=1.25)
    ap.add_argument("--domain", default="SMAP_EASEv2_M36_GLOBAL")
    a = ap.parse_args()
    eid = os.path.basename(os.path.normpath(a.expdir))
    out = os.path.join(a.expdir, "output", a.domain)
    print(f"{eid}: in-ellipse tile-times with zero increment (xc={a.xc}, yc={a.yc})")
    print(f"{'month':7s} {'times':>5s} {'eligible':>9s} {'updated':>8s} {'dropped':>8s} {'drop %':>7s} {'outside-ellipse nonzero':>24s}")
    lat = lon = None
    for ym in a.months:
        y, m = ym[:4], ym[4:6]
        dA = os.path.join(out, "ana/ens_avg", "Y" + y, "M" + m)
        dC = os.path.join(out, "cat/ens_avg", "Y" + y, "M" + m)
        if not os.path.isdir(dA):
            print(f"{ym}: no output")
            continue
        ntimes = elig = upd = outside = 0
        for f in sorted(os.listdir(dA)):
            if "ldas_ObsFcstAna" not in f:
                continue
            t = f.split(".")[-2]
            with netCDF4.Dataset(os.path.join(dA, f)) as ds:
                af = ds["assim_flag"][:]
                msk = af == 1
                if msk.sum() == 0:
                    continue
                olat = ds["lat"][:][msk].astype("f8")
                olon = ds["lon"][:][msk].astype("f8")
            fi = os.path.join(dC, f"{eid}.catch_progn_incr.{t}.nc4")
            if not os.path.exists(fi):
                continue
            if lat is None:
                fa = os.path.join(dC, f"{eid}.inst3_1d_lndfcstana_Nt.{t}.nc4")
                src = fa if os.path.exists(fa) else fi
                with netCDF4.Dataset(src) as ds:
                    lat = ds["lat"][:].ravel().astype("f8")
                    lon = ds["lon"][:].ravel().astype("f8")
            with netCDF4.Dataset(fi) as ds:
                x = np.ma.filled(ds["SRFEXC_INCR"][:].astype("f8"), 0.0).ravel()
            x[np.abs(x) > 1e10] = 0.0
            nz = x != 0
            inside = np.zeros(lat.size, bool)
            for i0 in range(0, olat.size, 200):
                dl = (lon[:, None] - olon[None, i0:i0 + 200]) / a.xc
                dp = (lat[:, None] - olat[None, i0:i0 + 200]) / a.yc
                inside |= ((dl * dl + dp * dp) < 1.0).any(1)
            ntimes += 1
            elig += int(inside.sum())
            upd += int((inside & nz).sum())
            outside += int((~inside & nz).sum())
        drop = elig - upd
        pct = 100.0 * drop / elig if elig else float("nan")
        print(f"{ym:7s} {ntimes:5d} {elig:9d} {upd:8d} {drop:8d} {pct:6.1f}% {outside:24d}")


if __name__ == "__main__":
    main()
