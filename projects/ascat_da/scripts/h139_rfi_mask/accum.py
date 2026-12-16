#!/usr/bin/env python3
"""Accumulate per-location_id counts of backscatter40_flag mask 4 for one or more satellite-months.

Reads every hourly H SAF ASCAT swath file (H121 CDR <= 2024, H139 ICDR >= 2025) from the GMAO ops
tree (our own ASCAT_SSM_CDR/H121 dirs are tarred/empty) and writes one compressed .npz per
satellite-month into ../counts/:  <prod>_<sat>_<yyyymm>.npz

Populations (all need: SSM valid [not fill, within valid_min..valid_max], processing_flag & 3 == 0,
surface_flag & 1 == 0, backscatter40_flag not fill and mask 1 set):
  pop 0 "A": exactly that (the brief's population)
  pop 1 "R": A plus the rest of the GEOSldas read_obs_sm_ASCAT_HSAF QC except mask 4:
             wetland 0-9 %, topographic complexity 0-9 %, subsurface < 5 % (fill accepted),
             SSM sensitivity > 1 dB
Arrays are stored sparse: idx = location_ids with any pop-A obs in the month, and for those
  N[pop, dir, :], K[pop, dir, :]   (dir 0 asc, 1 desc; K = obs with backscatter40_flag & 4)
  lat, lon (int32 micro-deg, first occurrence), dmax (max |lat/lon| deviation seen within month, micro-deg)
  ND[:], S2[:]  number of / sum of squared consecutive-obs SSM differences (pop A, % sat),
                consecutive in time within the month, any orbit.
  B[pop, :]  pop obs with mask 2 set (to confirm masks 2+4 behaviour in H139)
Scalars: nfiles, nerr, nobs_all.

Fills / valid ranges are read from each file's variable attributes (h5py; uint16 flag kept uint16).

Usage: python3 -I accum.py <outdir> <nproc> <sat:yyyymm> [<sat:yyyymm> ...]
       python3 -I accum.py <outdir> <nproc> --list <file with one sat:yyyymm per line>
"""
import os, sys, glob, time
import numpy as np, h5py
from multiprocessing import Pool

ROOT = '/discover/nobackup/projects/gmao/input/gmao_ops/obs/reanalysis/land/ASCAT/'
NLOC = 3300001


def attr(v, name, default=None):
    a = v.attrs.get(name, default)
    if isinstance(a, np.ndarray):
        a = a.item() if a.size == 1 else a
    return a


def readv(h, name):
    v = h[name]
    return v[:], attr(v, '_FillValue'), attr(v, 'valid_min'), attr(v, 'valid_max')


def do_month(task):
    outdir, sat, ym = task
    y, m = ym[:4], ym[4:]
    prod = 'H121' if int(y) < 2025 else 'H139'
    out = os.path.join(outdir, f'{prod}_{sat}_{ym}.npz')
    if os.path.exists(out):
        return f'{out} exists, skipped'
    files = sorted(glob.glob(f'{ROOT}metop_{sat}/Y{y}/M{m}/*.nc'),
                   key=lambda f: f.split('_')[-5])           # sort by sensing start time
    t0 = time.time()
    N = np.zeros((2, 2, NLOC), np.int32); K = np.zeros((2, 2, NLOC), np.int32)
    B = np.zeros((2, NLOC), np.int32)
    lat0 = np.full(NLOC, np.iinfo(np.int32).min, np.int32); lon0 = lat0.copy()
    dmax = np.zeros(NLOC, np.int32)
    last = np.full(NLOC, np.nan, np.float32)
    ND = np.zeros(NLOC, np.int32); S2 = np.zeros(NLOC, np.float64)
    nerr = 0; nall = 0; versions = set()
    for f in files:
        try:
            with h5py.File(f, 'r') as h:
                v_ = attr(h, 'software_version', '?'); versions.add(v_.decode() if isinstance(v_, bytes) else str(v_))
                loc, lf, lmin, lmax = readv(h, 'location_id')
                ssm, sf, smin, smax = readv(h, 'surface_soil_moisture')
                pf, pff, _, _ = readv(h, 'processing_flag')
                su, suf, _, _ = readv(h, 'surface_flag')
                bs, bsf, _, _ = readv(h, 'backscatter40_flag')
                ad, adf, _, _ = readv(h, 'as_des_pass')
                tt = h['time'][:]
                nall += loc.size
                ok = (loc != lf) & (loc >= lmin) & (loc <= lmax)
                ok &= (ssm != sf) & (ssm >= smin) & (ssm <= smax)
                ok &= (pf != pff) & ((pf & 3) == 0)
                ok &= (su != suf) & ((su & 1) == 0)
                ok &= (bs != bsf) & ((bs & 1) != 0)
                ok &= (ad == 0) | (ad == 1)
                if not ok.any():
                    continue
                # extra reader QC (pop R)
                w, wf, _, _ = readv(h, 'wetland_fraction')
                tc, tcf, _, _ = readv(h, 'topographic_complexity')
                ss, ssf, _, _ = readv(h, 'subsurface_scattering_probability')
                se, sef, _, _ = readv(h, 'surface_soil_moisture_sensitivity')
                sscale = attr(h['surface_soil_moisture_sensitivity'], 'scale_factor', 1e-7)
                la = h['latitude'][:]; lo = h['longitude'][:]
        except Exception as e:
            print('ERR', f, e, flush=True); nerr += 1; continue
        w = w.astype(np.int16); tc = tc.astype(np.int16); ss = ss.astype(np.int16)
        okR = ok & (w != wf) & (w >= 0) & (w < 10) & (tc != tcf) & (tc >= 0) & (tc < 10)
        okR &= (ss == ssf) | (ss < 5)
        okR &= (se != sef) & (se * sscale > 1.0)
        k4 = (bs & 4) != 0; k2 = (bs & 2) != 0
        for p, sel in ((0, ok), (1, okR)):
            for d in (0, 1):
                s = sel & (ad == d)
                l = loc[s]
                N[p, d] += np.bincount(l, minlength=NLOC).astype(np.int32)
                K[p, d] += np.bincount(l[k4[s]], minlength=NLOC).astype(np.int32)
            B[p] += np.bincount(loc[sel & k2], minlength=NLOC).astype(np.int32)
        # lat/lon lookup + consistency
        l = loc[ok]; la = la[ok]; lo = lo[ok]
        new = lat0[l] == np.iinfo(np.int32).min
        lat0[l[new]] = la[new]; lon0[l[new]] = lo[new]
        dlon = np.abs(lo.astype(np.int64) - lon0[l]); dlon = np.minimum(dlon, 360000000 - dlon)
        dev = np.maximum(np.abs(la.astype(np.int64) - lat0[l]), dlon).astype(np.int32)
        np.maximum.at(dmax, l, dev)
        # consecutive-obs SSM differences (pop A), time-ordered
        o = np.argsort(tt[ok], kind='stable')
        lo_, so_ = l[o], ssm[ok][o].astype(np.float32) * 0.01
        _, first = np.unique(lo_, return_index=True)
        lf_ = lo_[first]; d = so_[first] - last[lf_]
        g = np.isfinite(d)
        ND[lf_[g]] += 1; S2[lf_[g]] += d[g].astype(np.float64) ** 2
        # within-file repeats: chain them too
        rest = np.ones(lo_.size, bool); rest[first] = False
        if rest.any():
            # process remaining occurrences in time order, one rank at a time (rare: swath overlaps)
            idx_sorted = np.lexsort((np.arange(lo_.size), lo_))
            ls = lo_[idx_sorted]; ss_ = so_[idx_sorted]
            same = ls[1:] == ls[:-1]
            dd = ss_[1:][same] - ss_[:-1][same]
            np.add.at(ND, ls[1:][same], 1); np.add.at(S2, ls[1:][same], dd.astype(np.float64) ** 2)
        # last value per location = last in time order
        lastpos = np.unique(lo_[::-1], return_index=True)[1]
        lastpos = lo_.size - 1 - lastpos
        last[lo_[lastpos]] = so_[lastpos]
    idx = np.flatnonzero(N[0].sum(0) > 0).astype(np.int32)
    tmp = out[:-4] + '.tmp.npz'
    np.savez_compressed(tmp, idx=idx, N=N[:, :, idx], K=K[:, :, idx], B=B[:, idx],
                        lat=lat0[idx], lon=lon0[idx], dmax=dmax[idx], ND=ND[idx],
                        S2=S2[idx].astype(np.float32), nfiles=len(files), nerr=nerr,
                        nobs_all=nall, versions=np.array(sorted(versions)))
    os.replace(tmp, out)
    return (f'{prod} {sat} {ym}: files {len(files)} err {nerr} obs {nall} popA {N[0].sum()} '
            f'popR {N[1].sum()} K4A {K[0].sum()} locs {idx.size} dmax {dmax.max()} '
            f'ver {sorted(versions)} {time.time()-t0:.0f}s')


if __name__ == '__main__':
    outdir, nproc = sys.argv[1], int(sys.argv[2])
    if sys.argv[3] == '--list':
        specs = [s.strip() for s in open(sys.argv[4]) if s.strip()]
    else:
        specs = sys.argv[3:]
    tasks = [(outdir,) + tuple(s.split(':')) for s in specs]
    os.makedirs(outdir, exist_ok=True)
    with Pool(nproc) as pool:
        for r in pool.imap_unordered(do_month, tasks):
            print(r, flush=True)
