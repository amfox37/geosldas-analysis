#!/usr/bin/env python3
"""Phase 1 of the "impact of not having the mask-4 filter" assessment.

Population = the GEOSldas read_obs_sm_ASCAT_HSAF QC EXCEPT the backscatter40_flag test (no mask-1
requirement either, the reader has none):
  SSM valid (not fill, valid_min..valid_max); surface_flag & 1 == 0; processing_flag & 3 == 0;
  wetland 0-9 %; topographic complexity 0-9 %; subsurface < 5 % (fill accepted); sensitivity > 1 dB.
Flag class from backscatter40_flag value:
  0 = 1 (usable, clean)      1 = 2 (slightly degraded, mask 1 clear)
  2 = 5 (usable + mask 4)    3 = 6 (degraded + mask 4)       4 = anything else (H139: 7/15)

Per calendar month (Metop-B and C read together), writes ../counts2/<prod>_<yyyymm>.npz with
 1b  per location x class (sparse over idx):  n, s_ssm, s_ssm2, s_sig, s_sig2, s_noise, s_noise2
     (ssm and noise in % saturation, sig = backscatter40 in dB); B and C pooled.
 1c  Metop-B / Metop-C pairs: same location_id, adjacent in time, |dt| < 2 h, one obs from each.
     d = ssm_B - ssm_C.  Aggregated per (location, classB*5 + classC):
     pkey = loc*25 + combo, pn, pd, pd2   (and the same for backscatter40: pg, pg2)
     dthist = histogram of |dt| (minutes, 0..720 by 10) of all adjacent same-location B/C obs (no cut).
Pairs are formed within one UTC day (pairs across midnight are dropped).

Usage: python3 -I accum2.py <outdir> <nproc> <yyyymm> [...]   |   ... --list <file>
"""
import os, sys, glob, time
import numpy as np, h5py
from multiprocessing import Pool

ROOT = '/discover/nobackup/projects/gmao/input/gmao_ops/obs/reanalysis/land/ASCAT/'
NLOC = 3300001
NC = 5
DTMAX = 2.0 / 24          # days
VALCLS = {1: 0, 2: 1, 5: 2, 6: 3}


def attr(v, name, default=None):
    a = v.attrs.get(name, default)
    if isinstance(a, np.ndarray):
        a = a.item() if a.size == 1 else a
    return a


def read_file(f):
    with h5py.File(f, 'r') as h:
        def rd(n):
            v = h[n]
            return v[:], attr(v, '_FillValue'), attr(v, 'valid_min'), attr(v, 'valid_max')
        loc, lf, lmin, lmax = rd('location_id')
        ssm, sf, smin, smax = rd('surface_soil_moisture')
        pf, pff, _, _ = rd('processing_flag')
        su, suf, _, _ = rd('surface_flag')
        ok = (loc != lf) & (loc >= lmin) & (loc <= lmax) & (ssm != sf) & (ssm >= smin) & (ssm <= smax)
        ok &= (pf != pff) & ((pf & 3) == 0) & (su != suf) & ((su & 1) == 0)
        if not ok.any():
            return None
        w, wf, _, _ = rd('wetland_fraction'); tc, tcf, _, _ = rd('topographic_complexity')
        ss, ssf, _, _ = rd('subsurface_scattering_probability')
        se, sef, _, _ = rd('surface_soil_moisture_sensitivity')
        sesc = attr(h['surface_soil_moisture_sensitivity'], 'scale_factor', 1e-7)
        w = w.astype(np.int16); tc = tc.astype(np.int16); ss = ss.astype(np.int16)
        ok &= (w != wf) & (w >= 0) & (w < 10) & (tc != tcf) & (tc >= 0) & (tc < 10)
        ok &= (ss == ssf) | (ss < 5)
        ok &= (se != sef) & (se * sesc > 1.0)
        if not ok.any():
            return None
        bs = h['backscatter40_flag'][:][ok]
        sg, sgf, sgmin, sgmax = rd('backscatter40'); sgsc = attr(h['backscatter40'], 'scale_factor', 1e-7)
        nz, nzf, _, _ = rd('surface_soil_moisture_noise'); nzsc = attr(h['surface_soil_moisture_noise'], 'scale_factor', 0.01)
        ssc = attr(h['surface_soil_moisture'], 'scale_factor', 0.01)
        sg = sg[ok]; nz = nz[ok]
        cls = np.full(bs.size, 4, np.int8)
        for v, c in VALCLS.items():
            cls[bs == v] = c
        return dict(loc=loc[ok].astype(np.int64), t=h['time'][:][ok], ssm=ssm[ok] * ssc,
                    sig=np.where((sg != sgf) & (sg >= sgmin) & (sg <= sgmax), sg * sgsc, np.nan),
                    noise=np.where(nz != nzf, nz * nzsc, np.nan), cls=cls)


def do_month(task):
    outdir, ym = task
    y, m = ym[:4], ym[4:]
    prod = 'H121' if int(y) < 2025 else 'H139'
    out = os.path.join(outdir, f'{prod}_{ym}.npz')
    if os.path.exists(out):
        return f'{out} exists, skipped'
    t0 = time.time()
    acc = {k: np.zeros((NC, NLOC), np.float64) for k in ('n', 's_ssm', 's_ssm2', 's_sig', 's_sig2', 's_noise', 's_noise2')}
    nsig = np.zeros((NC, NLOC), np.float64); nnz = np.zeros((NC, NLOC), np.float64)
    pk = []; pd = []; pg = []
    dthist = np.zeros(72, np.int64)
    nfiles = nerr = 0
    days = sorted({os.path.basename(f).split('_')[-5][:8]
                   for s in 'bc' for f in glob.glob(f'{ROOT}metop_{s}/Y{y}/M{m}/*.nc')})
    for d in days:
        parts = []
        for si, s in enumerate('bc'):
            for f in sorted(glob.glob(f'{ROOT}metop_{s}/Y{y}/M{m}/*_{d}??0000_*.nc')):
                nfiles += 1
                try:
                    r = read_file(f)
                except Exception as e:
                    print('ERR', f, e, flush=True); nerr += 1; continue
                if r is None:
                    continue
                r['sat'] = np.full(r['loc'].size, si, np.int8)
                parts.append(r)
        if not parts:
            continue
        D = {k: np.concatenate([p[k] for p in parts]) for k in parts[0]}
        # ---- 1b
        key = D['cls'].astype(np.int64) * NLOC + D['loc']
        def add(name, val, cnt=None):
            g = np.isfinite(val)
            acc[name].ravel()[:] += np.bincount(key[g], weights=val[g], minlength=NC * NLOC)
            if cnt is not None:
                cnt.ravel()[:] += np.bincount(key[g], minlength=NC * NLOC)
        acc['n'].ravel()[:] += np.bincount(key, minlength=NC * NLOC)
        add('s_ssm', D['ssm']); add('s_ssm2', D['ssm'] ** 2)
        add('s_sig', D['sig'], nsig); add('s_sig2', D['sig'] ** 2)
        add('s_noise', D['noise'], nnz); add('s_noise2', D['noise'] ** 2)
        # ---- 1c
        o = np.lexsort((D['t'], D['loc']))
        L = D['loc'][o]; T = D['t'][o]; S = D['sat'][o]
        adj = (L[1:] == L[:-1]) & (S[1:] != S[:-1])
        dt = np.abs(T[1:] - T[:-1])
        dthist += np.histogram(dt[adj] * 1440, bins=72, range=(0, 720))[0]
        sel = np.flatnonzero(adj & (dt < DTMAX))
        i, j = o[sel], o[sel + 1]
        b = np.where(D['sat'][i] == 0, i, j); c = np.where(D['sat'][i] == 0, j, i)
        pk.append(D['loc'][b] * 25 + D['cls'][b].astype(np.int64) * 5 + D['cls'][c])
        pd.append(D['ssm'][b] - D['ssm'][c]); pg.append(D['sig'][b] - D['sig'][c])
    # aggregate pairs
    if pk:
        K = np.concatenate(pk); Dd = np.concatenate(pd); Gg = np.concatenate(pg)
        uk, inv = np.unique(K, return_inverse=True)
        gok = np.isfinite(Gg)
        pn = np.bincount(inv); pdd = np.bincount(inv, Dd); pd2 = np.bincount(inv, Dd ** 2)
        pgn = np.bincount(inv[gok], minlength=uk.size); pgg = np.bincount(inv[gok], Gg[gok], minlength=uk.size)
        pg2 = np.bincount(inv[gok], Gg[gok] ** 2, minlength=uk.size)
    else:
        uk = np.zeros(0, np.int64); pn = pdd = pd2 = pgn = pgg = pg2 = np.zeros(0)
    idx = np.flatnonzero(acc['n'].sum(0) > 0).astype(np.int32)
    tmp = out[:-4] + '.tmp.npz'
    np.savez_compressed(tmp, idx=idx, **{k: v[:, idx].astype(np.float32 if k == 'n' else np.float64) for k, v in acc.items()},
                        nsig=nsig[:, idx].astype(np.float32), nnoise=nnz[:, idx].astype(np.float32),
                        pkey=uk, pn=pn.astype(np.int32), pd=pdd, pd2=pd2, pgn=pgn.astype(np.int32), pg=pgg, pg2=pg2,
                        dthist=dthist, nfiles=nfiles, nerr=nerr, ndays=len(days))
    os.replace(tmp, out)
    ncls = acc['n'].sum(1)
    return (f'{prod} {ym}: days {len(days)} files {nfiles} err {nerr} obs {int(ncls.sum())} '
            f'class% {np.round(100*ncls/ncls.sum(),2).tolist()} pairs {int(pn.sum())} '
            f'dt<2h share {dthist[:12].sum()/max(dthist.sum(),1):.2f} {time.time()-t0:.0f}s')


if __name__ == '__main__':
    outdir, nproc = sys.argv[1], int(sys.argv[2])
    specs = [s.strip() for s in open(sys.argv[4]) if s.strip()] if sys.argv[3] == '--list' else sys.argv[3:]
    os.makedirs(outdir, exist_ok=True)
    with Pool(nproc) as pool:
        for r in pool.imap_unordered(do_month, [(outdir, s) for s in specs]):
            print(r, flush=True)
