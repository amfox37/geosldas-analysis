#!/usr/bin/env python3
"""Static RFI mask from H121 backscatter40_flag mask 4: build, test, stability, apply to H139.

Input : ../counts/<prod>_<sat>_<yyyymm>.npz from accum.py
Cache : ../counts_yearly/<prod>_<sat>_<yyyy>.npz (dense yearly sums, built on first use)
Output: ../results.txt (all tables), ../results.npz (key arrays), figures by plots.py

Populations: pop 0 "A" = brief population (SSM valid, processing_flag&3==0, not open water,
bsflag not fill + mask 1); pop 1 "R" = A + rest of GEOSldas reader QC except mask 4.
Masks are always BUILT from pop A, 2015-2023, Metop-B+C pooled, unless stated otherwise.

Usage: python3 -I analyze.py [THR for section 6, default: auto]
"""
import os, sys, glob
import numpy as np

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CNT = os.path.join(HERE, 'counts'); YCACHE = os.path.join(HERE, 'counts_yearly')
NLOC = 3300001
THRS = [0.1, 0.2, 0.3, 0.5, 0.7]
NMINS = [50, 100, 200]
NMIN = 100
OUT = open(os.path.join(HERE, 'results.txt'), 'w')


def P(*a):
    s = ' '.join(str(x) for x in a)
    print(s, flush=True); OUT.write(s + '\n'); OUT.flush()


def prod_of(year):
    return 'H121' if year < 2025 else 'H139'


def months_avail(sat, year):
    return sorted(glob.glob(f'{CNT}/{prod_of(year)}_{sat}_{year}??.npz'))


def load_month(f):
    """dense N,K (2 pops, 2 dirs), B (2 pops), ND, S2 for one sat-month file."""
    z = np.load(f)
    idx = z['idx']
    N = np.zeros((2, 2, NLOC), np.int32); K = np.zeros((2, 2, NLOC), np.int32)
    N[:, :, idx] = z['N']; K[:, :, idx] = z['K']
    B = np.zeros((2, NLOC), np.int32); B[:, idx] = z['B']
    ND = np.zeros(NLOC, np.int32); ND[idx] = z['ND']
    S2 = np.zeros(NLOC, np.float64); S2[idx] = z['S2']
    return dict(N=N, K=K, B=B, ND=ND, S2=S2, idx=idx, lat=z['lat'], lon=z['lon'], dmax=z['dmax'],
                nfiles=int(z['nfiles']), nerr=int(z['nerr']), versions=list(z['versions']))


def yearly(sat, year):
    os.makedirs(YCACHE, exist_ok=True)
    c = f'{YCACHE}/{prod_of(year)}_{sat}_{year}.npz'
    fs = months_avail(sat, year)
    if not fs:
        return None
    if not os.path.exists(c):
        acc = None
        for f in fs:
            m = load_month(f)
            if acc is None:
                acc = {k: m[k].astype(np.int64 if k != 'S2' else np.float64) for k in ('N', 'K', 'B', 'ND', 'S2')}
                acc['nfiles'] = 0; acc['nerr'] = 0; acc['nmon'] = 0
            else:
                for k in ('N', 'K', 'B', 'ND', 'S2'):
                    acc[k] += m[k]
            acc['nfiles'] += m['nfiles']; acc['nerr'] += m['nerr']; acc['nmon'] += 1
        idx = np.flatnonzero(acc['N'][0].sum(0) > 0).astype(np.int32)
        np.savez_compressed(c, idx=idx, N=acc['N'][:, :, idx].astype(np.int32),
                            K=acc['K'][:, :, idx].astype(np.int32), B=acc['B'][:, idx].astype(np.int32),
                            ND=acc['ND'][idx].astype(np.int32), S2=acc['S2'][idx],
                            nfiles=acc['nfiles'], nerr=acc['nerr'], nmon=acc['nmon'])
    z = np.load(c)
    return z


def agg(sats_years, pop=0, dirs=(0, 1), what=('N', 'K')):
    """Sum dense arrays over (sat, year) pairs."""
    out = {w: np.zeros(NLOC, np.float64 if w == 'S2' else np.int64) for w in what}
    for sat, year in sats_years:
        z = yearly(sat, year)
        if z is None:
            continue
        idx = z['idx']
        for w in what:
            a = z[w]
            if w in ('N', 'K'):
                a = a[pop][list(dirs)].sum(0)
            elif w == 'B':
                a = a[pop]
            out[w][idx] += a
    return out


def frac(N, K, nmin):
    f = np.full(NLOC, np.nan)
    q = N >= nmin
    f[q] = K[q] / N[q]
    return f


def scores(mask, N, K):
    """hit, false-alarm, removed-static, removed-real for test counts N,K on a boolean location mask."""
    Kt, Nt = K.sum(), N.sum()
    Km, Nm = K[mask].sum(), N[mask].sum()
    return dict(hit=Km / max(Kt, 1), fa=(Nm - Km) / max(Nm, 1), rem_static=Nm / max(Nt, 1),
                rem_real=Kt / max(Nt, 1), nobs=int(Nt))


BUILD = [('b', y) for y in range(2015, 2024)] + [('c', y) for y in range(2019, 2024)]
SATS = {'B': ['b'], 'C': ['c'], 'B+C': ['b', 'c']}


def main():
    res = {}
    # ---------------------------------------------------------------- 1. data + grid check
    P('=' * 100); P('1. DATA AND GRID CHECK'); P('=' * 100)
    lat = np.full(NLOC, np.iinfo(np.int32).min, np.int64); lon = lat.copy()
    dmax_lat = 0; dmax_lon = 0; dmax_within = 0
    seen121 = np.zeros(NLOC, bool); seen139 = np.zeros(NLOC, bool)
    P(f'{"prod":5s} {"sat":3s} {"year":4s} {"months":>6s} {"files":>6s} {"err":>4s} {"popA obs":>12s} {"popR obs":>12s} {"mask4 frac A":>12s} {"mask2 frac A":>12s}  versions')
    for sat in 'bc':
        for year in range(2015, 2027):
            fs = months_avail(sat, year)
            if not fs:
                continue
            vers = set(); nf = ne = 0
            for f in fs:
                z = np.load(f)
                idx = z['idx']; la = z['lat'].astype(np.int64); lo = z['lon'].astype(np.int64)
                vers.update(str(v) for v in z['versions']); nf += int(z['nfiles']); ne += int(z['nerr'])
                dmax_within = max(dmax_within, int(z['dmax'].max()))
                new = lat[idx] == np.iinfo(np.int32).min
                lat[idx[new]] = la[new]; lon[idx[new]] = lo[new]
                old = ~new
                if old.any():
                    dmax_lat = max(dmax_lat, int(np.abs(la[old] - lat[idx[old]]).max()))
                    dl = np.abs(lo[old] - lon[idx[old]]); dl = np.minimum(dl, 360000000 - dl)
                    dmax_lon = max(dmax_lon, int(dl.max()))
                (seen121 if year < 2025 else seen139)[idx] = True
            y = yearly(sat, year)
            NA = y['N'][0].sum(); NR = y['N'][1].sum(); KA = y['K'][0].sum(); BA = y['B'][0].sum()
            P(f'{prod_of(year):5s} {sat:3s} {year:4d} {len(fs):6d} {nf:6d} {ne:4d} {NA:12d} {NR:12d} '
              f'{KA/NA:12.4f} {BA/NA:12.4f}  {sorted(vers)}')
    P(f'\nlat/lon of each location_id, max deviation over ALL sat-months (H121 + H139): '
      f'lat {dmax_lat*1e-6:.2e} deg, lon {dmax_lon*1e-6:.2e} deg; within-month max {dmax_within*1e-6:.2e} deg')
    n139 = seen139.sum(); both = (seen139 & seen121).sum()
    P(f'H139 locations (pop A, any month 2025-26): {n139}; also present in H121 2015-24: {both} '
      f'({100*both/n139:.3f}%); H121-only locations: {(seen121 & ~seen139).sum()}')
    good = lat != np.iinfo(np.int32).min
    np.savez_compressed(os.path.join(HERE, 'grid_lookup.npz'), location_id=np.flatnonzero(good).astype(np.int32),
                        lat=(lat[good] * 1e-6).astype(np.float32), lon=(lon[good] * 1e-6).astype(np.float32))
    latd = np.where(good, lat * 1e-6, np.nan); lond = np.where(good, lon * 1e-6, np.nan)

    # ---------------------------------------------------------------- 3. build masks
    P('\n' + '=' * 100); P('3. CANDIDATE MASKS: build period 2015-2023, Metop-B (2015-23) + Metop-C (2019-04..2023) pooled, pop A'); P('=' * 100)
    bld = agg(BUILD, pop=0)
    Nb, Kb = bld['N'], bld['K']
    P(f'build obs: {Nb.sum()}, mask-4 obs: {Kb.sum()} ({100*Kb.sum()/Nb.sum():.2f}%), locations with obs: {(Nb>0).sum()}')
    for nmin in NMINS:
        f = frac(Nb, Kb, nmin); q = np.isfinite(f)
        P(f'\nN >= {nmin}: qualifying locations {q.sum()} ({100*Nb[q].sum()/Nb.sum():.2f}% of build obs, '
          f'{100*Kb[q].sum()/Kb.sum():.2f}% of build mask-4 obs)')
        P(f'  {"thr":>5s} {"masked pts":>11s} {"% of qual pts":>13s} {"% build obs on mask":>20s} {"% build mask4 obs on mask":>26s}')
        for t in THRS:
            m = f > t
            P(f'  {t:5.2f} {m.sum():11d} {100*m.sum()/q.sum():13.2f} {100*Nb[m].sum()/Nb.sum():20.2f} {100*Kb[m].sum()/Kb.sum():26.2f}')
    f = frac(Nb, Kb, NMIN); q = np.isfinite(f)
    hist, edges = np.histogram(f[q], bins=50, range=(0, 1), weights=Nb[q])
    hist_pts, _ = np.histogram(f[q], bins=50, range=(0, 1))
    w = Nb[q] / Nb[q].sum()
    P(f'\nN-weighted f distribution (N>={NMIN}): f<0.05 {100*w[f[q]<0.05].sum():.1f}%, 0.05-0.2 {100*w[(f[q]>=0.05)&(f[q]<0.2)].sum():.1f}%, '
      f'0.2-0.8 {100*w[(f[q]>=0.2)&(f[q]<=0.8)].sum():.1f}%, 0.8-0.95 {100*w[(f[q]>0.8)&(f[q]<=0.95)].sum():.1f}%, >0.95 {100*w[f[q]>0.95].sum():.1f}%')
    P('  N-weighted histogram (bin start: % of obs):')
    P('  ' + '  '.join(f'{edges[i]:.2f}:{100*hist[i]/hist.sum():.2f}' for i in range(50)))
    res.update(f_build=f.astype(np.float32), N_build=Nb.astype(np.int32), K_build=Kb.astype(np.int32),
               hist=hist, hist_pts=hist_pts, edges=edges, lat=latd.astype(np.float32), lon=lond.astype(np.float32))

    # ---------------------------------------------------------------- 4. test on 2024
    P('\n' + '=' * 100); P('4. OUT-OF-SAMPLE TEST: masks from 2015-23 (pop A, N>=100) applied to H121 2024'); P('=' * 100)
    P('hit = 2024 mask-4 obs on masked pts / all 2024 mask-4 obs;  FA = 2024 obs on masked pts with mask 4 clear / all 2024 obs on masked pts')
    P('rem_static = fraction of 2024 obs on masked pts;  rem_real = fraction of 2024 obs with mask 4 set')
    tab4 = {}
    for pop, pname in ((0, 'pop A (brief population)'), (1, 'pop R (full reader QC except mask 4)')):
        P(f'\n--- {pname} ---')
        P(f'{"sat":4s} {"thr":>5s} {"hit":>7s} {"FA":>7s} {"rem_static":>10s} {"rem_real":>9s} {"nobs 2024":>11s}   | in-sample 2024 f>thr (upper bound): hit / FA')
        for sname, sats in SATS.items():
            te = agg([(s, 2024) for s in sats], pop=pop)
            fin = frac(te['N'], te['K'], 30)
            for t in THRS:
                s = scores(f > t, te['N'], te['K'])
                si = scores(fin > t, te['N'], te['K'])
                tab4[(pop, sname, t)] = s
                P(f'{sname:4s} {t:5.2f} {s["hit"]:7.3f} {s["fa"]:7.3f} {s["rem_static"]:10.4f} {s["rem_real"]:9.4f} {s["nobs"]:11d}   | {si["hit"]:.3f} / {si["fa"]:.3f}')
    res['tab4'] = np.array([[k[0], {'B': 0, 'C': 1, 'B+C': 2}[k[1]], k[2], v['hit'], v['fa'], v['rem_static'], v['rem_real']]
                            for k, v in tab4.items()])
    # N-min sensitivity
    P('\nN-min sensitivity (B+C, pop A, 2024): hit / FA / rem_static')
    teA = agg([(s, 2024) for s in 'bc'], pop=0)
    for nmin in NMINS:
        fn = frac(Nb, Kb, nmin)
        P(f'  N>={nmin:3d}: ' + '  '.join(f'f>{t}: {scores(fn>t, teA["N"], teA["K"])["hit"]:.3f}/{scores(fn>t, teA["N"], teA["K"])["fa"]:.3f}/{scores(fn>t, teA["N"], teA["K"])["rem_static"]:.3f}' for t in THRS))
    P(f'  (min N per location over the build period: {Nb[Nb>0].min()}, 1st percentile {np.percentile(Nb[Nb>0],1):.0f}: every location qualifies, so N-min is moot)')
    # recent build periods (proxy for "build from 2024, apply to 2025")
    P('\nRecent build periods tested on 2024 (B+C, pop A): hit / FA / rem_static (rem_real 2024 = %.3f)' % (teA['K'].sum() / teA['N'].sum()))
    for lab, yrs in (('2023 only', [2023]), ('2022-23', [2022, 2023]), ('2021-23', [2021, 2022, 2023])):
        br = agg([(s, y) for s in 'bc' for y in yrs], pop=0)
        fr = frac(br['N'], br['K'], 30)
        P(f'  {lab:9s}: ' + '  '.join(f'f>{t}: {scores(fr>t, teA["N"], teA["K"])["hit"]:.3f}/{scores(fr>t, teA["N"], teA["K"])["fa"]:.3f}/{scores(fr>t, teA["N"], teA["K"])["rem_static"]:.3f}' for t in THRS))
    # asc/desc separate masks
    P('\nAsc/desc: masks built per orbit direction (2015-23) applied to same-direction 2024 obs, vs the combined mask (B+C, pop A)')
    P(f'{"thr":>5s} {"combined hit/FA":>16s} {"per-dir hit/FA":>16s}   asc-only obs: comb / own    desc-only obs: comb / own')
    fd = []; ted = []
    for d in (0, 1):
        bd = agg(BUILD, pop=0, dirs=(d,)); fd.append(frac(bd['N'], bd['K'], NMIN // 2))
        ted.append(agg([(s, 2024) for s in 'bc'], pop=0, dirs=(d,)))
    Pd = {}
    for t in THRS:
        Kc = Nc = Km_c = Nm_c = Km_o = Nm_o = 0; parts = []
        for d in (0, 1):
            Nt, Kt = ted[d]['N'], ted[d]['K']
            mc = f > t; mo = np.nan_to_num(fd[d], nan=-1) > t
            sc = scores(mc, Nt, Kt); so = scores(mo, Nt, Kt); parts.append((sc, so))
            Kc += Kt.sum(); Km_c += Kt[mc].sum(); Nm_c += Nt[mc].sum(); Km_o += Kt[mo].sum(); Nm_o += Nt[mo].sum()
        hc, fac = Km_c / Kc, (Nm_c - Km_c) / Nm_c; ho, fao = Km_o / Kc, (Nm_o - Km_o) / Nm_o
        Pd[t] = (hc, fac, ho, fao)
        P(f'{t:5.2f} {hc:7.3f}/{fac:.3f}      {ho:7.3f}/{fao:.3f}       {parts[0][0]["hit"]:.3f}/{parts[0][0]["fa"]:.3f} vs {parts[0][1]["hit"]:.3f}/{parts[0][1]["fa"]:.3f}'
          f'      {parts[1][0]["hit"]:.3f}/{parts[1][0]["fa"]:.3f} vs {parts[1][1]["hit"]:.3f}/{parts[1][1]["fa"]:.3f}')
    fa_, fd_ = fd
    qq = np.isfinite(fa_) & np.isfinite(fd_)
    P(f'asc vs desc f (2015-23, N>={NMIN//2} each): r = {np.corrcoef(fa_[qq], fd_[qq])[0,1]:.3f}; '
      f'pts with f>0.5 in one dir but <0.2 in the other: {((fa_[qq]>0.5)&(fd_[qq]<0.2)).sum()} asc-only, {((fd_[qq]>0.5)&(fa_[qq]<0.2)).sum()} desc-only, '
      f'of {((fa_[qq]>0.5)|(fd_[qq]>0.5)).sum()} with f>0.5 in either')
    res.update(f_asc=fa_.astype(np.float32), f_desc=fd_.astype(np.float32))

    # ---------------------------------------------------------------- 5. stability
    P('\n' + '=' * 100); P('5. STABILITY'); P('=' * 100)
    e = agg([('b', y) for y in (2016, 2017, 2018)]); l = agg([('b', y) for y in (2022, 2023, 2024)])
    fe = frac(e['N'], e['K'], NMIN); fl = frac(l['N'], l['K'], NMIN)
    qq = np.isfinite(fe) & np.isfinite(fl)
    on = qq & (fe <= 0.5) & (fl > 0.5); off = qq & (fe > 0.5) & (fl <= 0.5)
    P(f'Drift, Metop-B f 2016-18 vs 2022-24 (N>={NMIN} in both, {qq.sum()} pts): r = {np.corrcoef(fe[qq], fl[qq])[0,1]:.3f}, '
      f'median |df| = {np.median(np.abs(fe[qq]-fl[qq])):.3f}, mean f {np.average(fe[qq], weights=e["N"][qq]):.3f} -> {np.average(fl[qq], weights=l["N"][qq]):.3f} (N-weighted)')
    P(f'  f>0.5 early: {(qq&(fe>0.5)).sum()}, late: {(qq&(fl>0.5)).sum()}; switched on (<=0.5 -> >0.5): {on.sum()}, switched off: {off.sum()}; '
      f'kept: {(qq&(fe>0.5)&(fl>0.5)).sum()}')
    for t in (0.2, 0.3, 0.7):
        P(f'  at f={t}: early {(qq&(fe>t)).sum()}, late {(qq&(fl>t)).sum()}, on {(qq&(fe<=t)&(fl>t)).sum()}, off {(qq&(fe>t)&(fl<=t)).sum()}')
    # early-built mask tested on late period vs late in-sample
    for t in (0.3, 0.5):
        s1 = scores(np.nan_to_num(fe, nan=-1) > t, l['N'], l['K'])
        P(f'  mask from B 2016-18 (f>{t}) applied to B 2022-24: hit {s1["hit"]:.3f}, FA {s1["fa"]:.3f}')
    res.update(f_early=fe.astype(np.float32), f_late=fl.astype(np.float32))
    bB = agg([('b', y) for y in range(2020, 2025)]); bC = agg([('c', y) for y in range(2020, 2025)])
    fB = frac(bB['N'], bB['K'], NMIN); fC = frac(bC['N'], bC['K'], NMIN)
    qq = np.isfinite(fB) & np.isfinite(fC)
    P(f'\nSatellites, f Metop-B vs Metop-C 2020-24 ({qq.sum()} pts): r = {np.corrcoef(fB[qq], fC[qq])[0,1]:.3f}, median |df| = {np.median(np.abs(fB[qq]-fC[qq])):.3f}, '
      f'f>0.5: B {(qq&(fB>0.5)).sum()}, C {(qq&(fC>0.5)).sum()}, both {(qq&(fB>0.5)&(fC>0.5)).sum()}; '
      f'overall mask-4 rate B {bB["K"].sum()/bB["N"].sum():.4f}, C {bC["K"].sum()/bC["N"].sum():.4f}')
    for t in (0.3, 0.5):
        s1 = scores(np.nan_to_num(fB, nan=-1) > t, bC['N'], bC['K'])
        P(f'  mask from B 2020-24 (f>{t}) applied to C 2020-24: hit {s1["hit"]:.3f}, FA {s1["fa"]:.3f}')
    res.update(f_B2024=fB.astype(np.float32), f_C2024=fC.astype(np.float32))
    # year-by-year rate and hit (static 2015-23 mask) per year 2015-2024, B, to see trend
    P('\nPer-year Metop-B (pop A): mask-4 rate, and hit/FA of the 2015-23 f>0.5 / f>0.3 masks (in-sample before 2024)')
    for y in range(2015, 2025):
        a = agg([('b', y)])
        s5 = scores(f > 0.5, a['N'], a['K']); s3 = scores(f > 0.3, a['N'], a['K'])
        P(f'  {y}: rate {a["K"].sum()/a["N"].sum():.4f}  f>0.5 hit {s5["hit"]:.3f} FA {s5["fa"]:.3f}   f>0.3 hit {s3["hit"]:.3f} FA {s3["fa"]:.3f}')
    # seasonality: monthly 2024 B+C
    P('\nSeasonality: monthly H121 2024 (B+C, pop A), static 2015-23 masks')
    P(f'{"month":6s} {"rate":>6s} ' + ' '.join(f'{"hit"+str(t):>8s} {"FA"+str(t):>7s}' for t in THRS))
    mon = []
    for mth in range(1, 13):
        Nm = np.zeros(NLOC, np.int64); Km = np.zeros(NLOC, np.int64)
        for s in 'bc':
            fn = f'{CNT}/H121_{s}_2024{mth:02d}.npz'
            if not os.path.exists(fn):
                continue
            z = np.load(fn); Nm[z['idx']] += z['N'][0].sum(0); Km[z['idx']] += z['K'][0].sum(0)
        row = [mth, Km.sum() / Nm.sum()]
        for t in THRS:
            s = scores(f > t, Nm, Km); row += [s['hit'], s['fa']]
        mon.append(row)
        P(f'{mth:6d} {row[1]:6.3f} ' + ' '.join(f'{row[2+2*i]:8.3f} {row[3+2*i]:7.3f}' for i in range(len(THRS))))
    res['monthly2024'] = np.array(mon)

    # ---------------------------------------------------------------- 6. apply to H139
    P('\n' + '=' * 100); P('6. APPLY TO H139'); P('=' * 100)
    if len(sys.argv) > 1:
        THR = float(sys.argv[1])
    else:
        # best = highest threshold among those meeting hit>=0.8 & FA<=0.2 (pooled, pop A); else max (hit - FA); else 0.5
        ok = [t for t in THRS if tab4[(0, 'B+C', t)]['hit'] >= 0.8 and tab4[(0, 'B+C', t)]['fa'] <= 0.2]
        THR = ok[-1] if ok else max(THRS, key=lambda t: tab4[(0, 'B+C', t)]['hit'] - tab4[(0, 'B+C', t)]['fa'])
    P(f'threshold used: f > {THR} (N >= {NMIN}); masked locations: {(f > THR).sum()}')
    mask = f > THR
    P(f'{"month":7s} ' + ' '.join(f'{s:>18s}' for s in ('H139 B static', 'H139 C static', 'H121 2024 B real', 'H121 2024 C real',
                                                        'H121 2024 B static')) + '    (pop A; then pop R in brackets)')
    m6 = []
    for mth in range(1, 13):
        row = [mth]; txt = []
        for prod, yrs, kind, s in (('H139', (2025, 2026), 'static', 'b'), ('H139', (2025, 2026), 'static', 'c'),
                                   ('H121', (2024,), 'real', 'b'), ('H121', (2024,), 'real', 'c'), ('H121', (2024,), 'static', 'b')):
            vals = []
            for pop in (0, 1):
                Nm = np.zeros(NLOC, np.int64); Km = np.zeros(NLOC, np.int64)
                for y in yrs:
                    fn = f'{CNT}/{prod}_{s}_{y}{mth:02d}.npz'
                    if os.path.exists(fn):
                        z = np.load(fn); Nm[z['idx']] += z['N'][pop].sum(0); Km[z['idx']] += z['K'][pop].sum(0)
                if Nm.sum() == 0:
                    vals.append(np.nan); continue
                vals.append(Nm[mask].sum() / Nm.sum() if kind == 'static' else Km.sum() / Nm.sum())
            row += vals; txt.append(f'{vals[0]:8.4f} [{vals[1]:.4f}]')
        m6.append(row)
        P(f'{mth:7d} ' + ' '.join(f'{t:>18s}' for t in txt))
    P('(H139 columns pool 2025 and 2026 for each calendar month; 2026-12 has 9 days)')
    P('\nPer year, pop A / pop R:')
    for s in 'bc':
        for y in (2024, 2025, 2026):
            for pop in (0, 1):
                a = agg([(s, y)], pop=pop, what=('N', 'K', 'B'))
                extra = f', K/N {a["K"].sum()/a["N"].sum():.4f}, mask2/N {a["B"].sum()/a["N"].sum():.4f}'
                P(f'  {prod_of(y)} {s} {y} pop {"AR"[pop]}: static-mask removed {a["N"][mask].sum()/a["N"].sum():.4f}, '
                  f'real mask-4 rate {a["K"].sum()/a["N"].sum():.4f}{extra}')
    res['monthly_h139'] = np.array(m6); res['THR'] = THR
    h139 = agg([(s, y) for s in 'bc' for y in (2025, 2026)], pop=0, what=('N', 'K', 'ND', 'S2'))
    h121 = agg([(s, 2024) for s in 'bc'], pop=0, what=('N', 'K', 'ND', 'S2'))
    res.update(N_h139=h139['N'].astype(np.int32), N_h121_2024=h121['N'].astype(np.int32), K_h121_2024=h121['K'].astype(np.int32))
    # optional noise check: SD of consecutive-obs differences, masked vs unmasked pts in the same 1-deg cell
    P('\nNoise check: s = sqrt(mean squared consecutive-obs SSM difference) per location (pop A, >= 100 pairs).')
    P('Masked vs unmasked locations in the same 1-degree cell (cells with >= 3 of each): median over cells of [median s(masked) / median s(unmasked)]')
    cell = np.where(np.isfinite(latd), (np.floor(latd + 90).clip(0, 179) * 360 + np.floor(lond + 180).clip(0, 359)), -1).astype(np.int64)
    for name, d in (('H139 2025-26', h139), ('H121 2024', h121)):
        s = np.where(d['ND'] >= 100, np.sqrt(d['S2'] / np.maximum(d['ND'], 1)), np.nan)
        for t in (THR,):
            m = mask & np.isfinite(s); u = ~mask & np.isfinite(f) & np.isfinite(s)
            ratios = []
            cm = cell[m]; cu = cell[u]; sm = s[m]; su = s[u]
            om = np.argsort(cm); ou = np.argsort(cu)
            cm, sm = cm[om], sm[om]; cu, su = cu[ou], su[ou]
            um, im = np.unique(cm, return_index=True); uu, iu = np.unique(cu, return_index=True)
            gm = np.split(sm, im[1:]); gu = np.split(su, iu[1:])
            du = dict(zip(uu, gu))
            for c_, g in zip(um, gm):
                if c_ in du and len(g) >= 3 and len(du[c_]) >= 3:
                    ratios.append(np.median(g) / np.median(du[c_]))
            ratios = np.array(ratios)
            P(f'  {name}: cells {ratios.size}, median ratio {np.median(ratios):.3f} (IQR {np.percentile(ratios,25):.3f}-{np.percentile(ratios,75):.3f}), '
              f'cells with ratio > 1: {100*(ratios>1).mean():.1f}%;  global median s masked {np.nanmedian(s[m]):.2f}, unmasked {np.nanmedian(s[u]):.2f} %sat')
            res[f'noise_ratio_{name[:4]}'] = ratios
    # H121 2024 per-location: does s correlate with in-sample f (within cell)?
    np.savez_compressed(os.path.join(HERE, 'results.npz'), **res)
    P('\nwrote results.txt, results.npz, grid_lookup.npz')


if __name__ == '__main__':
    main()
