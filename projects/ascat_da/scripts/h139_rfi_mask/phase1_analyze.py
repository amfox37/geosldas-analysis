#!/usr/bin/env python3
"""Phase 1 analysis: are H121 obs with backscatter40_flag mask 4 (and mask 2 = "slightly degraded",
i.e. mask 1 clear) worse than clean obs?  From ../counts2/*.npz (accum2.py).

Classes: 0 clean (value 1), 1 degraded (2), 2 mask4 (5), 3 degraded+mask4 (6), 4 other (H139 7/15).
Stratified by f = 2015-23 mask-4 frequency per location (../results.npz from analyze.py).

A. Same-location, same-month shifts vs clean obs (H121 2020-24): SSM, backscatter40, ssm_noise means;
   within-month SSM SD ratio.
B. Metop-B/C pairs (40-60 min apart): extra error variance of flagged obs.
   With independent errors and the same true change: MSD(clean-flag) - MSD(clean-clean) = s_f^2 - s_c^2.
   Mean RFI bias: b_f - b_c = [mean d(B flag, C clean) - mean d(B clean, C flag)] / 2  (B/C bias cancels).
C. Climatology shift the z-score scaling would see: per location over 2020-24, mean and SD of SSM from
   ALL obs vs mask-4-clear obs (classes 0+1, what the reader keeps today).
D. H139 consistency at hotspots: B/C pair MSD and SSM mean in 2025-26 vs H121 2024 (all / mask-4 clear).

Usage: python3 -I phase1_analyze.py  -> ../phase1_results.txt, ../phase1_results.npz
"""
import os, glob
import numpy as np

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
C2 = os.path.join(HERE, 'counts2')
NLOC = 3300001
OUT = open(os.path.join(HERE, 'phase1_results.txt'), 'w')
CN = ['clean', 'degraded', 'mask4', 'degr+mask4', 'other']


def P(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); OUT.write(s + '\n'); OUT.flush()


rz = np.load(os.path.join(HERE, 'results.npz'))
f = rz['f_build'].astype(np.float64); lat = rz['lat']; lon = rz['lon']
FB = [(-1, 0.05, 'f<0.05'), (0.05, 0.2, '0.05-0.2'), (0.2, 0.5, '0.2-0.5'), (0.5, 0.8, '0.5-0.8'), (0.8, 1.01, '>=0.8')]
fcls = np.full(NLOC, -1, np.int8)
for i, (lo, hi, _) in enumerate(FB):
    fcls[(f >= lo) & (f < hi)] = i


def months(prod, years):
    return [p for y in years for p in sorted(glob.glob(f'{C2}/{prod}_{y}??.npz'))]


def dense(z, name):
    a = np.zeros((5, NLOC)); a[:, z['idx']] = z[name]; return a


# pair groups: name -> list of (classB, classC) ; 'sign' combos for the bias estimate
GROUPS = {'CC': [(0, 0)], 'CM': [(0, 2), (2, 0)], 'MM': [(2, 2)], 'CD': [(0, 1), (1, 0)], 'DD': [(1, 1)],
          'CX': [(0, 3), (3, 0)], 'ALL121': [(a, b) for a in range(4) for b in range(4)],
          'CLR121': [(a, b) for a in (0, 1) for b in (0, 1)], 'H139': [(4, 4)],
          'BfCc_M': [(2, 0)], 'BcCf_M': [(0, 2)], 'BfCc_D': [(1, 0)], 'BcCf_D': [(0, 1)]}


def pairs(files, groups=None):
    groups = groups or [g for g in GROUPS if g not in ('ALL121', 'CLR121', 'H139')]
    acc = {g: np.zeros((3, NLOC)) for g in groups}
    for fn in files:
        z = np.load(fn)
        k = z['pkey']; loc = k // 25; combo = k % 25
        for g in groups:
            lst = GROUPS[g]
            m = np.isin(combo, [a * 5 + b for a, b in lst])
            for r, arr in enumerate((z['pn'], z['pd'], z['pd2'])):
                acc[g][r] += np.bincount(loc[m], weights=arr[m], minlength=NLOC)
    return acc


def main():
    h121 = months('H121', range(2020, 2025)); h139 = months('H139', (2025, 2026))
    P(f'files: H121 2020-24 {len(h121)} months, H139 2025-26 {len(h139)} months')
    # ------------------------------------------------------------ class census
    P('\n' + '=' * 100); P('CLASS CENSUS (reader QC except bsflag test; B+C pooled)'); P('=' * 100)
    tot = {}
    for y in range(2020, 2027):
        fs = months('H121' if y < 2025 else 'H139', [y])
        n = sum(np.load(fn)['n'].sum(1) for fn in fs)
        tot[y] = n
        P(f'  {y}: obs {int(n.sum()):11d}  ' + '  '.join(f'{CN[c]} {100*n[c]/n.sum():5.2f}%' for c in range(5)))
    P('  by f class, 2024: ' + '; '.join(
        f'{FB[i][2]}: ' + ' '.join(f'{100*v:.1f}' for v in (lambda nn: nn / nn.sum())(sum(np.load(fn)['n'][:, fcls[np.load(fn)['idx']] == i].sum(1) for fn in months('H121', [2024]))))
        for i in range(5)))

    # ------------------------------------------------------------ A. same-location same-month shifts
    P('\n' + '=' * 100); P('A. SAME LOCATION + SAME MONTH: class minus clean (H121 2020-24); location-months with >= 3 obs in both'); P('=' * 100)
    W = {c: {q: np.zeros(5) for q in ('w', 'dssm', 'dsig', 'dnoise', 'lsd', 'nlm')} for c in (1, 2, 3)}
    for fn in h121:
        z = np.load(fn); idx = z['idx']; fc = fcls[idx]
        n = z['n'].astype(np.float64)
        with np.errstate(invalid='ignore', divide='ignore'):
            mssm = z['s_ssm'] / n; vssm = z['s_ssm2'] / n - mssm ** 2
            msig = z['s_sig'] / z['nsig']; mnz = z['s_noise'] / z['nnoise']
        for c in (1, 2, 3):
            ok = (n[0] >= 3) & (n[c] >= 3) & (fc >= 0)
            w = (n[0] * n[c] / (n[0] + n[c]))
            for i in range(5):
                m = ok & (fc == i)
                if not m.any():
                    continue
                ww = w[m]
                W[c]['w'][i] += ww.sum(); W[c]['nlm'][i] += m.sum()
                W[c]['dssm'][i] += (ww * (mssm[c][m] - mssm[0][m])).sum()
                g = np.isfinite(msig[c][m] - msig[0][m])
                W[c]['dsig'][i] += (ww[g] * (msig[c][m] - msig[0][m])[g]).sum()
                g2 = np.isfinite(mnz[c][m] - mnz[0][m])
                W[c]['dnoise'][i] += (ww[g2] * (mnz[c][m] - mnz[0][m])[g2]).sum()
                r = 0.5 * np.log(np.maximum(vssm[c][m], 1e-6) / np.maximum(vssm[0][m], 1e-6))
                W[c]['lsd'][i] += (ww * r).sum()
    P(f'  {"class":11s} {"f class":9s} {"loc-months":>10s} {"dSSM %sat":>10s} {"dsig40 dB":>10s} {"dnoise %sat":>11s} {"SD ratio":>9s}')
    for c in (1, 2, 3):
        for i in range(5):
            w = W[c]['w'][i]
            if w == 0:
                continue
            P(f'  {CN[c]:11s} {FB[i][2]:9s} {int(W[c]["nlm"][i]):10d} {W[c]["dssm"][i]/w:+10.2f} {W[c]["dsig"][i]/w:+10.3f} '
              f'{W[c]["dnoise"][i]/w:+11.2f} {np.exp(W[c]["lsd"][i]/w):9.3f}')
    P('  (weights n_clean*n_class/(n_clean+n_class); SD ratio = exp of weighted mean log ratio of within-month SSM SD)')

    # ------------------------------------------------------------ B. B/C pairs
    P('\n' + '=' * 100); P('B. METOP-B / METOP-C PAIRS, same location, 40-60 min apart (H121 2020-24)'); P('=' * 100)
    A = pairs(h121)
    def msd(g):
        n, s, s2 = A[g]
        with np.errstate(invalid='ignore', divide='ignore'):
            return n, s2 / n, s / n
    nCC, mCC, _ = msd('CC')
    P('  pooled RMS(d) per group (all locations): ' + '  '.join(
        f'{g} {np.sqrt(A[g][2].sum()/A[g][0].sum()):.2f} (n={int(A[g][0].sum())})' for g in ('CC', 'CM', 'MM', 'CD', 'DD', 'CX')))
    P('\n  Paired per location (n >= 20 in both groups): extra error variance of the flagged class')
    P(f'  {"group":5s} {"f class":9s} {"locs":>7s} {"med MSD_CC":>10s} {"med MSD_g":>10s} {"med dVar=s_f2-s_c2":>18s} {"med s_f/s_c (s_c2~MSD_CC/2)":>27s}  bias b_f-b_c')
    res = {}
    for g, fac in (('CM', 1), ('MM', 2), ('CD', 1), ('DD', 2), ('CX', 1)):
        ng, mg, _ = msd(g)
        for i in range(5):
            m = (nCC >= 20) & (ng >= 20) & (fcls == i)
            if m.sum() < 30:
                continue
            dv = (mg[m] - mCC[m]) / fac
            sc2 = mCC[m] / 2
            ratio = np.sqrt(np.maximum(sc2 + dv, 1e-6) / sc2)
            bias = ''
            if g in ('CM', 'CD'):
                s = g[1]
                a1 = A[f'BfCc_{s}']; a2 = A[f'BcCf_{s}']
                mb = m & (a1[0] >= 10) & (a2[0] >= 10)
                if mb.sum() > 30:
                    b = 0.5 * (a1[1][mb] / a1[0][mb] - a2[1][mb] / a2[0][mb])
                    bias = f'{np.median(b):+.2f} (IQR {np.percentile(b,25):+.2f}..{np.percentile(b,75):+.2f})'
            P(f'  {g:5s} {FB[i][2]:9s} {m.sum():7d} {np.median(mCC[m]):10.1f} {np.median(mg[m]):10.1f} {np.median(dv):+18.1f} {np.median(ratio):27.3f}  {bias}')
            res[f'dv_{g}_{i}'] = dv
    # map of extra variance for mask 4 (CM)
    nCM, mCM, _ = msd('CM')
    dvmap = np.where((nCC >= 20) & (nCM >= 20), mCM - mCC, np.nan)
    res['dv_CM_map'] = dvmap.astype(np.float32)
    nDD = A['CD'][0]
    res['dv_CD_map'] = np.where((nCC >= 20) & (nDD >= 20), A['CD'][2] / np.maximum(nDD, 1) - mCC, np.nan).astype(np.float32)

    # ------------------------------------------------------------ C. climatology shift
    P('\n' + '=' * 100); P('C. CLIMATOLOGY SHIFT the scaling would see: per location 2020-24, ALL obs vs mask-4-clear (classes 0+1)'); P('=' * 100)
    S = np.zeros((5, 3, NLOC))     # class, (n, s, s2)
    for fn in h121:
        z = np.load(fn); idx = z['idx']
        S[:, 0, idx] += z['n']; S[:, 1, idx] += z['s_ssm']; S[:, 2, idx] += z['s_ssm2']
    def ms(cl):
        n = S[cl, 0].sum(0); s = S[cl, 1].sum(0); s2 = S[cl, 2].sum(0)
        with np.errstate(invalid='ignore', divide='ignore'):
            m = s / n; sd = np.sqrt(np.maximum(s2 / n - m ** 2, 0))
        return n, m, sd
    nA, mA, sA = ms([0, 1, 2, 3]); nK, mK, sK = ms([0, 1]); nQ, mQ, sQ = ms([0])
    P(f'  {"f class":9s} {"locs":>7s} {"share rejected by mask4":>24s} {"med dMean (all-kept)":>21s} {"p10..p90":>16s} {"med SD ratio all/kept":>22s} {"p10..p90":>14s}')
    for i in range(5):
        m = (fcls == i) & (nK >= 200)
        if not m.any():
            continue
        dm = mA[m] - mK[m]; sr = sA[m] / sK[m]
        P(f'  {FB[i][2]:9s} {m.sum():7d} {1-nK[m].sum()/nA[m].sum():24.3f} {np.median(dm):+21.2f} '
          f'{np.percentile(dm,10):+7.2f}..{np.percentile(dm,90):+6.2f} {np.median(sr):22.3f} {np.percentile(sr,10):6.3f}..{np.percentile(sr,90):6.3f}')
    P('  (dMean in % saturation; "kept" = what the H121 reader keeps today; "all" = what H139 without the test would give)')
    res['dmean_map'] = np.where(nK >= 200, mA - mK, np.nan).astype(np.float32)
    res['sdratio_map'] = np.where(nK >= 200, sA / sK, np.nan).astype(np.float32)
    # degraded too
    m = nQ >= 200
    P(f'  also dropping degraded (class 1): median |mean(kept) - mean(clean only)| = {np.nanmedian(np.abs(mK[m]-mQ[m])):.2f} %sat')

    # ------------------------------------------------------------ D. H139 consistency
    P('\n' + '=' * 100); P('D. H139 2025-26 vs H121 2024 at the same locations (B/C pairs RMS d; mean SSM)'); P('=' * 100)
    del A, S
    A24 = pairs(months('H121', [2024]), ['ALL121', 'CLR121']); A39 = pairs(h139, ['H139'])
    S24 = np.zeros((5, 3, NLOC)); S39 = np.zeros((5, 3, NLOC))
    for fs, SS in ((months('H121', [2024]), S24), (h139, S39)):
        for fn in fs:
            z = np.load(fn); idx = z['idx']
            SS[:, 0, idx] += z['n']; SS[:, 1, idx] += z['s_ssm']; SS[:, 2, idx] += z['s_ssm2']
    P(f'  {"f class":9s} {"RMSd H121 all":>13s} {"H121 m4-clear":>13s} {"H139 all":>9s}   {"mean SSM H121 all":>17s} {"H121 m4-clear":>13s} {"H139 2025":>9s}')
    for i in range(5):
        m = fcls == i
        r_all = np.sqrt(A24['ALL121'][2][m].sum() / A24['ALL121'][0][m].sum())
        r_clr = np.sqrt(A24['CLR121'][2][m].sum() / A24['CLR121'][0][m].sum())
        r_39 = np.sqrt(A39['H139'][2][m].sum() / A39['H139'][0][m].sum())
        ma = S24[:4, 1][:, m].sum() / S24[:4, 0][:, m].sum(); mk = S24[:2, 1][:, m].sum() / S24[:2, 0][:, m].sum()
        m9 = S39[4, 1][m].sum() / S39[4, 0][m].sum()
        P(f'  {FB[i][2]:9s} {r_all:13.2f} {r_clr:13.2f} {r_39:9.2f}   {ma:17.2f} {mk:13.2f} {m9:9.2f}')
    np.savez_compressed(os.path.join(HERE, 'phase1_results.npz'), **res)
    P('\nwrote phase1_results.txt, phase1_results.npz')


if __name__ == '__main__':
    main()
