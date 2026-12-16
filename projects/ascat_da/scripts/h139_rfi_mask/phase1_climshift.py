#!/usr/bin/env python3
"""Refine section C of phase1_analyze.py: climatology shift per calendar month (mimics pentad-wise
z-score scaling). Per location and calendar month, over 2020-24: mean/SD of SSM from ALL obs (classes
0-3) vs mask-4-clear (classes 0+1, what the reader keeps). Shift = all - kept, averaged over the 12
months (weights = n_all). Also: share of the shift explained by within-year-month sampling
(same location, same year-month: mean_all - mean_kept), i.e. obs differences, vs year sampling.
-> appends to ../phase1_results.txt, writes ../phase1_climshift.npz"""
import os, glob, numpy as np
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
NLOC = 3300001
rz = np.load(os.path.join(HERE, 'results.npz')); f = rz['f_build'].astype(float)
FB = [(-1, 0.05, 'f<0.05'), (0.05, 0.2, '0.05-0.2'), (0.2, 0.5, '0.2-0.5'), (0.5, 0.8, '0.5-0.8'), (0.8, 1.01, '>=0.8')]
S = np.zeros((12, 2, 3, NLOC), np.float64)     # month, (all, kept), (n, s, s2)
Wy = np.zeros((2, NLOC))                         # within year-month shift: sum w*d, sum w
for y in range(2020, 2025):
    for m in range(12):
        z = np.load(f'{HERE}/counts2/H121_{y}{m+1:02d}.npz'); idx = z['idx']
        n = z['n'].astype(float); s = z['s_ssm']; s2 = z['s_ssm2']
        for k, cl in ((0, [0, 1, 2, 3]), (1, [0, 1])):
            S[m, k, 0, idx] += n[cl].sum(0); S[m, k, 1, idx] += s[cl].sum(0); S[m, k, 2, idx] += s2[cl].sum(0)
        na = n[:4].sum(0); nk = n[:2].sum(0)
        ok = (nk >= 3) & (na > nk)
        d = s[:4].sum(0)[ok] / na[ok] - s[:2].sum(0)[ok] / nk[ok]
        Wy[0, idx[ok]] += na[ok] * d; Wy[1, idx[ok]] += na[ok]
num = np.zeros(NLOC); den = np.zeros(NLOC); sdr = np.zeros(NLOC)
for m in range(12):
    na, sa, s2a = S[m, 0]; nk, sk, s2k = S[m, 1]
    ok = nk >= 20
    with np.errstate(invalid='ignore', divide='ignore'):
        ma = sa / na; mk = sk / nk
        va = s2a / na - ma ** 2; vk = s2k / nk - mk ** 2
    num[ok] += na[ok] * (ma[ok] - mk[ok]); den[ok] += na[ok]
    sdr[ok] += na[ok] * 0.5 * np.log(np.maximum(va[ok], 1e-6) / np.maximum(vk[ok], 1e-6))
with np.errstate(invalid='ignore', divide='ignore'):
    shift = num / den; sdratio = np.exp(sdr / den); within = Wy[0] / Wy[1]
    sd_all = np.sqrt(np.maximum(S[:, 0, 2].sum(0) / S[:, 0, 0].sum(0) - (S[:, 0, 1].sum(0) / S[:, 0, 0].sum(0)) ** 2, 0))
out = open(os.path.join(HERE, 'phase1_results.txt'), 'a')
def P(s): print(s); out.write(s + '\n')
P('\n' + '=' * 100); P('C2. CLIMATOLOGY SHIFT PER CALENDAR MONTH (mimics pentad scaling), H121 2020-24, all minus mask-4-clear'); P('=' * 100)
P(f'  {"f class":9s} {"locs":>7s} {"med shift %sat":>15s} {"p10..p90":>16s} {"med shift / SD(SSM)":>20s} {"med within-year-month part":>27s} {"med SD ratio":>13s}')
for lo, hi, name in FB:
    m = (f >= lo) & (f < hi) & np.isfinite(shift) & (den > 500)
    P(f'  {name:9s} {m.sum():7d} {np.median(shift[m]):+15.2f} {np.percentile(shift[m],10):+7.2f}..{np.percentile(shift[m],90):+6.2f} '
      f'{np.median(shift[m]/sd_all[m]):+20.3f} {np.nanmedian(within[m]):+27.2f} {np.median(sdratio[m]):13.3f}')
P('  (within-year-month part = shift if the same months/years were sampled: difference of obs, not of sampling)')
np.savez_compressed(os.path.join(HERE, 'phase1_climshift.npz'), shift=shift.astype(np.float32),
                    sdratio=sdratio.astype(np.float32), within=within.astype(np.float32), sd_all=sd_all.astype(np.float32))
