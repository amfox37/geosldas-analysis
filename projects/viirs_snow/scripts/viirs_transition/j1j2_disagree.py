#!/usr/bin/env python3
"""
Why does VIIRS J1 (VJ110C1, NOAA-20) give more snow than J2 (VJ210C1, NOAA-21)? Obs-only, one month per call.

Cell level on the 0.05 deg CMG, with the QC the transition runs use (clsm_ensupd_read_obs.F90 at install-viirs-f87aa3f:
Snow_Cover <= 100, 20 < Clear_Index <= 100, Basic_QA in {0, 3}; SCF = Snow_Cover / Clear_Index capped at 1).

Accumulated per month (written to <project>/output/j1j2_disagree/acc_<YYYYMM>.npz, git-ignored):
  maps (0.5 deg, 360 x 720), cells where both are kept and either SCF > 0 ("both-snowy"):
    n_bs        both-snowy cell-days
    j1only      J1 SCF >= 0.55 and J2 < 0.55 (J1 says snow, J2 does not, at the update's keep/remove threshold)
    j2only      the reverse
    sum_ds      sum of SCF(J1) - SCF(J2)
    sum_dci     sum of Clear_Index(J1) - Clear_Index(J2)
  coverage maps (cells kept by one satellite only):
    k1only_snow, k2only_snow   kept by J1 only / J2 only, with SCF > 0 on the kept side
    k1only, k2only              same, any SCF
  rejection reasons of the other satellite where only one is kept (global counts, by SCF > 0 on the kept side):
    reason index: 0 cloudy (Clear_Index <= 20), 1 Snow_Cover > 100 (night, no decision, fill...), 2 Clear_Index > 100
    flag, 3 Basic_QA not in {0, 3}
  Clear_Index bins (both-snowy cells): by min(CI1, CI2) in CI_EDGES, and by CI1 - CI2 in DCI_EDGES:
    n, j1only, j2only, sum_ds
  joint histogram of CI1 - CI2 (DCI_EDGES) x SCF1 - SCF2 (DS_EDGES) on both-snowy cells
Daily rows (one per day x 10-deg latitude band) in daily_<YYYYMM>.csv.

usage: j1j2_disagree.py YYYY-MM
"""

import csv
import sys
from datetime import date, timedelta
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parents[1]
sys.path.insert(0, str(PROJECT))
from viirs_snow_lib import scf_qc  # noqa: E402

SRC = Path('/discover/nobackup/projects/gmao/polarm/JPSS')
OUT = PROJECT / 'output' / 'j1j2_disagree'
J1, J2 = 'VJ110C1', 'VJ210C1'
KEEP_QA = (0, 3)
BETA = np.float32(0.55)          # SCF_ANA_BETA: at or above it the update keeps snow, below it removes snow
AGG = 10                         # 0.05 deg -> 0.5 deg
CI_EDGES = np.array([20, 40, 60, 80, 99, 100])          # min(CI1, CI2) bins: (20,40], ..., (80,99], 100
DCI_EDGES = np.arange(-85, 86, 10)                       # CI1 - CI2 bins of width 10 centred on 0
DS_EDGES = np.linspace(-1.0, 1.0, 21)                    # SCF1 - SCF2 bins of width 0.1
LAT_BANDS = np.arange(-90, 91, 10)


def path(prod, d):
    return SRC / prod / f'{d.year}' / f'{prod}.A{d.year}{d.timetuple().tm_yday:03d}.002.h5'


def load(prod, d):
    raw = scf_qc.read_viirs_cmg(path(prod, d))
    sc, ci, qa = raw['Snow_Cover'], raw['Clear_Index'], raw['Basic_QA']
    base = (sc <= 100) & (ci > 20) & (ci <= 100)
    keep = base & np.isin(qa, KEEP_QA)
    scf = np.full(sc.shape, np.nan, np.float32)
    scf[keep] = np.minimum(sc[keep].astype(np.float32) / ci[keep].astype(np.float32), np.float32(1.0))
    # first failing test, in reader order: Snow_Cover > 100, cloudy, CI flag, QA
    reason = np.full(sc.shape, -1, np.int8)
    reason[~keep & np.isin(qa, KEEP_QA, invert=True)] = 3
    reason[(sc <= 100) & (ci > 100)] = 2
    reason[(sc <= 100) & (ci <= 20)] = 0
    reason[sc > 100] = 1
    reason[keep] = -1
    return scf, keep, ci, reason


def agg(mask_or_val):
    """Sum a (3600, 7200) array onto the 0.5 deg grid (360, 720)."""
    a = np.asarray(mask_or_val, np.float64)
    return a.reshape(360, AGG, 720, AGG).sum((1, 3))


def main(ym):
    y, m = map(int, ym.split('-'))
    d0 = date(y, m, 1)
    d1 = date(y + (m == 12), m % 12 + 1, 1)
    OUT.mkdir(parents=True, exist_ok=True)
    lat = scf_qc.cmg_lon_lat()[1]
    band = np.digitize(lat, LAT_BANDS) - 1                       # 0..17
    band2d = np.broadcast_to(band[:, None], (3600, 7200))

    names = ('n_bs', 'j1only', 'j2only', 'sum_ds', 'sum_dci', 'k1only_snow', 'k2only_snow', 'k1only', 'k2only')
    maps = {k: np.zeros((360, 720)) for k in names}
    reasons = np.zeros((2, 2, 4), np.int64)        # [which sat kept (0=J1, 1=J2), kept SCF>0 (0/1), reason of other]
    nci = len(CI_EDGES) - 1
    ndci = len(DCI_EDGES) + 1
    ci_bins = np.zeros((nci, 4))                   # n, j1only, j2only, sum_ds
    dci_bins = np.zeros((ndci, 4))
    joint = np.zeros((ndci, len(DS_EDGES) + 1), np.int64)
    rows = []
    ndays = 0

    d = d0
    while d < d1:
        if not (path(J1, d).exists() and path(J2, d).exists()):
            print(d, 'missing file, skipped', flush=True)
            d += timedelta(days=1)
            continue
        s1, k1, c1, r1 = load(J1, d)
        s2, k2, c2, r2 = load(J2, d)
        both = k1 & k2
        bs = both & ((s1 > 0) | (s2 > 0))
        a1 = bs & (s1 >= BETA) & (s2 < BETA)
        a2 = bs & (s2 >= BETA) & (s1 < BETA)
        ds = np.where(bs, s1 - s2, 0.0)
        dci = np.where(bs, c1.astype(np.int32) - c2.astype(np.int32), 0)
        o1, o2 = k1 & ~k2, k2 & ~k1
        maps['n_bs'] += agg(bs); maps['j1only'] += agg(a1); maps['j2only'] += agg(a2)
        maps['sum_ds'] += agg(ds); maps['sum_dci'] += agg(dci)
        maps['k1only'] += agg(o1); maps['k2only'] += agg(o2)
        maps['k1only_snow'] += agg(o1 & (s1 > 0)); maps['k2only_snow'] += agg(o2 & (s2 > 0))
        for sat, (o, s, rr) in enumerate(((o1, s1, r2), (o2, s2, r1))):
            for sn, sel in enumerate((o & ~(s > 0), o & (s > 0))):
                reasons[sat, sn] += np.bincount(rr[sel], minlength=4)[:4]
        # Clear_Index bins on both-snowy cells
        cmin = np.minimum(c1, c2)[bs]
        ib = np.clip(np.searchsorted(CI_EDGES, cmin, side='left') - 1, 0, nci - 1)
        ib[cmin == 100] = nci - 1
        idc = np.searchsorted(DCI_EDGES, dci[bs], side='right')
        ids = np.searchsorted(DS_EDGES, ds[bs], side='right')
        for bins, idx in ((ci_bins, ib), (dci_bins, idc)):
            nb = bins.shape[0]
            bins[:, 0] += np.bincount(idx, minlength=nb)
            bins[:, 1] += np.bincount(idx, weights=a1[bs], minlength=nb)
            bins[:, 2] += np.bincount(idx, weights=a2[bs], minlength=nb)
            bins[:, 3] += np.bincount(idx, weights=ds[bs], minlength=nb)
        np.add.at(joint, (idc, ids), 1)
        # daily rows by latitude band
        for b in range(len(LAT_BANDS) - 1):
            inb = band2d == b
            n = int((bs & inb).sum())
            if n == 0 and not (o1 & inb).any() and not (o2 & inb).any():
                continue
            rows.append(dict(day=d.isoformat(), lat0=int(LAT_BANDS[b]), n_bs=n, j1only=int((a1 & inb).sum()),
                             j2only=int((a2 & inb).sum()), sum_ds=float(ds[inb].sum()),
                             k1only_snow=int((o1 & inb & (s1 > 0)).sum()), k2only_snow=int((o2 & inb & (s2 > 0)).sum()),
                             k1only=int((o1 & inb).sum()), k2only=int((o2 & inb).sum()), both=int((both & inb).sum())))
        ndays += 1
        print(d, 'ok', flush=True)
        d += timedelta(days=1)

    np.savez_compressed(OUT / f'acc_{y}{m:02d}.npz', ndays=ndays, reasons=reasons, ci_bins=ci_bins, dci_bins=dci_bins,
                        joint=joint, **maps)
    with open(OUT / f'daily_{y}{m:02d}.csv', 'w', newline='') as f:
        if rows:
            w = csv.DictWriter(f, fieldnames=list(rows[0]))
            w.writeheader(); w.writerows(rows)
    print('wrote', OUT / f'acc_{y}{m:02d}.npz', ndays, 'days')


if __name__ == '__main__':
    main(sys.argv[1])
