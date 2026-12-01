#!/usr/bin/env python3
"""Split reader-selected -> ObsFcstAna losses into: footprint outside domain, no valid scaling clim, rest."""
import numpy as np, pandas as pd
from datetime import datetime, timedelta
from netCDF4 import Dataset

EXP = '/discover/nobackup/projects/land_da/cygl1_operator_test/'
EPOCH = datetime(2020, 1, 1)
CL = {'full': 'cygnss_l1_z_score_clim', 'coh': 'cygnss_l1_z_score_clim_coh040216'}


def k(d, a, b):
    return pd.MultiIndex.from_arrays([d['T'].values.astype(np.int64), d[a].values.astype(np.float32),
                                      d[b].values.astype(np.float32)])


def clim_ok(s, name):
    """Same validity test as GEOSldas z-score scaling (as re-implemented in extract_obs_table.py)."""
    fn = f'{EXP}scaling_params/{CL[name]}/AZ_CYGNSS_L1_zscore_all_pentads.nc4'
    ig, jg = s.sp_nearest_tile_ig.values.astype(int), s.sp_nearest_tile_jg.values.astype(int)
    when = [EPOCH + timedelta(seconds=int(t)) for t in s['T']]

    def pentad(t):
        doy = t.timetuple().tm_yday
        return (doy - 2) // 5 + 1 if (t.year % 4 == 0 and doy >= 59) else (doy - 1) // 5 + 1
    p = np.array([pentad(t) for t in when]) - 1
    with Dataset(fn) as nc:
        nmin, eps = float(nc.ndata_min), float(nc.std_epsilon)
        i0, j0 = ig.min(), jg.min()
        xs, ys = slice(i0, ig.max() + 1), slice(j0, jg.max() + 1)
        a = {v: np.ma.filled(nc[v][:, ys, xs].astype(float), np.nan)[p, jg - j0, ig - i0]
             for v in ['o_mean', 'o_std', 'm_mean', 'm_std', 'n_data']}
        lo, hi = [np.ma.filled(nc[v][ys, xs].astype(float), np.nan)[jg - j0, ig - i0] for v in ['m_min', 'm_max']]
    return (np.all([np.isfinite(v) for v in a.values()], axis=0) & np.isfinite(lo) & np.isfinite(hi)
            & (a['o_std'] > eps) & (a['m_std'] > eps) & (a['n_data'] >= nmin) & (lo <= hi))


ol = pd.read_parquet('ofa_OLv8_M36_AZ_fixedop.parquet')
for run, setname, clim in [('OLv8_M36_AZ_fixedop', 'before_asread', None),
                           ('DA_L3_fixedop', 'before_asread', 'full'),
                           ('DA_SMAP_fixedop', 'before_asread', 'full'),
                           ('DA_L1_full_xc015_coh040216_fixedop', 'after_screen', 'coh')]:
    s = pd.read_parquet(f'sel_{setname}.parquet')
    o = pd.read_parquet(f'ofa_{run}.parquet')
    s['in_run'] = k(s, 'sp_lon', 'sp_lat').isin(k(o, 'lon', 'lat'))
    ok = clim_ok(s, clim) if clim else np.ones(len(s), bool)
    out = ~s.support_ok.values
    noclim = ~out & ~ok
    rest = ~out & ok & ~s.in_run.values
    print(f'{run}: reader-selected {len(s)} | footprint leaves domain {out.sum()} | no valid scaling clim {noclim.sum()}'
          f' | other (model screen) {rest.sum()} | in output {s.in_run.sum()} | check '
          f'{len(s) - out.sum() - noclim.sum() - rest.sum()} (removed-but-present: {(s.in_run.values & (out | ~ok)).sum()})')
    yr = pd.Series((EPOCH + pd.to_timedelta(s['T'].values - 1, unit='s')).year)
    for lab, m in [('selected', np.ones(len(s), bool)), ('outside', out), ('noclim', noclim), ('screen', rest),
                   ('output', s.in_run.values)]:
        print('    ', lab, yr[m].value_counts().sort_index().to_dict())

a = pd.read_parquet('ofa_DA_L3_fixedop.parquet')
x = ol[~k(ol, 'lon', 'lat').isin(k(a, 'lon', 'lat'))]
s = pd.read_parquet('sel_before_asread.parquet')
m = s[k(s, 'sp_lon', 'sp_lat').isin(k(x, 'lon', 'lat'))]
ok = clim_ok(m, 'full')
print('in OL not in DA_L3:', len(x), '| of those without valid clim:', int((~ok).sum()), '| other:', int(ok.sum()))
print('in DA_L3 not in OL:', int((~k(a, 'lon', 'lat').isin(k(ol, 'lon', 'lat'))).sum()))
