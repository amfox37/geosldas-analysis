#!/usr/bin/env python3
"""Which reader-selected obs never reach ObsFcstAna: by tile, window, hour, month."""
import numpy as np, pandas as pd
s = pd.read_parquet('sel_before_asread.parquet')
o = pd.read_parquet('ofa_OLv8_M36_AZ_fixedop.parquet')


def k(d, a, b):
    return pd.MultiIndex.from_arrays([d['T'].values.astype(np.int64), d[a].values.astype(np.float32),
                                      d[b].values.astype(np.float32)])


s = s[s.support_ok].copy()
s['in_run'] = k(s, 'sp_lon', 'sp_lat').isin(k(o, 'lon', 'lat'))
t = s.groupby(['sp_nearest_tile_ig', 'sp_nearest_tile_jg']).in_run.agg(['mean', 'size'])
print('tiles', len(t), 'never in run', (t['mean'] == 0).sum(), 'always', (t['mean'] == 1).sum(),
      'partial', ((t['mean'] > 0) & (t['mean'] < 1)).sum())
print('missing obs on never-in-run tiles', int(t[t['mean'] == 0]['size'].sum()), 'of missing', int((~s.in_run).sum()))
w = s.groupby('T').in_run.mean()
print('windows all missing', (w == 0).sum(), 'obs in them', int(s['T'].isin(w[w == 0].index).sum()))
print('fraction in run by window hour', s.groupby((s['T'] // 3600) % 24).in_run.mean().round(3).to_dict())
print('fraction in run by month',
      s.groupby(pd.to_datetime(s['T'] - 1, unit='s', origin='2020-01-01').dt.month).in_run.mean().round(3).to_dict())
