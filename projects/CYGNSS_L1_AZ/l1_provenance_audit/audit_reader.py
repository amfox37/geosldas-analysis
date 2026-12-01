#!/usr/bin/env python3
"""Read-only: emulate read_obs_cygnss_l1_scalar (GridComp 242aab1) and compare with ObsFcstAna."""
import glob, os, collections
from datetime import datetime, timedelta
import numpy as np
import pandas as pd
from netCDF4 import Dataset

OUT = os.path.dirname(os.path.abspath(__file__))
EXP = '/discover/nobackup/projects/land_da/cygl1_operator_test/'
NAME = 'cygnss_l1_ddm3x5_crop_scalar_m36_{:%Y%m%d}_all_cyg.nc4'
EPOCH = datetime(2020, 1, 1)
RUNS = ['OLv8_M36_AZ_fixedop', 'DA_L1_full_xc015_coh040216_fixedop', 'DA_L3_fixedop', 'DA_SMAP_fixedop']
PRE = EXP + 'CYGNSS_L1_backup/Y2020_M07_pregate_20260629/'

# model domain tiles
f = sorted(glob.glob(EXP + RUNS[0] + '/output/*/cat/ens_avg/Y2020/M01/*inst3_1d_lndfcstana_Nt.*.nc4'))[0]
with Dataset(f) as nc:
    dom = set(zip(np.asarray(nc['IG'][:]).astype(int), np.asarray(nc['JG'][:]).astype(int)))
print('domain tiles', len(dom))


def load(root, flat=False, month_override=None):
    parts = []
    d = datetime(2019, 12, 31)
    while d <= datetime(2023, 1, 1):
        fn = root + ('' if flat else f'{d:Y%Y/M%m}/') + NAME.format(d)
        if month_override and (d.year, d.month) == (2020, 7):
            fn = month_override + NAME.format(d)
        if os.path.exists(fn):
            with Dataset(fn) as nc:
                x = pd.DataFrame({k: np.asarray(nc[k][:]) for k in
                                  ['status', 'year', 'day', 'ddm_timestamp_utc_sec', 'sp_nearest_tile_ig',
                                   'sp_nearest_tile_jg', 'sp_nearest_tile_distance_km', 'observed_y_db',
                                   'sp_lon', 'sp_lat']})
            x['fileday'], x['row'] = (d - EPOCH).days, np.arange(len(x))
            with Dataset(fn) as nc:
                ig, jg = np.asarray(nc['tile_ig'][:]).astype(int), np.asarray(nc['tile_jg'][:]).astype(int)
                st, n = np.asarray(nc['tile_start'][:]).astype(int), np.asarray(nc['tile_count'][:]).astype(int)
            inside = np.array([(a, b) in dom for a, b in zip(ig, jg)], bool)
            x['support_ok'] = [bool(inside[a:a + c].all()) for a, c in zip(st, n)]
            parts.append(x)
        d += timedelta(days=1)
    return pd.concat(parts, ignore_index=True)


def reader(x):
    y0 = {y: (datetime(y, 1, 1) - EPOCH).days * 86400 for y in x.year.unique().tolist()}
    t = x.year.map(y0) + (x.day - 1) * 86400 + np.floor(x.ddm_timestamp_utc_sec + 0.5)  # reader: nint(seconds)
    x = x.assign(t=t, T=(np.ceil((t - 5400) / 10800) * 10800).astype(np.int64))
    ind = [(i, j) in dom for i, j in zip(x.sp_nearest_tile_ig.astype(int), x.sp_nearest_tile_jg.astype(int))]
    x = x[np.array(ind) & np.isfinite(x.observed_y_db)]
    # a file is opened for window T only if its day lies between day(T-1.5h) and day(T+1.5h)
    reach = (x.fileday >= (x['T'] - 5400) // 86400) & (x.fileday <= (x['T'] + 5400) // 86400)
    n_unreach = int((~reach).sum())
    x = x[reach & (x['T'] >= 10800) & (x['T'] <= 1096 * 86400)]
    key = ['T', 'sp_nearest_tile_ig', 'sp_nearest_tile_jg']
    # file order then row order; stable sort keeps the first of equal distances (reader uses strict <)
    x = x.sort_values(['fileday', 'row']).sort_values('sp_nearest_tile_distance_km', kind='stable')
    cnt = x.groupby(key).size()
    sel = x.drop_duplicates(key).copy()
    return sel, cnt, n_unreach, int((x.status != 1).sum()), int((np.abs((x.t - x['T']) % 10800) < 1e-9).sum()
                                                             + (np.abs(x.t - x['T'] - 5400) < 1e-6).sum())


sets = {'before_asread': load(EXP + 'CYGNSS_L1/', month_override=PRE),
        'after_screen': load(EXP + 'CYGNSS_L1_coh040_216/'),
        'current_staged': load(EXP + 'CYGNSS_L1/')}
sel = {}
for k, x in sets.items():
    s, cnt, nun, nbad, nedge = reader(x)
    sel[k] = s
    s.to_parquet(f'{OUT}/sel_{k}.parquet')
    yr = (EPOCH + pd.to_timedelta(cnt.index.get_level_values('T').values - 1, unit='s')).year
    tab = pd.crosstab(yr, np.minimum(cnt.values, 3), margins=True)
    print(f'\n== {k}: tile-windows by number of candidate obs (3 = 3 or more); unreachable rows {nun}, '
          f'non-status1 valid rows {nbad}, max per tile-window {cnt.max()}, obs exactly on window edge {nedge}')
    print(tab.to_string())


def read_run(run):
    parts = []
    for fn in sorted(glob.glob(f'{EXP}{run}/output/*/ana/ens_avg/Y*/M*/*ObsFcstAna.*.nc4')):
        T = int((datetime.strptime(fn.split('.')[-2], '%Y%m%d_%H%Mz') - EPOCH).total_seconds())
        with Dataset(fn) as nc:
            if len(nc.dimensions['n_obs']) == 0:
                continue
            ids = [int(i) for i, d in zip(nc['obsparam_species_id'][:], nc['obsparam_descr'][:])
                   if str(d).strip() == 'CYGNSS_L1_DDM3X5_CROP_SCALAR']
            m = np.isin(np.asarray(nc['species'][:]), ids)
            if not m.any():
                continue
            d = {k: np.asarray(nc[k][:])[m] for k in ['lon', 'lat', 'obs']}
            if 'assim_flag' in nc.variables:
                d['assim_flag'] = np.asarray(nc['assim_flag'][:])[m]
        d = pd.DataFrame(d)
        d['T'] = T
        parts.append(d)
    return pd.concat(parts, ignore_index=True)


def k3(df, lon, lat):
    return pd.MultiIndex.from_arrays([df['T'].values.astype(np.int64), df[lon].values.astype(np.float32),
                                      df[lat].values.astype(np.float32)])


for run in RUNS:
    o = read_run(run)
    o.to_parquet(f'{OUT}/ofa_{run}.parquet')
    when = EPOCH + pd.to_timedelta(o['T'].values - 1, unit='s')
    o['year'], o['ym'], o['dd'] = when.year, when.strftime('%Y%m'), when.strftime('%Y%m%d')
    print(f'\n== {run}: L1 obs in ObsFcstAna {len(o)}')
    g = o.groupby('year').agg(n=('obs', 'size'), days=('dd', 'nunique'))
    print(g.to_string())
    print(' July 2020:', int((o.ym == '202007').sum()))
    if 'assim_flag' in o:
        print(' assim_flag', o.assim_flag.value_counts().to_dict())
    src = 'after_screen' if 'coh040216' in run else 'before_asread'
    for name in [src, 'current_staged']:
        if name == 'current_staged' and src != 'before_asread':
            continue
        s = sel[name]
        ks, ko = k3(s, 'sp_lon', 'sp_lat'), k3(o, 'lon', 'lat')
        jul = lambda T: (T > 182 * 86400) & (T <= 213 * 86400)
        extra = ~ko.isin(ks)
        miss = ~ks.isin(ko)
        print(f' vs reader({name}): in run not in files {extra.sum()} (July {int((extra & jul(o["T"].values)).sum())});'
              f' reader-selected not in run {miss.sum()} (July {int((miss & jul(s["T"].values)).sum())}); reader total {len(s)}')
    if run.startswith('OL'):
        m = o.merge(pd.DataFrame({'T': sel[src]['T'].values, 'lon': sel[src].sp_lon.values.astype(np.float32),
                                  'lat': sel[src].sp_lat.values.astype(np.float32),
                                  'y': sel[src].observed_y_db.values}), on=['T', 'lon', 'lat'])
        print(' OL value check: matched', len(m), 'max |obs - observed_y_db|', float(np.max(np.abs(m.obs - m.y))))
