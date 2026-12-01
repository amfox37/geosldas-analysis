#!/usr/bin/env python3
"""Read-only provenance audit of the 2020-2022 CYGNSS L1 products.

1. packed workflow tars: group run_config.ini, workflow manifests, best-obs CSVs, merged md5
2. compute-job logs
3. staged (before screen) and screened files as the runs read them
Writes everything next to this script.
"""
import collections, configparser, csv, glob, hashlib, io, json, math, os, re, tarfile
from datetime import date, datetime, timedelta
import numpy as np
import pandas as pd
from netCDF4 import Dataset

OUT = os.path.dirname(os.path.abspath(__file__))
OP = '/discover/nobackup/projects/land_da/CYGNSS_operator/'
EXP = '/discover/nobackup/projects/land_da/cygl1_operator_test/'
NAME = 'cygnss_l1_ddm3x5_crop_scalar_m36_{}_all_cyg.nc4'
DAYS = [date(2020, 1, 1) + timedelta(i) for i in range(1096)]


def md5(b):
    return hashlib.md5(b).hexdigest()


# ---------------------------------------------------------------- tars
configs = []            # (chunk, day, group, settings-json)
manifests = []          # per chunk manifest
best = {}               # (chunk, day) -> DataFrame
merged_md5 = {}         # (chunk, day) -> md5
for tf_path in sorted(glob.glob(OP + 'artifacts/out_images/_tars/cygnss_m36_best_obs_daily_workflow_*.tar')):
    with tarfile.open(tf_path) as tf:
        for m in tf:
            if not m.isfile():
                continue
            p = m.name.split('/')
            base = p[-1]
            if base == 'run_config.ini':
                cp = configparser.ConfigParser(inline_comment_prefixes=(';', '#'))
                cp.read_string(tf.extractfile(m).read().decode())
                s = {f'{sec}.{k}': v for sec in cp.sections() if sec != 'cygnss' for k, v in cp[sec].items()}
                configs.append((p[0], p[1], p[-2], json.dumps(s, sort_keys=True), m.mtime))
            elif base == 'cygnss_m36_best_obs_daily_workflow_manifest.json':
                d = json.load(tf.extractfile(m))
                manifests.append(dict(chunk=p[0], created=d['created_utc'], dates=d['dates'],
                                      **{k: d.get(k) for k in ('max_obs_per_day', 'cap_m36_block_size', 'region',
                                         'region_buffer_km', 'dem_source', 'dem_crop_cache', 'spacecraft')},
                                      status={r['date']: r['status'] for r in d['records']}))
            elif base.startswith('cygnss_best_obs_by_m36_window_') and base.endswith('.csv'):
                best[(p[0], p[1])] = pd.read_csv(tf.extractfile(m))
            elif base.endswith('_all_cyg.nc4') and p[-2] == 'merged':
                merged_md5[(p[0], p[1])] = md5(tf.extractfile(m).read())
    print('read', os.path.basename(tf_path), flush=True)
pd.DataFrame(configs, columns=['chunk', 'day', 'group', 'settings', 'mtime']).to_csv(OUT + '/run_configs.csv', index=False)
json.dump(manifests, open(OUT + '/workflow_manifests.json', 'w'))

# ---------------------------------------------------------------- logs
logrows = []
for fn in sorted(glob.glob(OP + 'artifacts/logs/*.log')):
    if not re.search(r'(cygnss_m36_best_obs_\d+|_fix_\d+)\.log$', fn):
        continue
    head, cur = {}, None
    with open(fn, errors='replace') as f:
        for line in f:
            m = re.match(r'(START_DATE|END_DATE|MAX_OBS_PER_DAY|CAP_M36_BLOCK_SIZE|SLURM_JOB_ID|COPERNICUS_DEM_PATH): (.*)', line)
            if m:
                head[m[1]] = m[2].strip()
            m = re.match(r'(out_dir|region|dem_source): (.*)', line)
            if m and cur is None:
                head[m[1]] = m[2].strip()
            m = re.match(r'Select best obs: (\S+)', line)
            if m:
                cur = dict(log=os.path.basename(fn), date=m[1], **head)
                logrows.append(cur)
            if cur is not None:
                m = re.match(r'(candidate_rows_in_region|selected_rows|max_obs_per_day): (\d+)', line)
                if m:
                    cur[m[1]] = int(m[2])
pd.DataFrame(logrows).to_csv(OUT + '/log_days.csv', index=False)
print('log day-records', len(logrows), flush=True)

# ---------------------------------------------------------------- staged files
par = pd.read_parquet('/gpfsm/dnb06/projects/p284/geosldas-analysis/projects/CYGNSS_L1_AZ/output/'
                      'coherency_filter/cygl1_obs_coherency_20200101_20221231.parquet')
par = {k: g.sort_values('obs_idx') for k, g in par.groupby('file_day')}


def read(fn):
    with Dataset(fn) as nc:
        a = {k: nc.getncattr(k) for k in nc.ncattrs()}
        d = pd.DataFrame({k: np.asarray(nc[k][:]) for k in
                          ['status', 'sc_num', 'sample_id', 'ch_id', 'year', 'day', 'ddm_timestamp_utc_sec']})
    return a, d


def gates(c):
    return dict(
        qf2_2048=int(((c.quality_flags_2.astype(np.int64) & 2048) != 0).sum()),
        land_conf=int((~(c.sp_land_confidence >= 2)).sum()),
        snr=int((~(c.ddm_snr > 2)).sum()), gain=int((~(c.sp_rx_gain > 1)).sum()),
        inc=int((~(c.sp_inc_angle < 65)).sum()),
        pekel_pct=int((~(c.pekel_sp_water_percentage_5km < 1)).sum()),
        pekel_flag=int((c.pekel_sp_water_flag != 0).sum()), sp_in_ddm=int((c.sp_in_ddm != 1).sum()),
        crop=int((~(c.brcs_crop_sum > 0)).sum()))


def score(c):
    n = lambda v, lo, hi: np.clip((v - lo) / (hi - lo), 0, 1)
    bits = c.quality_flags_2.astype(np.int64).map(lambda x: bin(x).count('1'))
    return 100 * (.30 * n(c.ddm_snr, 2, 18) + .25 * n(c.sp_rx_gain, 1, 15) + .20 * n(65 - c.sp_inc_angle, 0, 65)
                  + .10 * n(np.log10(np.maximum(c.brcs_crop_sum, 1)), 9, 12.1)
                  + .10 * np.where(c.quality_flags_2 == 0, 1, np.maximum(0, 1 - bits / 8))
                  + .03 * n(c.sp_land_confidence, 2, 3) + .02 * (1 - n(c.pekel_sp_water_percentage_5km, 0, 1)))


def keys(d):
    return list(zip(d.sc_num.astype(int), d.sample_id.astype(int), d.ch_id.astype(int), d.day.astype(int)))


rows = []
for day in DAYS:
    ymd = f'{day:%Y%m%d}'
    sub = f'Y{day:%Y}/M{day:%m}/'
    pregate = (day.year, day.month) == (2020, 7)
    src = (EXP + 'CYGNSS_L1_backup/Y2020_M07_pregate_20260629/' if pregate else EXP + 'CYGNSS_L1/' + sub) + NAME.format(ymd)
    a, d = read(src)
    inputs = json.loads(a['input_files_json'])
    chunk = inputs[0].split('/')[2]
    r = dict(date=ymd, pregate=pregate, created=a['created_utc'], chunk=chunk, requested=int(a['requested_obs_count']),
             ok=int(a['ok_count']), failed=int(a['failed_count']), rows=len(d), status1=int((d.status == 1).sum()),
             dem_source=a.get('dem_source'), dem_cache=a.get('dem_crop_cache'), veg_mode=a.get('vegetation_mode'),
             vegopacity=a.get('vegopacity_file'), l1_ver=a.get('cygnss_l1_version'),
             n_group_inputs=len(inputs), md5=md5(open(src, 'rb').read()))
    mine = [c for c in configs if c[0] == chunk and c[1] == ymd]
    r['n_run_config_in_tar'] = 0 if pregate else len(mine)
    # selected-obs CSV (not usable for the pre-gate files: their chunk dirs were overwritten by the rerun)
    c = None if pregate else best.get((chunk, ymd))
    r['tar_merged_md5_match'] = None if pregate else merged_md5.get((chunk, ymd)) == r['md5']
    if c is not None:
        r['csv_rows'] = len(c)
        r['candidates'] = int(c.candidate_count_in_tile_window.sum())
        r.update({'bad_' + k: v for k, v in gates(c).items()})
        r['score_maxdiff'] = float(np.max(np.abs(score(c) - c.quality_score)))
        doy = pd.to_datetime(c.source_date).dt.dayofyear
        r['csv_matches_file'] = (sorted(zip(c.spacecraft, c.sample_id, c.ch_id, doy)) == sorted(keys(d)))
        r['dup_tile_window'] = int(c.duplicated(['window', 'tile_index0']).sum())
    # coherency screen
    cohfn = EXP + 'CYGNSS_L1_coh040_216/' + sub + NAME.format(ymd)
    ca, cd = read(cohfn)
    p = par[int(ymd)]
    assert len(p) == len(d), (ymd, len(p), len(d))
    assert (p.sample_id.values == d.sample_id.values).all() and (p.sc_num.values == d.sc_num.values).all(), ymd
    coh = p.coherency_ratio.values
    keep = (coh >= 0.40) & (coh <= 2.16)
    r.update(coh_rows=len(cd), coh_status1=int((cd.status == 1).sum()), coh_attr=ca['coherency_filter'],
             coh_source=ca['coherency_filter_source_file'], coh_n_orig=int(ca['coherency_filter_n_obs_original']),
             coh_created_same=ca['created_utc'] == a['created_utc'],
             coh_exact_keepset=(keys(cd) == keys(d[keep])),
             drop_nan=int(np.isnan(coh).sum()), drop_nan_status1=int((np.isnan(coh) & (d.status.values == 1)).sum()),
             drop_low=int((coh < 0.40).sum()), drop_high=int((coh > 2.16).sum()))
    if c is not None:
        m = {(s, i, ch): v for s, i, ch, v in zip(c.spacecraft, c.sample_id, c.ch_id, c.coherency_ratio)}
        v = np.array([m.get((s, i, ch), np.nan) for s, i, ch in zip(d.sc_num, d.sample_id, d.ch_id)], float)
        r['coh_csv_vs_parquet_disagree'] = int((~(np.isclose(v, coh, equal_nan=True))).sum())
    rows.append(r)
    if day.day == 1:
        print('staged', ymd, flush=True)
pd.DataFrame(rows).to_csv(OUT + '/per_day.csv', index=False)
print('done')
