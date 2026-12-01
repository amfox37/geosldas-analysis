#!/usr/bin/env python3
"""Sample only: re-run the repo's own selection functions on the saved QC-pass CSVs (read from the tars)
and compare with the saved best-obs CSVs; also count what the daily cap removed on the capped days."""
import io, os, sys, tarfile
from datetime import date, timedelta
import pandas as pd

OUT = os.path.dirname(os.path.abspath(__file__))
OP = '/discover/nobackup/projects/land_da/CYGNSS_operator/'
sys.path.insert(0, OP + 'scripts')
sys.path.insert(0, OP)
sys.dont_write_bytecode = True
import plot_cygnss_qc_m36_window_counts as S

CAPPED = [date(2020, 3, 8), date(2020, 3, 13), date(2020, 3, 14)]
SAMPLE = [date(2020, 1, 15), date(2020, 3, 15), date(2020, 9, 15), date(2021, 3, 15), date(2021, 9, 15),
          date(2022, 3, 15), date(2022, 9, 15)]
days = CAPPED + SAMPLE
need = {(d - timedelta(k), sc) for d in days for k in (0, 1) for sc in range(1, 9)}
qc = {}
for y in sorted({d.year for d, _ in need}):
    want = {f'cygnss_l1_qc_pass_{d:%Y%m%d}_cyg{sc:02d}.csv': (d, sc) for d, sc in need if d.year == y}
    with tarfile.open(f'{OP}artifacts/out_images/_tars/cygnss_qc_m36_window_counts_{y}.tar') as tf:
        for m in tf:
            k = want.get(m.name.split('/')[-1])
            if k and k not in qc:
                raw = tf.extractfile(m).read()
                qc[k] = pd.read_csv(io.BytesIO(raw)).to_dict('records') if raw.strip() else []
                if not raw.strip():
                    print('empty QC CSV (zero pass rows):', k[0], 'cyg%02d' % k[1])
    print('qc tar', y, len(qc), flush=True)

pdx = pd.read_csv(OUT + '/per_day.csv', dtype={'date': str}).set_index('date')
tiles = S.read_m36_tiles(OP + 'artifacts/data/geosldas/M36/LS_DAv8_M36_as_20191101.inst3_1d_lndfcstana_Nt.20191101_0300z.nc4')
region = S.region_from_args(type('A', (), dict(region='arizona', region_buffer_km=200.0))())
bounds = tuple(region['bounds'])
cache = {}
for day in days:
    ass, missing = [], 0
    for sc in range(1, 9):
        for src in (day - timedelta(1), day):
            if (src, sc) not in qc:
                missing += 1
                continue
            ass += S.assign_rows_to_m36_tiles(qc[(src, sc)], tiles, bounds, region=region, spacecraft=sc, source_date=src)
    full = S.select_best_by_tile_window(ass, day, 'left-closed')
    capped = S.limit_selected_rows(full, 900, 4)
    chunk = pdx.loc[f'{day:%Y%m%d}', 'chunk']
    yr = chunk.split('_')[-2][:4]
    cache.setdefault(yr, {})[(chunk, f'{day:%Y%m%d}')] = (full, capped, missing)
for yr, items in cache.items():
    with tarfile.open(f'{OP}artifacts/out_images/_tars/cygnss_m36_best_obs_daily_workflow_{yr}.tar') as tf:
        for m in tf:
            p = m.name.split('/')
            if len(p) < 4 or p[2] != 'best_obs' or not p[-1].endswith('.csv') or (p[0], p[1]) not in items:
                continue
            full, capped, missing = items[(p[0], p[1])]
            s = pd.read_csv(tf.extractfile(m))
            key = lambda it: {(int(r['window']), int(r['spacecraft']), int(r['sample_id']), int(r['ch_id'])) for r in it}
            a, b = key(capped), key(s.to_dict('records'))
            ncand = sum(r['candidate_count_in_tile_window'] for r in full)
            print(f'{p[1]}: QC-pass region obs in day windows {ncand}; tile-windows before cap {len(full)}; '
                  f'after cap {len(capped)}; saved {len(s)}; identical set {a == b} (only-recomputed {len(a-b)}, '
                  f'only-saved {len(b-a)}); removed by cap {len(full)-len(capped)}; QC CSVs missing {missing}', flush=True)
