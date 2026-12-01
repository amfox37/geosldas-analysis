import json, collections, pandas as pd, numpy as np
r=pd.read_csv('per_day.csv',dtype={'date':str}); r['year']=r.date.str[:4]
c=pd.read_csv('run_configs.csv',dtype={'day':str}); L=pd.read_csv('log_days.csv')
M=json.load(open('workflow_manifests.json'))
print('--- days',len(r),'pregate',r.pregate.sum())
for k in ['dem_source','dem_cache','veg_mode','vegopacity','l1_ver','coh_attr','tar_merged_md5_match','csv_matches_file','coh_exact_keepset','coh_created_same','dup_tile_window','coh_csv_vs_parquet_disagree','n_run_config_in_tar']:
    print(k, r[k].value_counts(dropna=False).head(12).to_dict())
print('bad gate totals', r.filter(like='bad_').sum().to_dict(), 'score maxdiff', r.score_maxdiff.max())
print('ok+failed!=requested', ((r.ok+r.failed)!=r.requested).sum(), 'rows!=requested',(r.rows!=r.requested).sum(), 'ok!=status1',(r.ok!=r.status1).sum())
print('csv_rows!=rows', ((~r.pregate)&(r.csv_rows!=r.rows)).sum())
print(r.groupby(['year','pregate'])[['candidates','requested','ok','failed','coh_rows','coh_status1','drop_nan','drop_nan_status1','drop_low','drop_high']].sum().to_string())
print(r.groupby('year')[['requested','ok','failed','coh_rows','coh_status1','drop_nan','drop_low','drop_high']].sum().to_string())
print('max requested',r.requested.max(),r.requested.min(), 'days with ok>0',(r.ok>0).sum(),(r.coh_status1>0).sum())
print('created range by pregate', r.groupby('pregate').created.agg(['min','max']).to_string())
print('coh source ok', r.coh_source.str.contains('/CYGNSS_L1/Y').all())
print('--- run_config distinct (excluding cygnss section)')
print(len(c), 'files;', c.groupby(['chunk','day']).ngroups,'chunk-days;', c.day.nunique(),'distinct days')
for s,g in c.groupby('settings'):
    print(len(g), g.day.min(), g.day.max(), s)
used=r[~r.pregate]; u=c.merge(used[['chunk','date']],left_on=['chunk','day'],right_on=['chunk','date'])
print('configs belonging to used files:',len(u),'days',u.date.nunique(), u.date.str[:4].value_counts().sort_index().to_dict(), 'distinct', u.settings.nunique())
d=sorted(u.date.unique()); print('used days with config by month', pd.Series([x[:6] for x in d]).value_counts().sort_index().to_dict())
print('--- manifests',len(M), collections.Counter((m['max_obs_per_day'],m['cap_m36_block_size'],m['region'],m['region_buffer_km'],m['dem_source']) for m in M))
mk={m['chunk']:m for m in M}
print('used days with manifest listing them', sum(1 for _,x in used.iterrows() if x.chunk in mk and f"{x.date[:4]}-{x.date[4:6]}-{x.date[6:]}" in mk[x.chunk]['dates']))
# map each used file -> log
L['chunk']=L.out_dir.str.split('/').str[-1]
L['ymd']=L.date.str.replace('-','')
res=[]
for _,x in r.iterrows():
    g=L[(L.ymd==x.date)&(L.chunk==x.chunk)&(L.selected_rows==x.requested)]
    res.append(dict(date=x.date,pregate=x.pregate,n=len(g),logs=';'.join(g.log),caps=';'.join(sorted(set(g.MAX_OBS_PER_DAY.astype(str)))),
        cap_line=';'.join(sorted(set(g.max_obs_per_day.astype(str)))), cand_log=g.candidate_rows_in_region.max() if len(g) else np.nan, sel=x.requested, region=';'.join(sorted(set(g.region.astype(str))))))
R=pd.DataFrame(res); R.to_csv('file_to_log.csv',index=False)
print('--- log match: n logs per file', R.n.value_counts().to_dict())
print(R.groupby(['pregate','caps','cap_line','region']).size().to_string())
print(R[R.pregate][['date','logs','sel','cand_log']].to_string(index=False))
print('unmatched', R[R.n==0].date.tolist()[:20])
