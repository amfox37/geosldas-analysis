#!/usr/bin/env python3
"""Compare emulated reader + operator domain rule with the L1 rows already extracted from ObsFcstAna."""
import numpy as np, pandas as pd
from datetime import datetime
exec(open('audit_reader.py').read().split('def read_run(run):')[0])
def k(d,a,b): return pd.MultiIndex.from_arrays([d['T'].values.astype(np.int64),d[a].values.astype(np.float32),d[b].values.astype(np.float32)])
yr=lambda T:(EPOCH+pd.to_timedelta(np.asarray(T)-1,unit='s')).year
jul=lambda T:(np.asarray(T)>182*86400)&(np.asarray(T)<=213*86400)
for name,s in sel.items():
    print(name,'reader-selected by year',pd.Series(yr(s['T'])).value_counts().sort_index().to_dict(),'| with all support in domain',pd.Series(yr(s['T'][s.support_ok])).value_counts().sort_index().to_dict(),'total',len(s),int(s.support_ok.sum()),
          '| days',pd.Series((s['T'].values-1)//86400).nunique())
for run in ['OLv8_M36_AZ_fixedop','DA_L1_full_xc015_coh040216_fixedop','DA_L3_fixedop','DA_SMAP_fixedop']:
    o=pd.read_parquet(f'ofa_{run}.parquet'); s=sel['after_screen' if 'coh040216' in run else 'before_asread']; s=s[s.support_ok]
    ko,ks=k(o,'lon','lat'),k(s,'sp_lon','sp_lat')
    extra,miss=(~ko.isin(ks)),(~ks.isin(ko))
    print(f'{run}: run {len(o)}, expected {len(s)}, in run not expected {extra.sum()}, expected not in run {miss.sum()} (by year {pd.Series(yr(s["T"][miss])).value_counts().sort_index().to_dict()}, July2020 {int(jul(s["T"][miss]).sum())})')
a,b=[pd.read_parquet(f'ofa_{r}.parquet') for r in ('DA_L3_fixedop','DA_SMAP_fixedop')]
ka,kb=k(a,'lon','lat'),k(b,'lon','lat')
print('L3 not SMAP',(~ka.isin(kb)).sum(),'SMAP not L3',(~kb.isin(ka)).sum())
o=pd.read_parquet('ofa_OLv8_M36_AZ_fixedop.parquet'); ko=k(o,'lon','lat')
print('L3 not OL',(~ka.isin(ko)).sum(),'OL not L3',(~ko.isin(ka)).sum(),'SMAP not OL',(~kb.isin(ko)).sum(),'OL not SMAP',(~ko.isin(kb)).sum())
for n,x in [('OL not L3',o[~ko.isin(ka)]),('SMAP not L3',b[~kb.isin(ka)])]:
    print(n,'by month',pd.Series((EPOCH+pd.to_timedelta(x['T'].values-1,unit='s')).strftime('%m')).value_counts().sort_index().to_dict())
