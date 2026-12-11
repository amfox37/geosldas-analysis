# usage: compare_scaling_file.py <l1_obs.npz> <scaling.nc4> <tilecoord.bin> <tilegrids.bin> [errstd]
# z-score scale obs with the actual scaling file: o' = (o-o_mean)/o_std*m_std + m_mean, then O-F stats.
import sys; sys.path.insert(0,'/gpfsm/dnb06/projects/p284/geosldas-analysis/projects/obs_scaling_params/cygnss_l1'); sys.path.insert(0,'/gpfsm/dnb06/projects/p284/geosldas-analysis/projects/obs_scaling_params')
import numpy as np,pandas as pd
from netCDF4 import Dataset
from obs_scaling_utils import read_tilecoord,read_tilegrids
from get_obs_scaling_owner_tile import get_owner_grid_ind
z=np.load(sys.argv[1]); es=float(sys.argv[5]) if len(sys.argv)>5 else 3.0
tc=read_tilecoord(sys.argv[3]); gg,_=read_tilegrids(sys.argv[4]); ti,tj=get_owner_grid_ind(tc,gg)
df=pd.DataFrame({k:z[k] for k in z.files}); df=df[np.isfinite(df.obs)&np.isfinite(df.fcst)].reset_index(drop=True)
t=df.tile.values.astype(int)-1; df['i']=ti[t]; df['j']=tj[t]
dt=pd.to_datetime(df.date.astype(str),format='%Y%m%d'); doy=dt.dt.dayofyear.values
df['pent']=np.where(dt.dt.is_leap_year.values&(doy>=59),(doy-2)//5+1,(doy-1)//5+1); df['mo']=dt.dt.month
d=Dataset(sys.argv[2]); P={}
for k in ['o_mean','o_std','m_mean','m_std','n_data']:
    a=d[k][:]; P[k]=np.ma.filled(a,np.nan)[df.pent.values-1,df.j.values,df.i.values]
for k,v in P.items(): df[k]=v
ok=np.isfinite(df.o_mean)&np.isfinite(df.o_std)&(df.o_std>0)
print('obs total %d; with valid scaling params %d (%.1f%%); dropped %d'%(len(df),ok.sum(),100*ok.mean(),(~ok).sum()))
s=df[ok].copy(); s['obs_s']=(s.obs-s.o_mean)/s.o_std*s.m_std+s.m_mean; s['of_raw']=s.obs-s.fcst; s['of']=s.obs_s-s.fcst
# obsvar after scaling in GEOSldas: errstd stays in model units (scale factor not applied) -> report both
print('std O-F raw (same obs) %.3f -> scaled %.3f ; mean %.3f -> %.3f'%(s.of_raw.std(),s['of'].std(),s.of_raw.mean(),s['of'].mean()))
def summ(g):
    v=g['of'].var(); fv=g.fcstvar.mean(); k=(g.m_std/g.o_std)
    return pd.Series(dict(N=len(g),mean_OF=g['of'].mean(),std_OF=g['of'].std(),fcstvar=fv,var_OF=v,implied_err_var=v-fv,implied_err_std=np.sqrt(max(v-fv,0)),ratio_to_fv_plus_errstd2=v/(fv+es**2),std_obs_s_over_std_fcst=g.obs_s.std()/g.fcst.std(),mean_scale_ratio_mstd_ostd=k.mean(),med_ratio=k.median()))
pd.set_option('display.max_columns',30,'display.width',250,'display.float_format','{:.3f}'.format)
print('\nOVERALL');print(summ(s).to_frame().T)
s['band']=pd.cut(s.lat,[29,33,36.5,40],labels=['29-33N','33-36.5N','36.5-40N'])
print('\nPER BAND');print(s.groupby('band',observed=True).apply(summ,include_groups=False))
print('\nPER CALENDAR MONTH');print(s.groupby('mo').apply(summ,include_groups=False))
s['month']=dt[ok].dt.strftime('%Y-%m').values
print('\nPER MONTH');print(s.groupby('month').apply(summ,include_groups=False)[['N','std_OF','fcstvar','implied_err_std','ratio_to_fv_plus_errstd2','std_obs_s_over_std_fcst']])
# dropped obs: where
print('\nDropped obs by calendar month (share):');print((1-ok.groupby(df.mo).mean()).round(3).to_dict())
print('n_data among valid: pctiles',np.nanpercentile(s.n_data,[1,5,25,50,75]).round(0).tolist())
# tails: obs outside model range
print('frac |O-F scaled|>3*errstd(=%.1f): %.4f ; >5*std: %.4f'%(3*es,(np.abs(s['of'])>3*es).mean(),(np.abs(s['of']-s['of'].mean())>5*s['of'].std()).sum()/len(s)))
