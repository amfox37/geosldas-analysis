# usage: stats_l1.py <l1_obs.npz> <errstd>   (prints tables; writes tables to stdout)
import sys,numpy as np,pandas as pd
z=np.load(sys.argv[1]); es=float(sys.argv[2])
df=pd.DataFrame({k:z[k] for k in z.files})
df=df[np.isfinite(df.obs)&np.isfinite(df.fcst)&(df.obs<1e10)&(df.fcst<1e10)&(df.obs>-9000)].copy()
df['of']=df.obs-df.fcst
dt=pd.to_datetime(df.date.astype(str),format='%Y%m%d'); df['month']=dt.dt.strftime('%Y-%m'); df['ym']=dt.dt.month
doy=dt.dt.dayofyear.values; leap=dt.dt.is_leap_year.values
df['pent']=np.where(leap&(doy>=59),(doy-2)//5+1,(doy-1)//5+1)
df['band']=pd.cut(df.lat,[29,33,36.5,40],labels=['29-33N','33-36.5N','36.5-40N'])
pd.set_option('display.max_columns',30,'display.width',250,'display.float_format','{:.3f}'.format)
print('N obs',len(df),'errstd',es,'errstd^2',es**2)
print('N/day mean',df.groupby('date').size().mean(),' days',df.date.nunique())
print('N per year',df.groupby(dt.dt.year).size().to_dict())
def summ(g):
    v=g['of'].var(); fv=g.fcstvar.mean(); ov=g.obsvar.mean()
    return pd.Series(dict(N=len(g),mean_OF=g['of'].mean(),std_OF=g['of'].std(),fcstvar=fv,obsvar=ov,var_OF=v,implied_err_var=v-fv,implied_err_std=np.sqrt(max(v-fv,0)),var_OF_minus_fv_ov=v-fv-ov,ratio_var_OF_to_fv_ov=v/(fv+ov),std_obs_over_std_fcst=g.obs.std()/g.fcst.std()))
print('\nOVERALL');print(summ(df).to_frame().T)
print('\nPER BAND');print(df.groupby('band',observed=True).apply(summ,include_groups=False))
print('\nPER MONTH');print(df.groupby('month').apply(summ,include_groups=False))
print('\nPER CALENDAR MONTH');print(df.groupby('ym').apply(summ,include_groups=False))
print('\nN per pentad (all years)');print(df.groupby('pent').size().describe())
# climatology per tile x pentad
c=df.groupby(['tile','pent'])['of'].agg(['mean','size']).rename(columns={'mean':'clim','size':'n'})
d2=df.join(c,on=['tile','pent'])
ok=d2.n>=10
print('\nPENTAD CLIM (tile x pentad, all years pooled)')
print('share of tile-pentad cells with N<10: %.3f'%(c.n<10).mean(),' share of obs in those cells: %.3f'%(~ok).mean())
for nm,m in [('all obs',slice(None)),('obs in cells N>=10',ok)]:
    a=d2.loc[m]; r=a['of']-a.clim
    print(f'{nm}: std O-F before {a["of"].std():.3f}  after {r.std():.3f}  (var reduction {1-r.var()/a["of"].var():.3f}); mean before {a["of"].mean():.3f}')
# per-year-cell clim (tile x pentad, using only that year's data would be overfit); also tile-only mean
t=df.groupby('tile')['of'].transform('mean'); print('tile-mean-only removal: std after %.3f'%(df['of']-t).std())
print('\nOUTLIERS: |O-F|>5*std:',(np.abs(df['of']-df['of'].mean())>5*df['of'].std()).sum(),
 ' obs range [%.2f,%.2f] fcst range [%.2f,%.2f]'%(df.obs.min(),df.obs.max(),df.fcst.min(),df.fcst.max()),
 ' frac obs outside fcst 1-99pct: %.3f'%(((df.obs<df.fcst.quantile(.01))|(df.obs>df.fcst.quantile(.99))).mean()))
print('obsvar unique:',np.unique(df.obsvar.round(3))[:5],' fcstvar pctiles',df.fcstvar.quantile([.05,.5,.95]).round(3).tolist())
print('\nobs, fcst quantiles'); print(df[['obs','fcst','of']].quantile([.01,.05,.25,.5,.75,.95,.99]))
# pentad counts per pentad
print('\nPER PENTAD N / std_OF (first 73)');print(df.groupby('pent')['of'].agg(['size','mean','std']).T.round(2).to_string())
