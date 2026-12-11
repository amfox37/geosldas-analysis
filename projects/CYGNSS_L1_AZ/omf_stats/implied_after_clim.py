import numpy as np,pandas as pd
z=np.load('l1_obs.npz');df=pd.DataFrame({k:z[k] for k in z.files});df=df[np.isfinite(df.obs)&np.isfinite(df.fcst)].copy()
df['of']=df.obs-df.fcst;dt=pd.to_datetime(df.date.astype(str),format='%Y%m%d');doy=dt.dt.dayofyear.values
df['pent']=np.where(dt.dt.is_leap_year.values&(doy>=59),(doy-2)//5+1,(doy-1)//5+1);df['yr']=dt.dt.year
print('fcst < -60 dB:',(df.fcst<-60).sum(),' fcst<-40:',(df.fcst<-40).sum())
# leave-one-year-out clim (honest, no self-fit): clim from the other 2 yrs
c=df.groupby(['tile','pent','yr'])['of'].agg(['sum','size']).reset_index()
tot=c.groupby(['tile','pent'])[['sum','size']].sum()
d=df.join(tot,on=['tile','pent']).join(c.set_index(['tile','pent','yr']),on=['tile','pent','yr'],rsuffix='_y')
n=d['size']-d['size_y'];m=(d['sum']-d['sum_y'])/n.where(n>0)
ok=(n>=10);r=(d['of']-m)[ok]
print('LOYO clim, cells with N>=10 from other years: share obs %.3f'%ok.mean())
print('std O-F raw %.3f -> LOYO-clim %.3f ; var %.2f -> %.2f; fcstvar mean %.2f; implied err var %.2f (std %.2f) vs errstd^2 9'%(d['of'][ok].std(),r.std(),d['of'][ok].var(),r.var(),d.fcstvar[ok].mean(),r.var()-d.fcstvar[ok].mean(),np.sqrt(r.var()-d.fcstvar[ok].mean())))
d2=d[ok].assign(r=r);d2['mo']=dt[ok].dt.month
print(d2.groupby('mo').apply(lambda g:pd.Series(dict(N=len(g),std_raw=g['of'].std(),std_clim=g.r.std(),implied_err_std=np.sqrt(max(g.r.var()-g.fcstvar.mean(),0)))),include_groups=False).round(2).T.to_string())
