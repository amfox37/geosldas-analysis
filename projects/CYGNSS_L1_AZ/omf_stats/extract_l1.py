# usage: extract_l1.py <ens_avg dir> <out.npz> [species_index=13]
import sys,glob,numpy as np
from netCDF4 import Dataset
from multiprocessing import Pool
root,out=sys.argv[1],sys.argv[2]; sp=int(sys.argv[3]) if len(sys.argv)>3 else 13
def rd(f):
    d=Dataset(f); m=(d['species'][:]==sp)
    if not m.any(): return None
    g=lambda k:np.asarray(d[k][:][m].filled(np.nan),dtype='f8')
    t=f.split('.')[-2].rstrip('z')
    n=m.sum(); return (np.full(n,int(t[:8])),np.full(n,int(t[9:11])),d['tilenum'][:][m].data,g('lon'),g('lat'),g('obs'),g('obsvar'),g('fcst'),g('fcstvar'))
files=sorted(glob.glob(root+'/Y*/M*/*ldas_ObsFcstAna*.nc4'))
with Pool(8) as p: r=[x for x in p.map(rd,files,chunksize=50) if x]
names='date hour tile lon lat obs obsvar fcst fcstvar'.split()
np.savez(out,**{n:np.concatenate([x[i] for x in r]) for i,n in enumerate(names)})
print(len(files),'files',sum(len(x[0]) for x in r),'obs')
