"""Two consecutive census intervals. Establish coverage by revisited plots."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'biological-validation'))
from model import predict
from source23 import forest,split
from pathlib import Path
import pandas as pd,numpy as np,sys
raw,cache=map(Path,sys.argv[1:3])
models=np.load(cache/'models.npz')
rows=[]
for state in ['OR','WA']:
    b,_=forest(raw,state)
    b=b[b.species.isin(models.files)&~b.cluster.map(split)].copy()
    p=pd.read_csv(raw/f'{state}_PLOT.zip',dtype={'CN':str,'PREV_PLT_CN':str},
        usecols='CN PREV_PLT_CN MEASYEAR MEASMON REMPER PLOT_STATUS_CD'.split())
    t=pd.read_csv(raw/f'{state}_TREE.zip',dtype={i:str for i in ['CN','PREV_TRE_CN','PLT_CN']},
        usecols='CN PREV_TRE_CN PLT_CN STATUSCD'.split())
    nxt=t[['PREV_TRE_CN','CN','PLT_CN']].rename(columns=dict(CN='tree2',PLT_CN='plot2'))
    b=b.merge(nxt,left_on='CN',right_on='PREV_TRE_CN')
    third=p[p.PLOT_STATUS_CD.eq(1)].rename(columns=dict(CN='plot3',MEASYEAR='yr3',MEASMON='mo3',REMPER='rem3'))
    b=b.merge(third,left_on='plot2',right_on='PREV_PLT_CN')
    b['dt2']=b.rem3.fillna(b.yr3-b.MEASYEAR2+(b.mo3-b.MEASMON2).fillna(0)/12)
    b=b[b.dt2.between(8,12)]
    last=t[['PREV_TRE_CN','PLT_CN','STATUSCD']].rename(columns=dict(PREV_TRE_CN='tree2',PLT_CN='plot3',STATUSCD='last'))
    b=b.merge(last,on=['tree2','plot3'],how='left')
    assert b.CN.is_unique
    b['early']=b.y
    b['y']=np.where(b.early==1,1.,np.where((b.early==0)&b['last'].isin([1,2]),b['last'].eq(2).astype(float),np.nan))
    for s,g in b.groupby('species'):
        v=models[s]
        u=g[['species','cluster','z','early','y','dt','dt2']].copy()
        u['half']=predict(v[:-1].reshape(8,8),v[-1],1,g.z,g.dt)
        u['full']=predict(v[:-1].reshape(8,8),v[-1],1,g.z,g.dt+g.dt2)
        rows.append(u)
    print(state,len(b),b.y.count(),flush=True)
pd.concat(rows).to_csv(cache/'long_z.csv',index=False)

