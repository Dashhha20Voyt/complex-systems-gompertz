"""FIA Oregon. One linked interval per ponderosa pine, first eligible census."""
from pathlib import Path
import pandas as pd,numpy as np,sys
D=Path(sys.argv[1])
O=Path(__file__).resolve().parent
cols='CN PREV_TRE_CN PLT_CN SPCD STATUSCD BHAGE'.split()
frames=[]
for g in pd.read_csv(D/'OR_TREE.zip',usecols=cols,dtype={k:str for k in cols[:3]},chunksize=200000):
    frames.append(g[g.SPCD==122].copy())
t=pd.concat(frames,ignore_index=True)
p=pd.read_csv(D/'OR_PLOT.zip',usecols='CN MEASYEAR MEASMON REMPER UNITCD COUNTYCD PLOT'.split(),dtype={'CN':str})
t=t.join(p.set_index('CN'),on='PLT_CN',validate='m:1')
parent=dict(zip(t.CN,t.PREV_TRE_CN))
def root(x):
    for _ in range(50):
        prev=parent.get(x)
        if pd.isna(prev):return x
        x=prev
    raise ValueError('cycle')
v=t[t.STATUSCD.eq(1)&t.BHAGE.between(1,998)&t.MEASYEAR.ge(2000)]
g=v.merge(t[t.PREV_TRE_CN.notna()],left_on='CN',right_on='PREV_TRE_CN',suffixes=('','_end'))
g['dt']=g.REMPER_end.fillna(g.MEASYEAR_end-g.MEASYEAR+(g.MEASMON_end-g.MEASMON).fillna(0)/12)
g=g[g.dt.between(8,12)].copy()
g['id']=g.CN.map(root)
g['plot']=g.UNITCD.astype(str)+'_'+g.COUNTYCD.astype(str)+'_'+g.PLOT.astype(str)
g['y']=g.STATUSCD_end.eq(2).astype(int)
g=g.sort_values('MEASYEAR')
rows=[]
for label,low,high in [('main',(20,60),(200,340)),('narrow',(30,50),(230,310)),('wide',(10,75),(150,400))]:
    a=g[g.BHAGE.between(*low)|g.BHAGE.between(*high)].copy()
    a['old']=a.BHAGE>=high[0]
    print(label,a.groupby(['old','STATUSCD_end']).size().to_dict(),flush=True)
    b=a[a.STATUSCD_end.isin([1,2])].drop_duplicates('id').copy()
    for k,j in [(label,b),(label+'_shared',b[b.groupby('plot').old.transform('nunique')==2])]:
        if not len(j):continue
        j=j.copy()
        j['sample']=k
        rows.append(j[['sample','plot','old','y','dt','BHAGE','MEASYEAR']])
out=pd.concat(rows)
out.to_csv(D/'pine20.csv',index=False)
print(out.groupby(['sample','old']).agg(n=('y','size'),dead=('y','sum'),plots=('plot','nunique'),age=('BHAGE','mean'),dt=('dt','mean')))

