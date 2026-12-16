import pandas as pd,numpy as np,sys
from pathlib import Path
src=Path(sys.argv[1]);dst=Path(sys.argv[2])
for st in ('OR','WA'):
 p=pd.read_csv(src/(st+'_PLOT.zip'),dtype={'CN':str},usecols='CN MEASYEAR MEASMON REMPER UNITCD COUNTYCD PLOT'.split()).set_index('CN')
 t=pd.read_csv(src/(st+'_TREE.zip'),dtype={k:str for k in ['CN','PREV_TRE_CN','PLT_CN']},usecols='CN PREV_TRE_CN PLT_CN SPCD STATUSCD AGENTCD CR HT BHAGE'.split()).join(p,on='PLT_CN')
 prev=dict(zip(t.CN,t.PREV_TRE_CN))
 def root(i):
    for j in range(60):
        if pd.isna(prev.get(i)):return i
        i=prev[i]
    raise ValueError(i)
 t['x']=np.where(t.CR.between(1,100)&t.HT.between(1,500)&t.STATUSCD.eq(1),t.HT*t.CR/100,np.nan)
 b=t[t.x.notna()&t.BHAGE.between(1,998)&t.MEASYEAR.ge(2000)]
 g=b.merge(t.loc[t.PREV_TRE_CN.notna(),'PREV_TRE_CN STATUSCD AGENTCD REMPER MEASYEAR MEASMON x'.split()],left_on='CN',right_on='PREV_TRE_CN',suffixes=('','2'))
 g['dt']=g.REMPER2.fillna(g.MEASYEAR2-g.MEASYEAR+(g.MEASMON2-g.MEASMON).fillna(0)/12)
 g=g[g.dt.between(8,12)].copy()
 g['id']=g.CN.map(root)
 g=g.sort_values(['MEASYEAR','CN']).drop_duplicates('id')
 g['cluster']=g.UNITCD.astype(str)+'/'+g.COUNTYCD.astype(str)+'/'+g.PLOT.astype(str)
 g['y']=g.STATUSCD2.map({1:0,2:1})
 g['age']=g.BHAGE
 g['alt']=g.y.mask(g.y.eq(1)&g.AGENTCD2.eq(80),0.)
 names=pd.read_csv(src/'species13.csv',encoding='latin1',usecols=['SPCD','GENUS','SPECIES'])
 g=g.merge(names,on='SPCD',validate='m:1');g['species']=g.GENUS+' '+g.SPECIES
 g=g[g.species.str.fullmatch('[A-Z][a-z-]+ [a-z-]+',na=False)&~g.SPECIES.isin(['sp','spp'])]
 g['end']=g.x2
 g['state']=st
 print(st,len(g),flush=True)
 g['state species id cluster age dt x end y alt'.split()].to_csv(dst/(st+'.csv'),index=False)

