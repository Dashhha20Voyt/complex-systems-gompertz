"""Reconstruct the two original samples with recorded causes. Only write aggregate outputs in report folder."""
import pandas as pd,numpy as np,sys
from pathlib import Path
D=Path(sys.argv[1])
def human(c):
    demo=pd.read_sas(D/('DEMO'+c+'.xpt'))[['SEQN','RIDAGEYR','SDMVSTRA','SDMVPSU','WTMEC2YR']]
    a=[]
    for line in (D/(c+'.dat')).read_text().splitlines():
        if line[14]!='1' or line[15] not in '01':continue
        months=line[39:].split()
        if len(months)==1:months=[months[0][:3],months[0][3:]]
        assert len(months)==2
        if months[1]!='.':a.append([int(line[:6]),int(line[15]),float(months[1]),line[16:19]])
    g=demo.merge(pd.DataFrame(a,columns=['SEQN','death','months','cause']),validate='1:1')
    g=g[(g.RIDAGEYR.between(20,39)|g.RIDAGEYR.between(61,76))&(g.WTMEC2YR>0)&((g.death==1)|(g.months>=48))].copy()
    g['y']=((g.death==1)&(g.months<=48)).astype(int)
    g['old']=g.RIDAGEYR>60
    g['plot']=c+'_'+g.SDMVSTRA.astype(str)+'_'+g.SDMVPSU.astype(str)
    g['heart']=g.cause.eq('001')&g.y.eq(1)
    g['other']=g.y.eq(1)&~g.heart
    return g[['old','plot','y','heart','other','WTMEC2YR']]
def pine():
    cols='CN PREV_TRE_CN PLT_CN SPCD STATUSCD BHAGE AGENTCD'.split()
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
    v=t[t.STATUSCD.eq(1)&(t.BHAGE.between(20,60)|t.BHAGE.between(200,340))&t.MEASYEAR.ge(2000)]
    g=v.merge(t[t.PREV_TRE_CN.notna()],left_on='CN',right_on='PREV_TRE_CN',suffixes=('','_end'))
    g['dt']=g.REMPER_end.fillna(g.MEASYEAR_end-g.MEASYEAR+(g.MEASMON_end-g.MEASMON).fillna(0)/12)
    g=g[g.dt.between(8,12)&g.STATUSCD_end.isin([1,2])].copy()
    g['id']=g.CN.map(root)
    g['plot']=g.UNITCD.astype(str)+'_'+g.COUNTYCD.astype(str)+'_'+g.PLOT.astype(str)
    g['y']=g.STATUSCD_end.eq(2).astype(int)
    g['old']=g.BHAGE>=200
    g=g.sort_values('MEASYEAR',kind='stable').drop_duplicates('id').copy()
    return g[['plot','old','y','dt','MEASYEAR','MEASYEAR_end','AGENTCD_end']]
if __name__=='__main__':
    a=pine()
    print(pd.crosstab(a.loc[a.y.eq(1),'AGENTCD_end'].fillna(-1),a.old))
    print(a.groupby('old').y.agg(['size','sum']))
    a.to_csv(D/'pine21.csv',index=False)

