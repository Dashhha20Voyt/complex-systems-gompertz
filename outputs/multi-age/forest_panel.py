"""Reproduce the three-visit FIA panel from state TREE/PLOT CSV zip files."""
from pathlib import Path
import sys
import pandas as pd
import numpy as np

src, out = map(Path, sys.argv[1:3])
cols = 'CN PREV_TRE_CN PLT_CN SPCD STATUSCD HT ACTUALHT HTCD AGENTCD MORTYR BHAGE CR MIST_CL_CD'.split()
ids = dict.fromkeys(cols[:3], str)

def build(state):
    p = pd.read_csv(src / f'{state}_PLOT.zip', usecols='CN PREV_PLT_CN STATECD UNITCD COUNTYCD PLOT MEASYEAR MEASMON'.split(),
                    dtype={'CN':str,'PREV_PLT_CN':str})
    p = p[p.MEASYEAR.between(1990, 2030)].copy()
    p['year'] = p.MEASYEAR + (p.MEASMON.fillna(7)-.5)/12
    p['site'] = p[['STATECD','UNITCD','COUNTYCD','PLOT']].astype(str).agg('-'.join,axis=1)
    p['state'] = state
    p = p[['CN','PREV_PLT_CN','year','site','state']]
    parts = []
    for r in pd.read_csv(src / f'{state}_TREE.zip', usecols=cols, dtype=ids,chunksize=200000):
        parts.append(r.loc[r.SPCD.isin([122,202])])
    r = pd.concat(parts,ignore_index=True)
    r = r.merge(p[['CN','site','year','state']].rename(columns={'CN':'PLT_CN'}),on='PLT_CN',validate='m:1')
    r['intact'] = (r.HT.eq(r.ACTUALHT) & r.HT.gt(0))
    r['broken'] = (r.ACTUALHT.lt(r.HT) & r.ACTUALHT.gt(0))
    r['age'] = r.BHAGE.where(r.BHAGE.between(1,998))
    # One direct successor per visit. Ambiguous links do not define a trajectory.
    nxt = r[r.PREV_TRE_CN.notna() & ~r.PREV_TRE_CN.duplicated(keep=False)].copy()
    root = r[r.intact & r.STATUSCD.eq(1) & r.age.notna()].copy()
    # A third visit to the plot is required independently of the tree's fate.
    ps = p[p.PREV_PLT_CN.notna() & ~p.PREV_PLT_CN.duplicated(keep=False)]
    revis = p.merge(ps, left_on='CN',right_on='PREV_PLT_CN',suffixes=('0','1'))
    revis = revis.merge(ps.rename(columns={c:c+'2' for c in ps}),left_on='CN1',right_on='PREV_PLT_CN2')
    revis = revis[(revis['year1']-revis['year0']).between(8,12) & (revis['year2']-revis['year1']).between(8,12)]
    root = root.merge(revis[['CN0','CN1','CN2','year1','year2']],left_on='PLT_CN',right_on='CN0',validate='m:1')
    def follow(df,prev,plot,stage):
        keep = 'PREV_TRE_CN PLT_CN CN SPCD STATUSCD intact broken HTCD AGENTCD MORTYR CR MIST_CL_CD'.split()
        rn = {c:c+stage for c in keep}
        return df.merge(nxt[keep].rename(columns=rn),left_on=[prev,plot,'SPCD'],
                        right_on=[rn['PREV_TRE_CN'],rn['PLT_CN'],rn['SPCD']],how='left',validate='m:1')
    root = follow(root,'CN','CN1','b')
    root = follow(root,'CNb','CN2','c')
    # Avoid reusing a tree when overlapping three-visit windows occur.
    # Root ancestral ID traces even visits for which age was not recorded.
    parent = r.set_index('CN').PREV_TRE_CN.dropna().to_dict()
    def ancestor(c):
        seen=set()
        while c in parent and c not in seen:
            seen.add(c)
            c=parent[c]
        return c
    root['tree'] = root.CN.map(ancestor)
    root = root.sort_values('year').drop_duplicates('tree')
    root['first'] = np.select([root.STATUSCDb.eq(2),root.STATUSCDb.eq(1)&root.brokenb.eq(True),
                               root.STATUSCDb.eq(1)&root.intactb.eq(True)],['dead','break','intact'],default='unknown')
    root['last'] = np.select([root.STATUSCDc.eq(2),root.STATUSCDc.eq(1)],['dead','alive'],default='unknown')
    root['restored'] = root.STATUSCDc.eq(1)&root.intactc.eq(True)
    return root['state site tree SPCD age year year1 year2 CR CRb MIST_CL_CD MIST_CL_CDb AGENTCDb MORTYRb HTCD HTCDb HTCDc first last restored AGENTCDc MORTYRc'.split()]

data = pd.concat([build('OR'),build('WA')],ignore_index=True)
data['ageband'] = pd.cut(data.age,[0,49,99,149,float('inf')],labels=['1-49','50-99','100-149','150+'])
data.to_csv(out/'panel.csv.gz',index=False)
print(pd.crosstab([data.state,data.SPCD,data.ageband],data['first']).to_string())
print(pd.crosstab([data.state,data.SPCD,data.ageband],data['last'].where(data['first'].eq('break'))).to_string())
