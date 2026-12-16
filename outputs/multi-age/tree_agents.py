"""Predict all disjoint cause categories on the same held-out trees; retain unresolved outcomes."""
from pathlib import Path
import sys, hashlib
import numpy as np
import pandas as pd
from climate import attach

out,clim=map(Path,sys.argv[1:3])
d=attach(pd.read_csv(out/'panel.csv.gz'),clim)
d=d[d.CR.between(21,100)&d.MIST_CL_CD.eq(0)&d['first'].isin(['break','intact'])&
    d.CRb.between(0,100)&d.MIST_CL_CDb.between(0,6)&d.division.notna()].copy()
d['dry1']=d.frac1.ge(.25)
d['dry2']=d.frac2.ge(.25)
d['mask']=d['first'].eq('break').astype(int)+2*d.CRb.le(20).astype(int)+4*d.MIST_CL_CDb.gt(0).astype(int)
d['held']=d.site.map(lambda v:hashlib.sha256(v.encode()).digest()[0]%2)
dead=d['last'].eq('dead')
d['class']=np.select([d['last'].eq('unknown'),d['last'].eq('alive')],[-2,0],default=d.AGENTCDc.fillna(-1))
rows=[]
for horizon in ['5y','visit']:
    end=d['class'].copy()
    if horizon=='5y':
        valid=d.MORTYRc.notna()&d.MORTYRc.lt(d.year2)&(d.MORTYRc+1).gt(d.year1)
        end[dead & valid & d.MORTYRc.ge(d.year1+5)]=0
        end[dead & (~valid | ((d.MORTYRc+1).gt(d.year1+5)&d.MORTYRc.lt(d.year1+5)))]=-2
    work=d.assign(outcome=end)
    tr=work[work.held==0]
    te=work[work.held==1]
    env=['state','SPCD','dry1','dry2']
    states=tr.groupby(env+['ageband','mask']).size().rename('n').reset_index()
    states['p']=states.n/states.groupby(env+['ageband']).n.transform('sum')
    counts=tr.groupby(env+['mask','outcome']).size().rename('cases').reset_index()
    counts['q']=counts.cases/counts.groupby(env+['mask']).cases.transform('sum')
    mix=states.merge(counts,on=env+['mask'])
    mix['joint']=mix.p*mix.q
    pred=mix.groupby(env+['ageband','outcome']).joint.sum().unstack(fill_value=0)
    assert np.allclose(pred.sum(axis=1),1)
    test=te.groupby(env+['ageband','outcome']).size().unstack(fill_value=0)
    test=test.loc[test.index.intersection(pred.index)]
    pred=pred.loc[test.index].mul(test.sum(axis=1),axis=0)
    for (sp,age), obs in test.groupby(['SPCD','ageband']):
        y=obs.sum()
        f=pred.loc[obs.index].sum()
        for cause in sorted(set(y.index)|set(f.index)):
            rows.append(dict(horizon=horizon,species=sp,age=age,cause=int(cause),n=y.sum(),predicted=f.get(cause,0),observed=y.get(cause,0)))
p=pd.DataFrame(rows)
p.to_csv(out/'tree_cause_transfer.csv',index=False)
print(p[p.horizon.eq('visit')].groupby('cause')[['predicted','observed']].sum().round(1))
