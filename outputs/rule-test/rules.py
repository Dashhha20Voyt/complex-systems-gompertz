"""Falsification check conditional on the fitted transition generators of XXXII.
Run trees.py RAW CACHE, then rules.py CACHE from the same project.
The oracle envelope is retrospective. Only the Brier-selected rule is prospective
with respect to the held-out outcomes. No individual records are exported.
"""
import os
for key in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:
    os.environ[key]='1'
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy.linalg import expm
from scipy.optimize import brentq

out=Path(__file__).resolve().parent
cache=Path(sys.argv[1])
ref=pd.read_csv(out.parent/'biological-validation'/'follow.csv').set_index('species')
models=np.load(cache/'models.npz')
data=pd.read_csv(cache/'base.csv',low_memory=False)
forest=pd.read_csv(cache/'long_z.csv')
old=pd.read_csv(cache/'long.csv')
pd.testing.assert_frame_equal(forest.drop(columns='z'),old,check_exact=False)
b=data[(~data.train)&data['first']&data.species.isin(['Mus musculus','Homo sapiens','Plantago lanceolata'])].copy()
b['dt2']=b.dt*np.where(b.species.eq('Plantago lanceolata'),6/11,.5)
b['dt']-=b.dt2
test=pd.concat([forest,b],ignore_index=True).dropna(subset=['early','y'])
rules={}
for mask in range(128,256,2):
    q=np.array([(mask>>i)&1 for i in range(8)])
    if any(q[i]>q[i|bit] for i in range(8) for bit in (1,2,4)):continue
    cuts=[str(i) for i in range(1,8) if q[i] and all(not q[i^bit] for bit in (1,2,4) if i&bit)]
    rules['or'.join(cuts)]=q
assert len(rules)==18

def lookup(dt,z):
    t,j=np.unique(dt,return_inverse=True)
    return t,j,np.asarray(z,int)

def survival(Q,grid):
    t,j,z=grid
    return expm(t[:,None,None]*Q).sum(2)[j,z]

def ratio(A,g1,g2,v):
    a=survival(A,g1)
    b=survival(A,g2)
    h1=-np.log(a.mean())/v.dt.mean()
    h2=-np.log(b.sum()/a.sum())/np.average(v.dt2,weights=a)
    return h2/h1

rows=[]
for s,v in test.groupby('species'):
    a=data[data.species.eq(s)&data.train&data.y.notna()]
    w=models[s]
    Q=w[:-1].reshape(8,8)
    train=lookup(a.dt,a.z)
    g1=lookup(v.dt,v.z)
    g2=lookup(v.dt+v.dt2,v.z)
    original=np.diag([i.bit_count()/3 for i in range(8)])
    assert np.isclose(ratio(Q-w[-1]*original,g1,g2,v),ref.loc[s,'fitratio'])
    assert len(v)==ref.loc[s,'n']
    target=a.y.mean()
    for name,q in rules.items():
        # Infinite exposure kills at first entry into a critical state.
        ok=q==0
        t,j,z=train
        lim=np.zeros((len(t),8))
        lim[:,ok]=expm(t[:,None,None]*Q[ok][:,ok]).sum(2)
        ceiling=1-lim[j,z].mean()
        row=dict(species=s,rule=name,ceiling=ceiling,target=target)
        if ceiling>target:
            def error(w):return 1-survival(Q-w*np.diag(q),train).mean()-target
            hi=1.
            while error(hi)<0:hi*=2
            rate=brentq(error,0,hi,xtol=1e-13)
            A=Q-rate*np.diag(q)
            p=1-survival(A,train)
            assert abs(p.mean()-target)<1e-8
            row.update(rate=rate,brier=np.mean((p-a.y)**2),ratio=ratio(A,g1,g2,v))
        rows.append(row)
r=pd.DataFrame(rows)
r['selected']=False
ok=r.dropna(subset=['brier'])
r.loc[ok.groupby('species').brier.idxmin(),'selected']=True
r.to_csv(out/'all_rules.csv',index=False)
summary=ref[['n','t1','obsratio','obsratio_lo','obsratio_hi','fitratio']].join(ok.groupby('species').ratio.agg(['count','min','max'])).join(r[r.selected].set_index('species')[['rule','ratio']])
summary.to_csv(out/'comparison.csv')
print(summary[['n','obsratio','count','min','max','ratio']].round(3).to_string())

