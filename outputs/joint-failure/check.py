from pathlib import Path
import numpy as np,pandas as pd
from shared import risk
from models import forecast
D=Path(__file__).resolve().parent
r=lambda f:pd.read_csv(D/(f+'.csv'))
s=r('sync');assert len(s)==48*10*3*2
rows=[]
for k,v in s.groupby('remaining'):
    u=v[v.model=='shared']
    for sp,h in u.groupby('species'):
        base=h.step.map(u[u.species!=sp].groupby('step').actual.mean())
        w=v[(v.species==sp)&(v.model=='ind')]
        assert np.array_equal(h.actual.to_numpy(),w.actual.to_numpy())
        rows.append(dict(remaining=k,species=sp,leaves=h.leaf.nunique(),ind=((w.pred-w.actual)**2).mean(),shared=((h.pred-h.actual)**2).mean(),empirical=((base-h.actual)**2).mean()))
pd.DataFrame(rows).to_csv(D/'threshold_scores.csv',index=False)
assert (r('sync_rates').alpha==1).all()
assert r('gate_rates').ok.all()
v=r('systems').pivot(index=['species','group','retention'],columns='mode',values='pred')
assert (v.shared+1e-10>=v.individual).all()
# Multi-step composition against exact unshocked formulas and a finite tree enumeration
# of two-step shared events. All tests are numerical, not a proof of biological fit.
x=np.arange(1.,8);t=np.full_like(x,.25)
for kind,a,b in [('BD',.7,.45),('F',.1,.8)]:
 for n in [1,2,6]:
    assert np.allclose(risk(kind,x,t,n,a,b,0,.4,'shared'),forecast(kind,x,t*n,a,b)[0],atol=1e-11,rtol=0)
    for p in [.1,.5,.9]:
        h=risk(kind,x,t,n,a,b,p,.4,'shared')
        g=risk(kind,x,t,n,a,b,p,.4,'individual')
        assert (h+1e-10>=g).all()
# Direct nonparametric enumeration of the counterexample at a grid of times.
from itertools import product
for z in np.linspace(.01,.99,50):
 for sets,expected in [([1,2,4,7],z*(1-(1-z)**3)),([3,5,6],z**3+3*z*z*(1-z))]:
    alive=0
    for hit in product([0,1],repeat=len(sets)):
        lost=0
        for e,h in zip(sets,hit):
            if h:lost|=e
        if lost!=7:alive+=z**(len(sets)-sum(hit))*(1-z)**sum(hit)
    assert abs(alive-expected)<1e-12
print('All checks passed')

