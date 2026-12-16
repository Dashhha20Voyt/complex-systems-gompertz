from model import *
from pathlib import Path
import pandas as pd,sys
from scipy.stats import hypergeom
from scipy.optimize._numdiff import approx_derivative
D=Path(__file__).resolve().parent
cache=Path(sys.argv[1])
p=pd.read_csv(cache/'plant.csv')
p=p[(p.Month==1)&(p.Individual!=90)].set_index('Individual')
a=pd.read_csv(cache/'pred.csv',low_memory=False)
a=a[a.species=='Plantago lanceolata'].copy()
a.index=a.id.str.split('/').str[-1].astype(int)
a=a.join(p[['Block','Competition Treatment']])
assert len(a)==57 and a.Block.notna().all()
a.groupby(['z','age']).y.agg(['size','sum']).to_csv(D/'plant_groups.csv')
rows=[]
for cols in [['z'],['z','Competition Treatment'],['z','Competition Treatment','Block']]:
    dist=np.ones(1)
    pairs=0
    for _,g in a.groupby(cols):
        n=len(g);old=int(g.age.sum());d=int(g.y.sum())
        dist=np.convolve(dist,hypergeom.pmf(np.arange(d+1),n,old,d))
        if old and old<n:pairs+=n
    obs=int((a.age*a.y).sum())
    assert np.isclose(dist.sum(),1)
    mean=np.dot(dist,np.arange(len(dist)))
    rows.append(dict(strata='+'.join(cols),overlap=pairs,old_deaths=obs,expected=mean,
                     two_sided=dist[np.abs(np.arange(len(dist))-mean)>=abs(obs-mean)-1e-10].sum()))
pd.DataFrame(rows).to_csv(D/'plant_test.csv',index=False)
# Numerical checks independent of fitted outcomes.
x=np.linspace(.05,.45,13)
t=np.array([.01,.5,1.3,9.])
n=np.random.default_rng(42).random((4,8,8));n/=n.sum()
Q=build(x)[0]
def direct(v):
    return -np.sum(n*np.log(expm(t[:,None,None]*build(v)[0])))
err=max(abs(approx_derivative(direct,x).ravel()-objective(x,t,n)[1]))
assert err<1e-6
assert np.allclose(expm(Q).sum(1),1)
assert np.allclose(predict(Q,0,1,np.arange(8),np.ones(8)),0)
assert np.allclose(predict(np.zeros((8,8)),.3,2,np.arange(8),np.ones(8)),1-np.exp(-.3*demand(2)))
assert np.allclose(exposure(np.zeros((8,8)),np.arange(8),np.ones(8)),demand(1))
assert pd.read_csv(D/'calibration.csv').query("model=='full'").error.abs().max()<1e-10
print(rows,err)

