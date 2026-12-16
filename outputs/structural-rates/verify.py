import numpy as np,pandas as pd
from scipy.linalg import expm
from scipy.integrate import quad
from pathlib import Path
from models import *
D=Path(__file__).resolve().parent
read=lambda n:pd.read_csv(D/(n+'.csv'))
# Exact comparison with a large finite generator far from its truncation boundary.
checks=[]
for b,d in [(.5,.5),(.2,.8),(.8,.3)]:
    Q=np.zeros((160,160))
    for j in range(1,159):Q[j,j+1]=j*b;Q[j,j-1]=j*d;Q[j,j]=-j*(b+d)
    P=expm(Q*.7)
    for n in [1,2,7]:
        y=np.arange(1,40);x=np.full_like(y,n);t=np.full(len(y),.7)
        err=max(abs(P[n,0]-forecast('BD',n,.7,b,d)[0]),max(abs(P[n,y]-np.exp(kernel(x,y)(t,b,d)))))
        assert err<1e-10
        checks.append(['BD matrix',b,d,n,err])
for r in [-.5,0,.4]:
    for x in [.2,1,7]:
        prob,mean=forecast('F',x,1,r,.8)
        f=lambda y:np.exp(logdensity(x,y,1,r,.8))
        err=max(abs(quad(f,0,np.inf)[0]+prob-1),abs(quad(lambda y:y*f(y),0,np.inf)[0]-(1-prob)*mean))
        assert err<1e-8
        checks.append(['Feller mass and mean',r,.8,x,err])
# Recovery under known models without using zeros in likelihood.
rng=np.random.default_rng(116)
for kind in ['BD','F']:
    x=rng.integers(1,7,50000);t=np.ones(len(x))
    if kind=='BD':
        a,b=.65,.8;p,q=discrete(1,a,b)
        k=rng.binomial(x,1-p);y=k.copy();u=k>0
        y[u]+=rng.negative_binomial(k[u],1-q)
    else:
        a,b=-.15,.72;L,m=continuous(x,t,a,b);y=rng.gamma(rng.poisson(L),m)
    u=y>0;est=fit(kind,x[u],y[u],t[u])
    err=max(abs(est['a']-a),abs(est['b']-b))
    assert err<.04
    checks.append([kind+' simulation',a,b,len(x),err])
pd.DataFrame(checks,columns=['test','a','b','n','max_error']).to_csv(D/'checks.csv',index=False)
s=read('scores');g=read('groups');trees=s[s.model=='crown'];assert len(trees)==16 and trees.n.sum()==45365 and trees.dead.sum()==8931
assert (trees.all_pred<trees.min_risk).all()
assert read('bounds').monotone_bound.max()<1e-12
assert (read('rates').converged&~read('rates').boundary).all()
assert (read('sensitivity_rates').converged&~read('sensitivity_rates').boundary).all()
v=read('architecture_rates').pivot(index='block',columns='model',values='loglik')
assert (v.power>v.constant).all()
print('Numerical and table checks passed',checks[-2:])

