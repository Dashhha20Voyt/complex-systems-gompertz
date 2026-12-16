"""Deterministic numerical cross-checks, no organism data."""
from pathlib import Path
import numpy as np
from itertools import product,combinations
from scipy.linalg import expm
from scipy.optimize import linprog
import json
rng=np.random.default_rng(41372)
stats={}
for trial in range(120):
 n=2+trial%5
 a=rng.dirichlet(np.ones(n));q=rng.uniform(0,.35,(n,n));np.fill_diagonal(q,0)
 d=rng.uniform(.005,.45,n);q-=np.diag(q.sum(1));A=q-np.diag(d)
 t=rng.uniform(.01,2)
 P=expm(A*t);p=a@P;S=p.sum();pi=p/S;mu=pi@d
 dot=p@A/S+pi*mu
 r=(pi@q-dot)/pi;g=-min(r)
 assert np.allclose(r,d-mu) and np.isclose(g+min(d),mu)
 c=.13
 p2=a@expm((q-np.diag(r+g+c))*t)
 assert np.allclose(p2/p2.sum(),pi) and np.isclose(pi@(r+g+c),g+c)
 R=(a*P.sum(1)/S)/a
 assert np.isclose(-np.log(S),np.log(max(R))-np.log(max(P.sum(1))))
 # Enclose joint live probabilities with comparison matrices.
 off=q.copy();np.fill_diagonal(off,0);rates=off.sum(1)
 lo=np.diag(-1.3*(rates+d))+.7*off;hi=np.diag(-.7*(rates+d))+1.3*off
 pl=a@expm(lo*t);pu=a@expm(hi*t)
 assert (pl<=p+1e-12).all() and (pu>=p-1e-12).all()
 assert pl@(.7*d)/pu.sum()<=mu<=pu@(1.3*d)/pl.sum()
stats['balance_bayes_and_forward']=120
# Test four-age criterion against all vertices and compare existence to LP.
counts=[0,0,0]
for it in range(100):
 n=5;x=np.sort(rng.uniform(0,4,n));x=np.log(1+x) if it%2 else x
 l=rng.uniform(-.25,.25,n)+rng.uniform(-1,1)*x
 u=l+rng.uniform(0,.5,n);tau=rng.uniform(.01,.5);bb=(-.65,.85)
 left=[(np.zeros(n),bb[0])];right=[(np.zeros(n),bb[1])]
 for i,j in combinations(range(n),2):
  v=(np.eye(n)[j]-np.eye(n)[i])/(x[j]-x[i]);w=2*tau/(x[j]-x[i])
  left.append((v,-w));right.append((v,w))
 mx=lambda v: np.maximum(v*l,v*u).sum()
 guaranteed=all(mx(v-z)+w-b<=1e-10 for v,w in left for z,b in right)
 possible=max(w-mx(-v) for v,w in left)<=min(w+mx(v) for v,w in right)+1e-10
 X=np.c_[np.ones(n),x];constraints=np.vstack((X,-X))
 def feasible(low,high):
  ans=linprog([0,0],A_ub=constraints,b_ub=np.r_[high+tau,-low+tau],bounds=[(None,None),bb],method='highs')
  assert ans.status in (0,2)
  return ans.success
 assert possible==feasible(l,u)
 vertices=[feasible(np.asarray(y),np.asarray(y)) for y in product(*zip(l,u))]
 assert guaranteed==all(vertices)
 counts[2 if guaranteed else 1 if possible else 0]+=1
assert min(counts)>0
stats['five_age_cases_excluded_possible_only_guaranteed']=counts
stats['lp_checks']=3300
for rho in [0,.10,.1025,.11,.4]:
 t=np.linspace(1,4,601);g=.01*2**(t-1)
 pi=.5*np.exp((g-.01)/np.log(2));assert (pi<1).all()
 w=np.log1p(rho);c=g*np.expm1(w*np.sin(np.pi*(t-1)/2)**2)
 assert np.allclose(pi*c+(1-pi)*(c+g/(1-pi)),g+c)
 y=np.log(g+c);X=np.c_[np.ones(t.size),t];ones=np.ones(t.size)
 err=linprog([0,0,1],A_ub=np.vstack((np.c_[X,-ones],np.c_[-X,-ones])),b_ub=np.r_[y,-y],bounds=[(None,None),(0,None),(0,None)]).fun
 assert abs(err-w/2)<1e-8
 assert (err<=np.log(1.05)+1e-9)==(rho<=.1025)
stats['example_curves']=5
stats['power_lower_factor_at_10_percent']=float(2**.25/np.sqrt(1.1))
assert 2**.25/1.05>1.05
Path(__file__).with_name('identification_checks.json').write_text(json.dumps(stats,indent=2),encoding='utf8')
print(stats)

