from pathlib import Path
import numpy as np,pandas as pd,json
from scipy.optimize import linprog
from scipy.integrate import quad
D=Path(__file__).resolve().parent
a=pd.read_csv(D/'results.csv');s=pd.read_csv(D/'stages.csv')
assert len(a)==2945 and (a.evo_status=='ok').sum()==1385
# Independent linear programs for all failures and a sample of non-failures.
rng=np.random.default_rng(42);n1=n2=0
for i,r in a.iterrows():
 if r.phase2==0 or rng.random()<.12:
  q=r[['q'+str(j) for j in range(6)]].to_numpy(float)
  with np.errstate(divide='ignore'):
   l=np.log(-np.log1p(-np.maximum(q-.02,0))).clip(-700,700)
   u=np.log(-np.log1p(-np.minimum(q+.02,1))).clip(-700,700)
  E=np.eye(6);ok=False
  for sign in [-1,1]:
   for k in [-1,1]:
    C=np.vstack([sign*np.diff(E,axis=0),k*np.diff(E,2,axis=0)])
    ok |= linprog(np.zeros(6),A_ub=C,b_ub=np.zeros(9),bounds=list(zip(l,u))).success
  assert ok==r.phase2,r.id
  n1+=1
 if r.evo_status=='ok':
  v=s[(s.db==r.db)&(s.id==r.id)];X=np.c_[np.ones(len(v)),v.X];q=v.q.to_numpy()
  with np.errstate(divide='ignore'):
   L=-np.log1p(-np.maximum(0,q-.02));U=-np.log1p(-np.minimum(1,q+.02))
  ub=np.r_[U,-L];m=np.isfinite(ub)
  ans=linprog([0,-1],A_ub=np.vstack([X,-X])[m],b_ub=ub[m],bounds=[(0,None),(0,1/(1+v.X.max()))])
  assert bool(ans.success and ans.x[1]>1.e-10)==bool(r.evo2),r.id
  n2+=1
# Exact optimal effort check for a constant environment: p=2, r+d=1,
# F=D=1, optimal extra risk 1 and effort 1. Fitness integral is 1/2.
for u in np.linspace(.05,3,121):
 x=quad(lambda t:u*np.exp(-(1+u*u)*t),0,np.inf)[0]
 assert x<=.5+1e-10
# Nonconstant discounted opportunity w=(1+t)^(-3). p=2 gives h=1/(1+t).
# Direct verification of Holder equality.
assert abs(quad(lambda t:(1+t)**(-3),0,np.inf)[0]-.5)<1e-10
for k in [-.3,0,.4]:
 for t in [.1,1,4,8]:
  f=lambda x:1/(np.exp(-k*x)/4+(.2*(-np.expm1(-k*x))/k if k else .2*x))
  assert abs((f(t+1e-5)-f(t-1e-5))/2e-5-k*f(t)+.2*f(t)**2)<1e-7
print('LP checks',n1,n2)
(D/'checks.json').write_text(json.dumps(dict(phase_LP=n1,evolution_LP=n2,allocation_examples=122,ode=12)),encoding='utf8')
q=a[['q'+str(i) for i in range(6)]]
a['flat']=(q.max(axis=1)-q.min(axis=1)<=.0400000001)
for k,b in a.groupby('db'):
 print(k,b.flat.sum(),len(b),b[b.evo_status=='ok'].groupby('n_stage').size().head())
 assert not ((b.phase2==0)&b.flat).any()

