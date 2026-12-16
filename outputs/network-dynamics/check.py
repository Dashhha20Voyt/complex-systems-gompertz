"""Numerical checks of the conditional model, not biological estimates."""
import numpy as np,pandas as pd,hashlib
from pathlib import Path
from scipy.integrate import solve_ivp,quad
from scipy.linalg import expm
from scipy.optimize import linprog
D=Path(__file__).resolve().parent
assert hashlib.sha256((D/'Allocation.lean').read_bytes()).hexdigest() in (D/'lean-check.txt').read_text()
assert 'Exit 0' in (D/'lean-check.txt').read_text()
k=.04
nu=.2
d=.5
q=2
h0=nu*(d/2)**q
ts=np.log(2/d)/k
def cap(t,mixed):
    slow,fast=np.exp(-k*t),np.exp(k*t)
    return slow+fast if mixed else 2*slow
def hazard(t,mixed):return nu*min(1,(d/cap(t,mixed))**q)
def cumulative(t,mixed):
    if mixed:return h0*np.tanh(k*t)/k
    return h0*np.expm1(2*k*min(ts,t))/(2*k)+nu*max(0,t-ts)
rows=[]
for t in np.linspace(0,50,201):
    for mixed in (False,True):
        a,b=np.exp(-k*t),np.exp(k*t)
        limits=[a,b,a,b] if mixed else [a,a,b,b]
        if t%2==0:
            sol=linprog([-1,-1,0,0],A_eq=[[1,1,-1,-1]],b_eq=[0],bounds=[(0,v) for v in limits])
            assert sol.success and np.isclose(-sol.fun,cap(t,mixed))
        H=quad(hazard,0,t,args=(mixed,),points=[ts] if ts<t else [])[0]
        assert abs(H-cumulative(t,mixed))<1e-10
        rows.append(dict(t=t,mixed=mixed,A=cap(t,mixed),h=hazard(t,mixed),S=np.exp(-H)))
g=pd.DataFrame(rows)
g.to_csv(D/'wiring.csv',index=False)
# Compare exact state evolution against the scalar Riccati equation
# and test the resource allocation boundary on random positive states.
rng=np.random.default_rng(1909)
err=0.
for _ in range(500):
    u,v,c=rng.uniform(.001,.12,3)
    a,d0=rng.uniform(-.08,.08,2)
    p=rng.random()
    r=rng.uniform(.01,.95)
    crit=(c/r+d0-a)/(v+u*r)
    M=np.array([[a,u*p],[c,d0-v*p]])
    X,Y=expm(10*M)@np.array([1.,r])
    f=lambda t,z:c+(d0-a-v*p)*z-u*p*z*z
    assert np.sign(f(0,r))==np.sign(crit-p)
    pred=solve_ivp(f,[0,10],[r],rtol=1e-11,atol=1e-13).y[0,-1]
    err=max(err,abs(pred-Y/X)/(Y/X))
assert err<1e-9
# Exact shifted Weibull before saturation in a feed-forward chain.
t=np.arange(21.)
M=np.array([[.01,0],[.02,.01]])
ratio=np.array([(lambda z:z[1]/z[0])(expm(x*M)@[1,.25]) for x in t])
assert np.allclose(ratio,.25+.02*t)
# A single strongly connected renewal block converges to a shared rate.
M=np.array([[-.03,.05],[.015,.01]])
vals,V=np.linalg.eig(M)
v=V[:,np.argmax(vals)]
x=expm(300*M)@[1,.25]
assert abs(x[1]/x[0]-v[1]/v[0])<1e-7
print('Maximum relative discrepancy',err)
print('Saturation age',ts)
print(g[g.t.isin([0,20,40])].to_string(index=False))
from scipy.sparse.csgraph import shortest_path
for _ in range(100):
    n=int(rng.integers(3,10))
    mask=rng.random((n,n))<.32
    np.fill_diagonal(mask,False)
    mask[np.arange(n-1),np.arange(1,n)]=True
    i,j=np.where(mask)
    costs=rng.uniform(.02,2,len(i))
    graph=np.zeros((n,n))
    graph[i,j]=costs
    incidence=np.eye(n)[:,i]-np.eye(n)[:,j]
    target=rng.uniform(1,5)
    rhs=np.zeros(n)
    rhs[0],rhs[-1]=target,-target
    sol=linprog(costs,A_eq=incidence,b_eq=rhs,bounds=(0,None))
    assert sol.success and np.isclose(sol.fun,target*shortest_path(graph)[0,-1])
assert np.isclose(1.5+1.5*np.exp(-.1*10*np.log(3)),2)
print('100 flow budget checks passed')

