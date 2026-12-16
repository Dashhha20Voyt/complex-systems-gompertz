"""Finite state graph. Vertex 0 is healthy. Vertex n-1 means death.
Each tuple is (source, target, coefficient, nonnegative power).
Examples use a fixed unit of time and dimensionless input y.
"""
import numpy as np
from scipy.integrate import solve_ivp
from heapq import heappop,heappush
from pathlib import Path
import math,csv
def leading(n,edges,beta):
    edges=list(edges)
    if n<2 or any(i==j or not(0<=i<n-1 and 0<=j<n) or c<=0 or p<0 or (i==0 and p==0) for i,j,c,p in edges):raise ValueError('invalid edge')
    dist=np.full(n,np.inf);dist[0]=0;heap=[(0.,0)]
    while heap:
        val,i=heappop(heap)
        if val>dist[i]:continue
        for a,b,c,p in edges:
            if a==i and val+p<dist[b]:
                dist[b]=val+p;heappush(heap,(dist[b],b))
    if not np.all(np.isfinite(dist)):raise ValueError('remove unreachable states')
    # The zero-power chain must leave every damaged class for health or death.
    good={0,n-1}
    for _ in range(n):
        good.update(i for i,j,c,p in edges if p==0 and j in good)
    if len(good)<n:raise ValueError('persistent damage class')
    A=np.zeros((n-1,n-1));exit=np.zeros(n-1)
    for i,j,c,p in edges:
        if p==0:A[i,i]-=c
        if not math.isclose(dist[i]+p,dist[j],rel_tol=1e-12,abs_tol=1e-14):continue
        if j==n-1:exit[i]+=c
        elif j>0:A[j,i]+=c
    A-=np.diag(beta*dist[:-1]);B=A[1:,1:]
    if B.size and np.linalg.eigvals(B).real.max()>=0:raise ValueError('unstable rescaling')
    z=np.r_[1.,np.linalg.solve(-B,A[1:,0])]
    assert np.all(z>0) and z@exit>0
    return float(dist[-1]),float(z@exit),z
def pair(r=1,c=0,s=0):
    return [(0,1,2.,1.),(1,2,1.,1.)]+([(1,0,r,0.)] if r else [])+([(1,2,c,0.)] if c else [])+([(0,2,s,1.),(1,2,s,1.)] if s else [])
models={'separate':(3,pair()),'cascade':(3,pair(c=.3)),'common':(3,pair(s=.2)),
        'cycle':(4,[(0,1,1,1),(1,0,.4,0),(1,2,.7,0),(2,1,.6,0),(2,0,.3,0),(2,3,.5,1),(1,3,.8,1)]),
        'fraction':(4,[(0,1,1,1),(1,0,.6,0),(1,2,1,.5),(2,1,.3,0),(2,3,1,1),(0,3,.7,3)]),
        'three':(4,[(0,1,3,1),(1,0,1,0),(1,2,2,1),(2,1,2,0),(2,3,1,1)])}
def exact(n,edges,y,t):
    # Unconditional live probabilities. No shortest path approximation.
    def rhs(s,u):
        h=y(s);v=np.zeros(n-1)
        for i,j,c,p in edges:
            q=c*h**p*u[i];v[i]-=q
            if j<n-1:v[j]+=q
        return v
    sol=solve_ivp(rhs,[0,t],np.r_[1.,np.zeros(n-2)],rtol=3e-11,atol=2e-22,method='DOP853')
    assert sol.success
    u=sol.y[:,-1];S=u.sum()
    return sum(c*y(t)**p*u[i] for i,j,c,p in edges if j==n-1)/S,S
def test():
    out=[]
    for regime,b in [('constant',0),('linear',0),('exponential',.25)]:
        for name,(n,edges) in models.items():
            power,K,z=leading(n,edges,b)
            if name=='separate':assert power==2 and np.isclose(K,2/(1+b))
            if name=='cascade':assert power==1 and np.isclose(K,.6/(1.3+b))
            if name=='common':assert power==1 and np.isclose(K,.2)
            if name=='three':assert power==3 and np.isclose(K,3/(1+b)**2)
            for T in (20,80,320):
                end=.1/T
                f={'constant':lambda t:end,'linear':lambda t:end*(1+t)/(1+T),'exponential':lambda t:end*math.exp(b*(t-T))}[regime]
                mu,S=exact(n,edges,f,T);pred=K*end**power
                out.append(dict(regime=regime,graph=name,time=T,y=end,power=power,K=K,exact=mu,leading=pred,relative_error=abs(mu/pred-1)))
    try:leading(3,pair(0),0)
    except ValueError:pass
    else:raise AssertionError
    for t in (1,5,50):
        h,S=exact(3,pair(0),lambda _:0.03,t)
        v=np.exp(-.03*t)
        assert np.isclose(S,2*v-v*v) and np.isclose(h,.06*(1-v)/(2-v))
    with (Path(__file__).parent/'checks.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=out[0]);w.writeheader();w.writerows(out)
    for T in (20,80,320):print(T,max(x['relative_error'] for x in out if x['time']==T))
if __name__=='__main__':test()
