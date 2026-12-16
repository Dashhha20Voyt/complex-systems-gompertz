"""Synthetic tests only. All rates are per unit of model time."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
O=Path(__file__).resolve().parent
graphs={
 'path':[(0,1),(1,2),(2,3),(3,4),(4,5)],
 'fork':[(0,1),(0,2),(0,3),(1,4),(1,5)],
 'star':[(0,i) for i in range(1,6)]}
def matrix(edges):
    B=np.zeros((6,6))
    for i,j in edges:B[i,j]=B[j,i]=1.
    return B
def logistic(z,l,b,t):
    if abs(l)<1e-12:return z/(1+b*z*t)
    return z*np.exp(l*t)/(1+b*z*np.expm1(l*t)/l)
def main():
    rows=[];log=[]
    rng=np.random.default_rng(20261209)
    for k,edges in graphs.items():
        B=matrix(edges)
        eig,V=np.linalg.eigh(B)
        l=eig[-1]-2;v=np.abs(V[:,-1]);v/=v.max()
        reference=dict(path=2*np.cos(np.pi/7)-2,fork=0,star=np.sqrt(5)-2)[k]
        assert abs(l-reference)<1e-12
        if abs(l)<1e-12:l=0.
        x0=np.full(6,.05)
        def fun(t,y):
            x=y[:6];R=50*x.sum()
            return np.r_[(1-x)*(B@x)-2*x,min(1,R**(-2))]
        def solve(T,initial=x0):
            return solve_ivp(fun,[0,T],np.r_[initial,0],rtol=3e-11,atol=2e-14,
                             method='DOP853',dense_output=True).sol
        sol=solve(14)
        t=np.linspace(0,14,1401);Y=sol(t);X=Y[:6];R=50*X.sum(axis=0)
        h=np.minimum(1,R**(-2));S=np.exp(-Y[-1])
        lo=logistic(min(x0/v),l,max(B@v),t)
        hi=logistic(max(x0/v),l,min(B@v),t)
        assert np.all(X>=v[:,None]*lo-1e-9) and np.all(X<=v[:,None]*hi+1e-9)
        assert abs(fun(0,Y[:,0])[:6].sum()+.125)<1e-12
        if k=='star':
            assert np.max(abs(solve(200)(200)[:6]-np.r_[1/7,[1/15]*5]))<1e-9
            turn=brentq(lambda z:fun(z,sol(z))[:6].sum(),0,4)
            log.append(f'star minimum R at {turn:.7f}, R={50*sol(turn)[:6].sum():.7f}')
        if k=='fork':
            w=v/(v@v);c=w@(v*(B@v))
            assert np.max(abs(3000*solve(3000)(3000)[:6]-v/c))<.003
            log.append(f'critical c={c:.8f} with max v=1')
        if k=='path':
            cap=brentq(lambda z:50*sol(z)[:6].sum()-1,0,14)
            log.append(f'path saturation time={cap:.7f}')
            seg=(t>=4)&(t<=9)
            log.append(f'path max relative error vs h(4) exp(-2 lambda (t-4)), t in [4,9]: {max(abs(h[seg]/(h[400]*np.exp(-2*l*(t[seg]-4)))-1)):.7f}')
        # Independent simulation of raw marked Poisson events. No use of integrated hazard.
        n=100000;T=8
        events=rng.poisson(T,n)
        ids=np.repeat(np.arange(n),events)
        times=rng.uniform(0,T,len(ids))
        Z=1+rng.pareto(2,len(ids))
        fatal=Z>50*sol(times)[:6].sum(axis=0)
        observed=1-np.unique(ids[fatal]).size/n
        theory=S[800]
        assert abs(observed-theory)<5*np.sqrt(theory*(1-theory)/n)
        log.append(f'{k} lambda={l:.9f} R8={R[800]:.7f} h8={h[800]:.8f} S8={theory:.7f} simulated={observed:.7f}')
        rows.append(pd.DataFrame(dict(graph=k,t=t,R=R,h=h,S=S,Rlo=50*v.sum()*lo,Rhi=50*v.sum()*hi)))
    # Exact scalar solutions with proportional potential and demand.
    for b in [1.5,2.,2.5]:
        T=np.linspace(0,12,241)
        x=solve_ivp(lambda t,y:(1-y)*b*y-2*y,[0,12],[.2],t_eval=T,rtol=1e-11,atol=1e-14).y[0]
        assert max(abs(x-logistic(.2,b-2,b,T)))<1e-10
    # Same aggregate capacity, different active bottlenecks at a tie.
    slopes=np.array([.3,-.2]);assert abs((min(2+1e-6*slopes)-2)/1e-6+.2)<1e-8
    # A single independent source restores all three strongly connected graphs.
    for edges in graphs.values():
        B=matrix(edges)
        s=np.array([.03,0,0,0,0,0])
        def rhs(t,x):return (1-x)*(B@x+s)-2*x
        limits=[solve_ivp(rhs,[0,250],x,rtol=1e-10,atol=1e-13,method='DOP853').y[:,-1]
                for x in (np.zeros(6),np.ones(6))]
        assert np.min(limits)>0 and max(abs(limits[0]-limits[1]))<1e-8
    # Two parallel units, each fails at 1, repaired at 3 while one unit works.
    from scipy.linalg import expm
    G=np.array([[-2.,2.],[3.,-3.]])
    r=np.array([0.,1.]);Q=G-np.diag(r)
    def pi(t):
        p=expm(t*Q)[0];return p/p.sum()
    def hazard(t):return pi(t)@r
    assert abs(hazard(1e-6)/(2e-6)-1)<1e-5
    for t0 in [.05,.4,1.]:
        hprime=(hazard(t0+1e-6)-hazard(t0-1e-6))/2e-6
        assert abs(hprime-(pi(t0)@(G@r-r**2)+hazard(t0)**2))<1e-8
    log.append('Independent renewal and two-unit absorption checks passed.')
    pd.concat(rows).to_csv(O/'curves.csv',index=False)
    s='Synthetic checks passed. 100000 paths per graph. Seed 20261209.\n'+'\n'.join(log)
    (O/'checks.txt').write_text(s,encoding='utf8')
    print(s)
if __name__=='__main__':main()

