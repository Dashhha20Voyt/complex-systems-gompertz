"""Numerical checks for the note. Run with Python 3.9+ (standard library).
Writes model_checks.csv alongside the script. No empirical data are used.
"""
from math import exp, log, sqrt, fsum
from pathlib import Path
import csv,random

def finite(n,T=6.,lam=.5,delta=.15,mu=.05,c=4.):
    # Alive probabilities for k functional channels. Uniformize the killed
    # generator Q at M, so p(T)=sum_r Poisson(M*T,r) p(0)(I+Q/M)^r.
    M=n*max(delta,mu)+lam
    a=[(n-k)*mu/M for k in range(n+1)]
    b=[k*delta/M for k in range(n+1)]
    d=[lam*exp(-c*k/n) for k in range(n+1)]
    diag=[1-a[k]-b[k]-d[k]/M for k in range(n+1)]
    # Split into intervals to avoid underflow of exp(-MT).
    steps=1+int(M*T/12);x=M*T/steps
    p=[0.]*n+[1.]
    for _ in range(steps):
        v=p;w=exp(-x);out=[w*z for z in v]
        for j in range(1,100):
            v=[v[k]*diag[k]+(v[k-1]*a[k-1] if k else 0)+(v[k+1]*b[k+1] if k<n else 0) for k in range(n+1)]
            w*=x/j
            for k in range(n+1):out[k]+=w*v[k]
            if j>x and w<1e-18:break
        p=out
    S=fsum(p)
    h=fsum(p[k]*d[k] for k in range(n+1))/S
    Ld=[M*((a[k]*(d[k+1]-d[k]) if k<n else 0)+(b[k]*(d[k-1]-d[k]) if k else 0)) for k in range(n+1)]
    dh=fsum(p[k]*(Ld[k]-(d[k]-h)**2) for k in range(n+1))/S
    f=mu/(mu+delta)+(1-mu/(mu+delta))*exp(-(mu+delta)*T)
    return S,h,lam*exp(-c*f),dh

def check():
    rows=[]
    for n in [1,4,16,64,256,512]:
        S,h,g,dh=finite(n)
        assert 0<S<1 and 0<h<.5
        rows.append((n,S,h,g,abs(h/g-1)))
    for n in [1,4,16,64]:
        S,h,g,dh=finite(n)
        u=1e-4;plus=finite(n,6+u);minus=finite(n,6-u)
        assert abs((plus[1]-minus[1])/(2*u)-dh)<1e-8
        assert abs(-(log(plus[0])-log(minus[0]))/(2*u)-h)<1e-8
    rng=random.Random(741)
    for _ in range(10000):
        a=[rng.random()*6 for _ in range(8)]
        r=[10**rng.uniform(-3,2) for _ in a]
        z=rng.random()*3
        vals=[z+fsum(x*exp(-k*t) for x,k in zip(a,r)) for t in (0,.5,1)]
        L,m,e=vals;D=L-e;M=(L+e)/2-m
        assert m*m<=L*e+1e-10
        assert M+1e-10>=L-D/2-sqrt(L*(L-D))
        eps=M/2
        if D>4*eps:assert L+1e-8>=(D/2+2*eps)**2/(4*eps)
    # Independent quadrature for distributed relaxation rates.
    n=20000;lo=.001;hi=1.;step=log(hi/lo)/n
    for t in [.1,1,5,10,50,100,1000,10000]:
        v=[t*lo*exp((i+.5)*step) for i in range(n)]
        val=step*fsum(u*exp(-u) for u in v)
        assert abs(val-(exp(-lo*t)-exp(-hi*t)))<2e-8
    # Same channels in series vs parallel, theta=2, kappa=1.
    for t in (0,log(2),1,2,10):
        a=2+6*exp(-t);b=8-6*exp(-t)
        assert abs(a+b-10)<1e-13
        assert abs(min(a,b)-(5-abs(6*exp(-t)-3)))<1e-12
    eps=log(1.1);D=log(64)
    L=(D/2+2*eps)**2/(4*eps)
    print('L threshold, lambda/h0:',L,exp(L))
    with Path(__file__).with_name('model_checks.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['N','S_N(6)','h_N(6)','h_limit(6)','relative_error'])
        w.writerows(rows)
    for row in rows:print(row)
if __name__=='__main__':check()

