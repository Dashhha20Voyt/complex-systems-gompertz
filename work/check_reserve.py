"""Numerical checks for pp. 4–8. Python 3, standard library. Writes convergence.csv next to this file."""
from math import exp,expm1,log,log1p,isclose
from pathlib import Path
import csv
def surv(t,b,d):
    if b==d:return 1/(1+d*t)
    return (d-b)/(d*exp((d-b)*t)-b)
def prob(t,b,d,n,q,m):
    p=q*surv(t,b,d)
    return ((1-(1-p)**n)/(1-(1-q)**n))**m
def hazard(t,b,d,n,q,m):
    s=surv(t,b,d)
    p=q*s
    return m*n*(d-b+b*s)*p*(1-p)**(n-1)/(-expm1(n*log1p(-p)))
for b in [0,.25,1,1.5]:
    for t in [.1,.5,1,2,4,7]:
        eps=1e-5
        z=(b,1,4,.7,2)
        h=-(log(prob(t+eps,*z))-log(prob(t-eps,*z)))/(2*eps)
        assert isclose(h,hazard(t,*z),rel_tol=2e-6,abs_tol=2e-8)
for x,y,P,Q in [(.5,.5,.7031,.7656),(.8,.1,.5845,.4875)]:
    assert round((1-x**4)*(1-y**2),4)==P and round((1-x**3)*(1-y**3),4)==Q
# Check the leading order of the two-block examples against exact hazards.
for u,v,C in [(5,1,1),(4,2,2),(3,3,6)]:
    t=1e-6
    h=sum(r*exp(-t)*(1-exp(-t))**(r-1)/(1-(1-exp(-t))**r) for r in [u,v])
    assert isclose(h,C*t**(v-1),rel_tol=1e-5)
# Exact finite n, rounded integer number of blocks. Sample ages from 0 to 4.
a,b,q=.03,.2,.3
with Path(__file__).with_name('convergence.csv').open('w',newline='') as f:
    w=csv.writer(f)
    w.writerow(['n','rho','max_abs_relative_hazard_error','max_abs_survival_error'])
    for rho in (0,1,1.5):
        prev=1e6
        for n in [25,50,100,250,500,1000,1500]:
            d=b*(1-q)/(n*q)
            m=round(a/b*exp(-n*log1p(-q)))
            e1=e2=0
            for j in range(401):
                t=j/100
                z=exp(n*log1p(-q*surv(t,rho*d,d)))
                S=exp(m*(log1p(-z)-log1p(-exp(n*log1p(-q)))))
                h=hazard(t,rho*d,d,n,q,m)
                e1=max(e1,abs(h/(a*exp(b*t))-1))
                e2=max(e2,abs(S-exp(-a/b*expm1(b*t))))
            w.writerow([n,rho,e1,e2])
            assert e1<prev
            prev=e1
        print(rho,e1,e2)
        assert e1<.02 and e2<.003

