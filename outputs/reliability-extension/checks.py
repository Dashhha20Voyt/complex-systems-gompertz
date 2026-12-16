"""Python 3.9+, standard library. Recompute the illustrative examples and write curves.csv."""
from math import exp,expm1,log,fsum
from pathlib import Path
import csv
p=.9
a,b,r=1.,.1,.35
lam=10.
n0=125
m=28
def B(q):return a*(q**-1-1)+b*(q**-2-1)+r*(q-1)
beta=B(p);T=log(64)/beta;g0=lam*p**n0
def I(k,t):return expm1(k*t)/k if k else t
u=.45
tail=exp(-u*(n0-m)+T*(a/p*expm1(u)+b/p**2*expm1(2*u)))
lower=1-tail-g0*I(B(p*p)-beta,T)
upper=1/(1-g0*I(beta,T))
def fail(n,mode):
    if mode=='fixed':return p**n
    if mode=='mixed':return (1-.8**(n+1))/(.2*(n+1))
    raise ValueError(mode)
def curve(mode,cap=300,steps=96,extra=1.5,gate=0.,scale=1.):
    # Uniformization of the killed birth and death chain.
    # Joint loss removes min(2,n), including at n=1.
    # A nonfatal test leaves no persistent damage.
    rate=[lam*scale*(gate+(1-gate)*fail(n,mode)) for n in range(cap+1)]
    up=[(r+extra*(n<=m))*(n<cap) for n in range(cap+1)]
    R=lam*scale+a+b+r+extra
    diag=[1-(a+b+up[n]+rate[n])/R for n in range(cap+1)]
    y=[float(n==n0) for n in range(cap+1)]
    dt=T/steps
    out=[]
    for j in range(steps+1):
        S=fsum(y);h=fsum(v*w for v,w in zip(y,rate))/S
        out.append((j*dt,S,h))
        if j==steps:break
        v=y;w=exp(-R*dt);yn=[w*z for z in v]
        for k in range(1,180):
            z=[diag[i]*v[i] for i in range(cap+1)]
            for i in range(cap+1):
                z[max(0,i-1)]+=a*v[i]/R
                z[max(0,i-2)]+=b*v[i]/R
                if i<cap:z[i+1]+=up[i]*v[i]/R
            v=z;w*=R*dt/k
            yn=[x+w*t for x,t in zip(yn,v)]
            if k>R*dt and w<1e-21:break
        y=yn
    return out
def run():
    fixed=curve('fixed');mix=curve('mixed')
    # A shared gate at each shock gives an independent background rate and thinned tests.
    gate=.001
    g=curve('fixed',gate=gate)
    thinned=curve('fixed',scale=1-gate)
    big=curve('fixed',cap=365)
    stronger=curve('fixed',extra=3.)
    rows=[]
    for f,z,x,y,large,strong in zip(fixed,mix,g,thinned,big,stronger):
        t,S,h=f;ref=g0*exp(beta*t)
        assert lower<=h/ref<=upper
        assert abs(x[2]-lam*gate-y[2])<2e-10
        assert abs(x[1]-exp(-lam*gate*t)*y[1])<2e-10
        assert abs(large[2]/h-1)<1e-10
        assert strong[1]+1e-12>=S
        rows.append((t,S,h,ref,h/ref,z[1],z[2],x[2]))
    with Path(__file__).with_name('curves.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['t','S_fixed','h_fixed','g','h_over_g','S_mixed','h_mixed','h_shared_gate'])
        w.writerows(rows)
    print('beta, T, g0',beta,T,g0)
    print('boundary bound, lower, upper',tail,lower,upper)
    print('at start',rows[0]);print('at end',rows[-1])
    print('max grid relative discrepancy',max(abs(z[4]-1) for z in rows))
    # To hit truncation from any n<=m+1 or initial n0, at least cap-n0
    # ordinary births must occur. Poisson Chernoff bound.
    k=300-n0;v=r*T
    print('cap event upper bound',exp(k-v-k*log(k/v)))
    for n in [10,100,1000,10000]:
        p1=fail(n+1,'mixed')/fail(n,'mixed')
        assert abs(1-p1)<2/(n+1)
    # Page 9. Derivative wrt switching rate, checked against exact survival
    # for direct switching at rate eps and an Erlang(2,4) state after switching.
    def surv(t,eps):
        x=3-eps
        val=-expm1(-x*t)/x+4*(1-exp(-x*t)*(1+x*t))/x**2
        return exp(-(1+eps)*t)*(1+eps*val)
    for t,sign in [(.1,1),(1.,-1)]:
        numerical=(surv(t,1e-6)-surv(t,0))/1e-6
        exact=exp(-t)*((1-exp(-3*t))/3+4*(1-exp(-3*t)*(1+3*t))/9-t)
        assert abs(numerical-exact)<1e-6 and sign*exact>0
    # Page 10. Compare W_i/W_N with a separate tridiagonal solve by elimination.
    for c in [.5,1,1.5,3]:
        for N in [5,30,120]:
            weights=[1.];ratios=[];prev=0.;inc=0.
            for n in range(N):
                birth=1+c/(n+1);loss=float(n>0);death=.3*.8**n
                prev=birth/(birth+loss+death-loss*prev)
                ratios.append(prev)
                inc=(loss*inc+death*weights[-1])/birth
                weights.append(weights[-1]+inc)
            prob=1.
            for n in reversed(range(N)):
                prob*=ratios[n]
                assert abs(prob-weights[n]/weights[-1])<1e-11
    # Identical individual failure rates, joint death versus two independent failures.
    for t in [.001,.1,1,2]:
        single=exp(-t);S=2*single-single**2
        assert S>single
        assert abs((2*single-2*single**2)/S-2*(1-single)/(2-single))<1e-14
if __name__=='__main__':run()

