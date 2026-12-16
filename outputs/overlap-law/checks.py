"""Python 3.10+ standard library. Regenerates all derived CSV files.
No data fitting. The root folder must contain observed.csv from Part IV.
"""
import csv,math as m
from pathlib import Path
from itertools import combinations
from collections import Counter
P=Path(__file__).resolve().parent
def put(name,labels,rows):
    with (P/name).open('w',newline='') as f:
        w=csv.writer(f);w.writerow(labels.split());w.writerows(rows)
def data():
    ds=list(csv.DictReader((P/'observed.csv').open()))
    out=[]
    for group in ('men','women','dogs'):
        g={int(z['age']):(float(z['q']),float(z['rounding_half_width'])) for z in ds if z['group']==group}
        def H(i,j=0):
            q,w=g[i];return -m.log1p(-q-j*w)
        x,y,z,a,b=(2,6,10,3,13) if group=='dogs' else (20,50,80,20,80)
        assert 2*y==x+z
        up=H(y,1)**2/(H(x,-1)*H(z,-1))
        lo=H(b,-1)/H(a,1)
        assert up<.64 and lo>2*b/a
        out.append([group,x,y,z,up,(.64/up)**.25,a,b,lo,2*b/a,(lo/(2*b/a))**.5])
        print(out[-1])
    put('bounds.csv','group x y z R_upper factor_positive a b ratio_lower ratio_cap factor_nonpositive',out)
def sub(C):
    for k in range(1,len(C)):yield from combinations(C,k)
def score(cuts,e):
    r=len(cuts[0]);assert all(len(C)==r for C in cuts)
    d=Counter(J for C in cuts for J in sub(C))
    return m.fsum(min(1,sum((d[J]-1)*e**(r-len(J)) for J in sub(C))) for C in cuts)/len(cuts)
def graphs():
    out=[]
    for n in (4,8,16,32):
        e=1/n;p=-m.expm1(-e)
        # r=2, N=n^2. First n cuts share a hub, the rest are disjoint.
        cs=[(0,j+1) if j<n else (2*j+1,2*j+2) for j in range(n*n)]
        B=score(cs,e);assert m.isclose(B,(n-1)/n**2)
        S=(1-p*(1-(1-p)**n))*(1-p*p)**(n*n-n)
        out.append(['one_small_star',n,B,S,m.exp(-1)])
        # n independent stars each with n leaves
        cs=[(i,n+i*n+j) for i in range(n) for j in range(n)]
        B=score(cs,e);assert m.isclose(B,1-e)
        S=(1-p*(1-(1-p)**n))**n
        out.append(['many_stars',n,B,S,m.exp(-1+m.exp(-1))])
        # n^2 independent blocks of n triples with a common pair in each block
        cs=[(2*i,2*i+1,2*n*n+i*n+j) for i in range(n*n) for j in range(n)]
        B=score(cs,e);assert m.isclose(B,min(1,(n-1)*(e+2*e*e)))
        S=(1-p*p*(1-(1-p)**n))**(n*n)
        out.append(['shared_pair',n,B,S,m.exp(-1+m.exp(-1))])
    put('graphs.csv','case n score survival_at_one limit',out)
def star(n,mu):
    # n independent blocks. Each block contains a central channel and n leaves.
    # States 0..n = centre working, j failed leaves, last state = centre down alone.
    # Any other state is absorbing. Failure rate 1/n. Repair rate mu.
    e=1/n;dt=.025;rho=2+n*mu
    u=[1.]+[0.]*(n+1)
    for it in range(161):
        t=it*dt
        h=n*(e*m.fsum(u[1:-1])+u[-1])/m.fsum(u)
        yield t,h,m.fsum(u)**n
        if it==160:break
        v=u;w=m.exp(-rho*dt);u=[w*b for b in v]
        for j in range(1,90):
            y=[0.]*(n+2)
            for k in range(n+1):
                loss=(n-k)*e/rho;repair=k*mu/rho
                y[k]+=v[k]*(1-loss-repair-e/rho)
                if k<n:y[k+1]+=loss*v[k]
                if k:y[k-1]+=repair*v[k]
            y[-1]=v[-1]*(1-(1+mu)/rho)+v[0]*e/rho
            y[0]+=v[-1]*mu/rho
            v=y;w*=rho*dt/j
            for k,z in enumerate(v):u[k]+=w*z
            if j>rho*dt+3 and w<1e-23:break
        else:raise ArithmeticError('increase uniformization truncation')
def V(a,mu,t):
    return m.exp(-mu*t)*(m.expm1((a+mu)*t)/(a+mu) if a+mu else t)
def traj(a,mu,c,dt=.005,steps=800):
    # Integrate W' by fourth-order Runge-Kutta, compare to both barriers.
    def rhs(t,w):
        f=m.exp(a*t);return f*m.exp(-c*V(a,mu,t))-(mu+c*f)*w
    w=0.
    for j in range(steps+1):
        t=j*dt;v=V(a,mu,t);x=c*v;f=m.exp(a*t);p=m.exp(-x)
        h=f*(-m.expm1(-x)/c+w)
        assert w<=v*p+2e-8 and w>=-2e-8
        if a>=0:
            z=min(x,2);g=1+(z-1)*m.exp(-z)
            assert w>=v*p/(1+x)-2e-8 and .8*f*g/c-2e-7<=h<=f*g/c+2e-7
        if mu==0:assert abs(h-f*(1+(x-1)*p)/c)<2e-7
        yield t,h,2*f*v
        k=rhs(t,w);l=rhs(t+dt/2,w+k*dt/2);b=rhs(t+dt/2,w+l*dt/2);d=rhs(t+dt,w+b*dt)
        w+=dt*(k+2*l+2*b+d)/6
def simulate():
    rows=[]
    for mu in (0,1):
        ref=list(traj(0,mu,1))[::5]
        fine=list(traj(0,mu,1,.0025,1600))[::10]
        assert max(abs(x[1]-y[1]) for x,y in zip(ref,fine))<1e-10
        prev=m.inf
        for n in (5,20,80,160):
            err=0
            for (t,h,S),(s,target,ind) in zip(star(n,mu),ref):
                assert m.isclose(t,s,abs_tol=1e-12)
                if not mu:
                    assert abs(S-(1-(-m.expm1(-t/n))*(-m.expm1(-t)))**n)<1e-11
                err=max(err,abs(h-target))
                rows.append([mu,n,t,h,target,ind,S])
            print('mu n max abs error',mu,n,err)
            assert err<prev;prev=err
    put('curves.csv','mu n t finite limit weak_overlap survival',rows)
    for a in (-1,-.5,0,.4):
        for mu in (0,.5,1.5):
            for c in (.1,1,2):list(traj(a,mu,c))
if __name__=='__main__':data();graphs();simulate()

