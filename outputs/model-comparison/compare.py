"""Numerical checks and figures for the mathematical comparison. No fitted species data."""
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp,quad
from scipy.optimize import brentq
from scipy.special import comb
from scipy.stats import invgauss
from scipy.linalg import expm
from scipy.sparse import diags
import json,csv
out=Path(__file__).resolve().parent
L=1.;B=.6;K=.2;D=.04
def frozen(t,eta,n=64):
    # Integrate the triangular domain 0 <= u <= z <= L.
    x,w=np.polynomial.legendre.leggauss(n);x=(x+1)/2;w=w/2
    z=L*x[:,None];u=z*x[None,:];d=z-u
    logw=(B*d-B*K*np.log((K+z)/(K+u))-eta*t*d)/D
    weights=np.exp(logw)*w[:,None]*w[None,:]*L*z
    total=weights.sum();m=(d*weights).sum()/total
    return D/total,eta*m/D,-(eta/D)**2*((d-m)**2*weights).sum()/total
def sr(eta,n):
    h=L/n;z=h*np.arange(1,n);sink=2*D/h**2
    def A(t):
        f=eta*t-B*z/(K+z)
        up=D/h**2+f/(2*h);dn=D/h**2-f/(2*h)
        assert np.min(up)>0 and np.min(dn)>0
        return diags((up,-np.r_[up,sink]-np.r_[0,dn],dn),(-1,0,1),format='csc')
    A0=A(0);A1=A(1)-A0
    def stop(t,p):return p.sum()-.04
    stop.terminal=True
    v=solve_ivp(lambda t,p:(A0+t*A1)@p,(0,500),np.r_[1.,np.zeros(n-1)],method='BDF',jac=lambda t,p:A0+t*A1,
                rtol=2.e-10,atol=2.e-14,dense_output=True,events=stop)
    assert v.success and v.t_events[0].size
    A(v.t[-1])
    ages=[brentq(lambda t:v.sol(t).sum()-s,0,v.t[-1]) for s in [.9,.5,.1]]
    t=np.linspace(ages[0],ages[2],301);p=v.sol(t);S=p.sum(axis=0);rate=p[-1]*sink/S
    assert np.all(rate>0) and np.all(np.diff(S)<0)
    return t,S,rate,ages
def summarize(eta):
    runs=[sr(eta,n) for n in (80,160,320)]
    t,S,h,ages=runs[-1]
    f=np.array([frozen(x,eta) for x in t]);k=f[:,0]
    assert np.max(abs(k[::30]/[frozen(x,eta,96)[0] for x in t[::30]]-1))<1.e-10
    i=len(t)//2;step=.001
    assert abs((np.log(frozen(t[i]+step,eta)[0])-np.log(frozen(t[i]-step,eta)[0]))/(2*step)-f[i,1])<1.e-8
    assert (f[:,2]<0).all()
    def line(v):return np.exp(np.linspace(np.log(v[0]),np.log(v[-1]),len(v)))
    def diff(a,b):return float(np.max(abs(a/b-1)))
    # grid comparison at equal fractions of each grid's own t90 to t10 interval
    stats=dict(eta=eta,t90=ages[0],t50=ages[1],t10=ages[2],grid80_160=diff(runs[0][2],runs[1][2]),
        grid160_320=diff(runs[1][2],h),age160_320=diff(np.array(runs[1][3]),np.array(ages)),
        frozen_vs_true=diff(k,h),gompertz_vs_true=diff(line(h),h),secant_slope=np.log(h[-1]/h[0])/(t[-1]-t[0]),
        frozen_slope_start=f[0,1],frozen_slope_end=f[-1,1])
    return stats,np.column_stack([t,S,h,k,line(h),f[:,1]]).tolist()
def other():
    errs={}
    # Conditional binomial block, compare the pure-death Markov chain.
    n=5;p=.72;r=.09
    G=np.diag(-r*np.arange(1,n+1))+np.diag(r*np.arange(2,n+1),-1)
    j=np.arange(1,n+1);alpha=comb(n,j)*p**j*(1-p)**(n-j)/(1-(1-p)**n)
    e=[]
    for t in np.linspace(0,35,29):
        u=alpha@expm(G*t);z=p*np.exp(-r*t)
        e.extend([abs(u.sum()-(1-(1-z)**n)/(1-(1-p)**n)),abs(r*u[0]/u.sum()-n*r*z*(1-z)**(n-1)/(1-(1-z)**n))])
    errs['binomial_vs_chain_absolute']=max(e)
    # Exact survival for logistics and for the exponential challenge tail.
    a=.17;x=.003;c=.4
    errs['logistic_integral_absolute']=max(abs(quad(lambda s:c*x*np.exp(a*s)/(1-x+x*np.exp(a*s)),0,t)[0]-c/a*np.log(1+x*np.expm1(a*t))) for t in [1,10,30,60])
    errs['challenge_integral_absolute']=max(abs(quad(lambda s:2*np.exp(-5+.08*s),0,t)[0]-2*np.exp(-5)*np.expm1(.08*t)/.08) for t in [1,10,35])
    # Drift-diffusion, variance 2 D t. Compare density with the inverse Gaussian.
    v=.28;r=1.5;scale=r*r/(2*D)
    ts=np.linspace(.2,35,101)
    pdf=r/np.sqrt(4*np.pi*D*ts**3)*np.exp(-(r-v*ts)**2/(4*D*ts))
    errs['drift_density_absolute']=np.max(abs(pdf-invgauss.pdf(ts,(r/v)/scale,scale=scale)))
    # Farrell-type asymmetric degrees, four nodes, mortality nodes 0 and 1.
    nb=[[1,2,3],[0,2],[0,1],[0]]
    states=[z for z in range(16) if z&3!=3]
    Q=np.zeros((len(states),len(states)))
    for i,z in enumerate(states):
        for j,nn in enumerate(nb):
            f=np.mean([(z>>k)&1 for k in nn]);a=np.exp(1.3*f) if not (z>>j)&1 else .4*np.exp(-.6*f)
            Q[i,i]-=a
            if (z^(1<<j)) in states:Q[i,states.index(z^(1<<j))]+=a
    death=-Q.sum(axis=1)
    slope=np.exp(1.3/len(nb[0]))+np.exp(1.3/len(nb[1]))
    errs['network_initial_slope_absolute']=abs((Q@death)[0]-slope)
    # Vural-type small topology. Two providers per node, strict majority failure.
    nb=[[1,2],[0,2],[0,1]]
    live=[0,1,2,4]
    def cascade(z):
        while True:
            w=z
            for j,nn in enumerate(nb):
                if sum((z>>i)&1 for i in nn)>len(nn)/2:w|=1<<j
            if w==z:return z
            z=w
    g=.06;repair=.25;P=np.zeros((4,4))
    for i,z in enumerate(live):
        for w in range(8):
            a=np.prod([(1-repair if w>>j&1 else repair) if z>>j&1 else (g if w>>j&1 else 1-g) for j in range(3)])
            v=cascade(w)
            if v in live:P[i,live.index(v)]+=a
    errs['cascade_first_step_absolute']=abs(1-P[0].sum()-(3*g*g*(1-g)+g**3))
    assert max(errs.values())<1.e-10
    return errs
if __name__=='__main__':
    a=[];curves=[]
    for eta in [.003,.08]:
        row,curve=summarize(eta);a.append(row);curves.append(curve);print(row,flush=True)
    data={'stats':a,'curves':curves,'checks':other()}
    (out/'results.json').write_text(json.dumps(data,ensure_ascii=False),encoding='utf8')
    with (out/'diagnostics.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=a[0]);w.writeheader();w.writerows(a)
    print(data['checks'])

