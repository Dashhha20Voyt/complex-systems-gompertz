"""One upstream switch per organism and observation step. No death counts enter fitting."""
import numpy as np
from scipy.optimize import minimize
from models import discrete,continuous,logdensity,combination
def density(kind,x,y,t,s):
    if kind=='BD':
        n=np.minimum(x,y).astype(int);i=np.repeat(np.arange(len(x)),n)
        j=np.cumsum(n)-n;k=np.arange(len(i))-j[i]+1
        w=combination(x[i],k)+combination(y[i]-1,k-1)
        def one(a,b,z):
            p,q=discrete(t,a,b);p=1-z*(1-p)
            L=w+(x[i]-k)*np.log(p[i])+k*(np.log1p(-p[i])+np.log1p(-q[i]))+(y[i]-k)*np.log(q[i])
            return np.logaddexp.reduceat(L,j),-np.expm1(x*np.log(p))
    else:
        def one(a,b,z):
            L,_=continuous(z*x,t,a,b)
            return logdensity(z*x,y,t,a,b),-np.expm1(-L)
    def ll(a,b,p,mode='shared'):
        if mode!='shared' or p==0:
            L,v=one(a,b,1 if mode=='base' else 1-p*(1-s))
            return L-np.log(v)
        l,v=one(a,b,1);m,w=one(a,b,s)
        return np.logaddexp(l+np.log1p(-p),m+np.log(p))-np.log((1-p)*v+p*w)
    return ll
def fit(kind,x,y,t,s,a0,b0):
    assert np.all((x>0)&(y>0)&(t>0))
    scale=1 if kind=='BD' else np.median(x);dt=np.median(t)
    ll=density(kind,x/scale,y/scale,t/dt,s)
    def unpack(z):return (np.exp(z[0]) if kind=='BD' else z[0],np.exp(z[1]),z[2])
    def obj(z):
        with np.errstate(all='ignore'):
            v=-ll(*unpack(z)).mean()
        return v if np.isfinite(v) else 1e5
    bounds=[(-10,2) if kind=='BD' else (-8,5),(-12,2 if kind=='BD' else 6),(0,.999999)]
    a=np.log(a0*dt) if kind=='BD' else a0*dt;b=np.log(b0*dt/scale)
    starts=[[a,b,.01],[a+.15,b-.2,.4],[a+.6,b-.45,.85],[a,b,0]]
    fits=[minimize(obj,z,method='L-BFGS-B',bounds=bounds,options={'ftol':1e-11,'gtol':1e-7}) for z in starts]
    f=min(fits,key=lambda u:u.fun);a,b,p=unpack(f.x)
    return dict(a=a/dt,b=b*scale/dt,p=p,ok=f.success,ties=sum(abs(u.fun-f.fun)<1e-6 for u in fits),edge=p<1e-5 or p>.99998,spread=max(u.fun-f.fun for u in fits))
def risk(kind,x,t,steps,a,b,p,s,mode):
    # Backward composition of generating functions or Laplace exponents.
    # Multiple steps require a common step duration. Enumerate all gate histories.
    if mode=='base':p=0
    z,w=([1,s],[1-p,p]) if mode=='shared' and p>0 else ([1-p*(1-s)],[1.])
    if steps==1:
        if kind=='BD':
            q,_=discrete(t,a,b)
            return sum(v*(1-h*(1-q))**x for h,v in zip(z,w))
        L,_=continuous(x,t,a,b)
        return sum(v*np.exp(-h*L) for h,v in zip(z,w))
    assert np.allclose(t,t[0])
    dt=t[0];B=np.array([1.]);H=np.array([0.])
    if kind=='BD':q,j=discrete(dt,a,b)
    else:L,m=continuous(1.,dt,a,b)
    for k in range(steps):
        if kind=='BD':R=(1-q)*(1-H)/(1-j*H)
        else:R=L if k==0 else L*m*H/(1+m*H)
        H=np.concatenate([np.atleast_1d(1-h*R if kind=='BD' else h*R) for h in z])
        B=np.concatenate([v*B for v in w])
    return np.sum(B*(H**x[:,None] if kind=='BD' else np.exp(-x[:,None]*H)),axis=1)

