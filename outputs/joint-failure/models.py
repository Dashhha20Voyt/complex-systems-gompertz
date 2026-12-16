"""Only positive-to-positive observations are accepted by fit(). Time is in years."""
import numpy as np
from scipy.special import i1e,exprel,gammaln,logsumexp
from scipy.optimize import minimize
def continuous(x,t,r,v):
    # Compound Poisson with mean number L and exponential jump mean m.
    m=v*t*exprel(r*t)
    return x*np.exp(r*t)/m,m
def logdensity(x,y,t,r,v):
    L,m=continuous(x,t,r,v);z=y/m
    return -(np.sqrt(L)-np.sqrt(z))**2+.5*np.log(L/z)+np.log(i1e(2*np.sqrt(L*z)))-np.log(m)
def discrete(t,b,d):
    a=t*exprel((b-d)*t)
    return d*a/(1+b*a),b*a/(1+b*a)
def combination(n,k):
    return gammaln(n+1)-gammaln(k+1)-gammaln(n-k+1)
def kernel(x,y):
    # k surviving ancestral lines. Each has a geometric number of descendants.
    assert np.all(x==x.astype(int)) and np.all(y==y.astype(int))
    cap=np.minimum(x,y).astype(int)
    i=np.repeat(np.arange(len(x)),cap)
    pos=np.cumsum(cap)-cap
    k=np.arange(len(i))-pos[i]+1
    w=combination(x[i],k)+combination(y[i]-1,k-1)
    def logp(t,b,d):
        p,q=discrete(t,b,d)
        v=w+(x[i]-k)*np.log(p[i])+k*(np.log1p(-p[i])+np.log1p(-q[i]))+(y[i]-k)*np.log(q[i])
        return np.logaddexp.reduceat(v,pos)
    return logp
def forecast(kind,x,t,a,b):
    if kind=='BD':
        p,_=discrete(t,a,b);logf=x*np.log(p);mean=x*np.exp((a-b)*t)
    else:
        L,m=continuous(x,t,a,b);logf=-L;mean=L*m
    return np.exp(logf),mean/(-np.expm1(logf))
def fit(kind,x,y,t):
    x,y,t=[np.array(z,float) for z in (x,y,t)]
    assert np.all((x>0)&(y>0)&(t>0))
    scale=1 if kind=='BD' else np.median(x)
    x=x/scale;y=y/scale
    dt=np.median(t);t=t/dt
    if kind=='BD':
        lp=kernel(x,y)
        def objective(theta):
            a,b=np.exp(theta)
            p,_=discrete(t,a,b)
            return -np.mean(lp(t,a,b)-np.log(-np.expm1(x*np.log(p))))
        starts=[[-2,-2],[0,0],[-3,-1]]
        bounds=[(-12,2)]*2
    else:
        def objective(theta):
            a,b=theta[0],np.exp(theta[1])
            L,m=continuous(x,t,a,b)
            return -np.mean(logdensity(x,y,t,a,b)-np.log(-np.expm1(-L)))
        starts=[[0,-2],[-1,0],[.5,-4]]
        bounds=[(-9,5),(-12,6)]
    fits=[minimize(objective,z,method='L-BFGS-B',bounds=bounds,options={'ftol':1e-12,'gtol':1e-7}) for z in starts]
    f=min(fits,key=lambda z:z.fun)
    assert np.isfinite(f.fun)
    edge=any(min(v-l,h-v)<1e-4 for v,(l,h) in zip(f.x,bounds))
    a,b=np.exp(f.x) if kind=='BD' else (f.x[0],np.exp(f.x[1])*scale)
    return dict(a=a/dt,b=b/dt,converged=f.success,boundary=edge,near_opt=sum(abs(z.fun-f.fun)<1e-6 for z in fits))

