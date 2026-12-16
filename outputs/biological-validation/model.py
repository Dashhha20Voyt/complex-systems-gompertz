"""Finite-state approximation. Rows are initial states, time in years."""
import os
for key in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:
    os.environ[key]='1'
import numpy as np
from scipy.linalg import expm,expm_frechet
from scipy.optimize import minimize,brentq
from scipy.special import comb
from scipy.stats import rankdata

Z=((np.arange(8)[:,None]>>np.arange(3))&1)
K=Z.sum(1)
links=[(i,j) for i in range(3) for j in range(3) if i!=j]
basis=np.zeros((18,8,8))
for s,z in enumerate(Z):
    for i in range(3):
        v=s^(1<<i)
        if z[i]:basis[9+3*i+K[s]-1,s,v]=1
        else:
            basis[i,s,v]=1
            for n,(target,j) in enumerate(links):
                if target==i:basis[3+n,s,v]=z[j]
    basis[:,s,s]=-basis[:,s].sum(1)

def build(x):
    gam=x[12] if len(x)==13 else 0.
    frac=np.arange(3)/2
    mult=np.exp(gam*frac)
    d=x[3:6,None]*mult
    co=np.r_[x[:3],x[6:12] if len(x)>6 else np.zeros(6),d.ravel()]
    def chain(g):
        rec=g[9:].reshape(3,3)
        return np.r_[g[:3],rec@mult,g[3:9],np.sum(rec*d*frac)][:len(x)]
    return np.einsum('i,ijk->jk',co,basis),chain

def cells(a):
    t,j=np.unique(a.dt.to_numpy(),return_inverse=True)
    n=np.bincount(j*64+8*a.z.to_numpy(int)+a.end.to_numpy(int),minlength=len(t)*64)
    return t,n.reshape(-1,8,8)/len(a)

def objective(x,t,n):
    Q,chain=build(x)
    w,V=np.linalg.eig(Q)
    if np.linalg.cond(V)<1e7:
        U=np.linalg.inv(V)
        e=np.exp(t[:,None]*w)
        P=((V*e[:,None,:])@U).real
    else:P=None
    if P is None or P.min() < 1e-10:
        P=expm(t[:,None,None]*Q)
        grad=sum(u*expm_frechet(u*Q.T,A,compute_expm=False)
                 for u,A in zip(t,-n/P.clip(1e-200)))
    else:
        delta=w[:,None]-w[None,:]
        near=np.abs(delta)<1e-8
        dd=(e[:,:,None]-e[:,None,:])/np.where(near,1,delta)
        dd=np.where(near,t[:,None,None]*(e[:,:,None]+e[:,None,:])/2,dd)
        grad=(U.T@((V.T@(-n/P)@U.T)*dd).sum(0)@V.T).real
    return -np.sum(n*np.log(P.clip(1e-200))),chain(np.einsum('kij,ij->k',basis,grad))

def estimate(train,test):
    t,n=cells(train)
    u,m=cells(test)
    scale=np.median(train.dt)
    x=np.array([.15]*3+[.35]*3)
    for name in ['ind','net','full']:
        if name=='net':x=np.r_[x,[.02]*6]
        if name=='full':x=np.r_[x,0.]
        bounds=([(1e-5,15.)]*6+[(0.,15.)]*6+[(-3.,3.)])[:len(x)]
        alt=np.r_[[.4]*6,[.2]*6,-1.][:len(x)]
        fits=[minimize(objective,v,args=(t/scale,n),jac=True,method='L-BFGS-B',
                       bounds=bounds,options={'maxiter':600,'ftol':1e-12,'gtol':1e-7,'maxls':45}) for v in [x,alt]]
        r=min(fits,key=lambda a:a.fun)
        x=r.x
        Q=build(x)[0]/scale
        assert np.allclose(Q.sum(1),0)
        B=np.zeros((3,3))
        for ij,val in zip(links,x[6:12]):B[ij]=val/scale
        eig=np.linalg.eigvals(B-np.diag(x[3:6]/scale)).real.max()
        ll=-np.sum(m*np.log(expm(u[:,None,None]*Q).clip(1e-200)))
        assert np.isclose(r.fun,-np.sum(n*np.log(expm(t[:,None,None]*Q).clip(1e-200))),atol=1e-6)
        fields=['a1','a2','a3','d1','d2','d3']+['B%d%d'%(i+1,j+1) for i,j in links]
        yield name,Q,dict(model=name,pairs=len(train),testpairs=len(test),loss=ll,training=r.fun,
            success=r.success,upper=bool((x[:12]>14.999).any()),floor=bool((x[:6]<1.01e-5).any()),
            gamma=x[12] if len(x)==13 else 0.,lam=eig,**dict(zip(fields,x[:12]/scale)))

def demand(k):return comb(K,k)/comb(3,k)

def predict(Q,w,k,z,dt):
    t,j=np.unique(dt,return_inverse=True)
    A=Q-w*np.diag(demand(k))
    p=1-expm(t[:,None,None]*A).sum(2)
    assert p.min()>-1e-7 and p.max()<1.000001
    return p[j,np.asarray(z,int)].clip(0,1)

def exposure(Q,z,dt):
    A=np.zeros((9,9))
    A[:8,:8]=Q
    A[:8,8]=demand(1)
    t,j=np.unique(dt,return_inverse=True)
    return expm(t[:,None,None]*A)[j,np.asarray(z,int),8]

def calibrate(Q,k,a):
    g=a.groupby(['dt','z']).size().reset_index(name='n')
    def f(w):return np.average(predict(Q,w,k,g.z,g.dt),weights=g.n)-a.y.mean()
    hi=1.
    while hi<16384 and f(hi)<0:hi*=2
    w=brentq(f,0,hi,xtol=1e-13) if f(hi)>=0 else hi
    return w,f(w)

def simple(a,b,cols):
    def X(t):
        return np.column_stack([np.ones(len(t))]+[(t.age-a.age.mean())/a.age.std() if c=='age' else K[t.z] for c in cols])
    x=X(a)
    def loss(beta):
        H=a.dt.to_numpy()*np.exp((x@beta).clip(-40,40))
        return np.where(a.y>0,-np.log(-np.expm1(-H)),H).mean()
    res=minimize(loss,np.zeros(x.shape[1]),method='BFGS',tol=1e-7)
    assert np.linalg.norm(res.jac)<1e-5
    return -np.expm1(-b.dt.to_numpy()*np.exp(X(b)@res.x))

def auc(y,s):
    n=int(y.sum())
    if not 0<n<len(y):return np.nan
    return (rankdata(s)[y==1].sum()-n*(n+1)/2)/(n*(len(y)-n))

