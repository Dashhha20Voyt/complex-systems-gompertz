"""Likelihood for all interval transitions between eight joint sign patterns."""
import numpy as np
from scipy.linalg import expm
from scipy.optimize import minimize

Z=((np.arange(8)[:,None]>>np.arange(3))&1)
K=Z.sum(axis=1)
links=[(i,j) for i in range(3) for j in range(3) if j!=i]
names=['d1','d2','d3','s1','s2','s3']+[f'B{i+1}{j+1}' for i,j in links]
basis=np.zeros((12,8,8))
for state,z in enumerate(Z):
    for i in range(3):
        other=state^(1<<i)
        basis[i if not z[i] else i+3,state,other]=1
        for n,(target,source) in enumerate(links):
            if i==target and z[i] and not z[source]:
                basis[6+n,state,other]=1
    basis[:,state,state]=-basis[:,state].sum(axis=1)

def generator(theta):
    return np.tensordot(theta,basis[:len(theta)],axes=1)

def probs(Q,t):
    return expm(np.asarray(t)[:,None,None]*Q)

def loss_grad(theta,t,counts):
    # Adjoint derivative of the matrix exponential, via divided differences.
    Q=generator(theta)
    val,V=np.linalg.eig(Q)
    inv=np.linalg.inv(V)
    e=np.exp(t[:,None]*val)
    P=((V*e[:,None,:])@inv).real
    if np.min(P)<-1e-6 or np.linalg.cond(V)>1e8:
        from scipy.linalg import expm_frechet
        P=probs(Q,t)
        A=-counts/P.clip(1e-200)
        grad=sum(u*expm_frechet(u*Q.T,w,compute_expm=False) for u,w in zip(t,A))
    else:
        delta=val[:,None]-val[None,:]
        near=np.abs(delta)<1e-8
        dd=(e[:,:,None]-e[:,None,:])/np.where(near,1,delta)
        dd=np.where(near,t[:,None,None]*(e[:,:,None]+e[:,None,:])/2,dd)
        A=-counts/P.clip(1e-200)
        grad=(inv.T@((V.T@A@inv.T)*dd).sum(axis=0)@V.T).real
    return -(counts*np.log(P.clip(1e-200))).sum(),(basis[:len(theta)]*grad).sum(axis=(1,2))

class Panel:
    def __init__(self,data):
        self.scale=np.median(data.dt)
        self.t,inv=np.unique(data.dt.to_numpy()/self.scale,return_inverse=True)
        self.cells=64*inv+8*data.z.to_numpy()+data.end.to_numpy()
        self.clusters,self.group=np.unique(data.cluster,return_inverse=True)
    def fit(self,net=True,weights=None,upper=15,initial=None):
        w=None if weights is None else weights[self.group]
        counts=np.bincount(self.cells,weights=w,minlength=64*len(self.t)).reshape(-1,8,8)
        counts=counts/counts.sum()
        start=np.array([.15]*3+[.35]*3+([.05]*6 if net else []))
        if initial is not None:start=np.clip(initial*self.scale,.0001,upper)
        bounds=[(1e-6,upper)]*6+([(0.,upper)]*6 if net else [])
        def run(x):
            return minimize(loss_grad,x,args=(self.t,counts),jac=True,method='L-BFGS-B',
                bounds=bounds,options={'ftol':1e-12,'gtol':1e-7,'maxiter':450,'maxls':40})
        result=run(start)
        if not result.success or result.fun>=loss_grad(start,self.t,counts)[0]-1e-12:
            result=min([result,run(np.full_like(start,.1))],key=lambda r:r.fun)
        assert np.isfinite(result.fun)
        return result.x/self.scale,result.fun,result.success

def transition_score(theta,g):
    t,idx=np.unique(g.dt.to_numpy(),return_inverse=True)
    return -np.log(probs(generator(theta),t)[idx,g.z.to_numpy(),g.end.to_numpy()].clip(1e-15))

def hit(theta,g,k):
    Q=generator(theta)
    ok=K<k
    Q[~ok,:]=0
    t,idx=np.unique(g.dt.to_numpy(),return_inverse=True)
    return probs(Q,t)[idx,g.z.to_numpy()][:,~ok].sum(axis=1).clip(0,1)

def soft(theta,g,logc,b):
    rates=np.mean(theta[:3])*np.exp(logc+b*K/3)
    Q=generator(theta)-np.diag(rates)
    t,idx=np.unique(g.dt.to_numpy(),return_inverse=True)
    return (1-probs(Q,t)[idx,g.z.to_numpy()].sum(axis=1)).clip(0,1)

def spectral(theta):
    B=np.zeros((3,3))
    for (i,j),v in zip(links,theta[6:]):B[i,j]=v
    return np.linalg.eigvals(B-np.diag(theta[:3])).real.max()

def validate():
    from scipy.optimize import approx_fprime
    rng=np.random.default_rng(42)
    for n in (6,12):
        x=rng.uniform(.05,1,n)
        t=np.array([.3,.7,1.1])
        counts=rng.uniform(size=(3,8,8))
        _,grad=loss_grad(x,t,counts)
        fd=approx_fprime(x,lambda v:-(counts*np.log(probs(generator(v),t))).sum(),1e-7)
        assert np.max(abs(grad-fd))<.0002
if __name__=='__main__':validate()

