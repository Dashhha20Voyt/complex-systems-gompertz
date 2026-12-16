"""Verify the exposure-average formulas in physical growing two-state chains."""
import numpy as np
from scipy.linalg import expm


def summaries(lo,hi,alpha,width):
    # S(t)=alpha*exp(-lo*t)-(alpha-1)*exp(-hi*t); cancel the slow exponential.
    b=(alpha-1)/alpha
    j=np.arange(3)
    v=np.exp(-(hi-lo)*width)
    z=b*(-np.expm1(-hi*width)/hi)/(-np.expm1(-lo*width)/lo)
    # z and b are column vectors in the vectorized case.
    h=lo-(hi-lo)*z*v**j/(1-z*v**j)
    m=lo-(np.log1p(-b*v**(j+1))-np.log1p(-b*v**j))/width
    return m,h


def main():
    rng=np.random.default_rng(42)
    lam,rho,d0,g,p0,width=rng.uniform(size=(6,5000,1))
    lam=.05+1.95*lam;rho=2*rho;d0=.5*d0;g=.1+2.9*g;width=.2+1.8*width
    B=lam+rho+g
    delta=np.sqrt((lam-g)**2+rho*rho+2*rho*(lam+g))
    pstar=2*lam/(B+delta)
    p0*=.99*pstar
    lo=d0+g*pstar;hi=lo+delta
    alpha=1+(lo-d0-g*p0)/delta
    m,h=summaries(lo,hi,alpha,width)
    assert np.all(np.diff(m,2)<1e-10) and np.all(np.diff(h,2)<1e-10)
    for i in range(25):
        l,r,a,b,p,step=[float(v[i,0]) for v in (lam,rho,d0,g,p0,width)]
        G=np.array([[-l-a,l,1.],[r,-r-a-b,1.],[0,0,0.]])
        states=np.array([np.array([1-p,p,0.])@expm(G*step*k) for k in range(4)])
        S=states[:,:2].sum(axis=1)
        assert np.allclose(-np.diff(np.log(S))/step,m[i],rtol=1e-8)
        assert np.allclose(-np.diff(S)/np.diff(states[:,2]),h[i],rtol=1e-8)
    rng=np.random.default_rng(7)
    lo=10**rng.uniform(-2,1,(50000,1))
    hi=lo*(1+10**rng.uniform(-2,2,lo.shape))
    alpha=1+rng.uniform(0,1,lo.shape)*lo/(hi-lo)
    width=10**rng.uniform(-2,1.5,lo.shape)
    assert np.all(hi-alpha*(hi-lo)>=-1e-12)
    for name,val in zip(["mean log survival","person-time"],summaries(lo,hi,alpha,width)):
        d=np.diff(val,2)
        assert np.isfinite(d).all() and (d<=1e-10).all()
        print(name, "50,000 corrected wider draws, violations above 1e-10:",(d>1e-10).sum())
    print("5,000 generator draws and 25 independent matrix-exponential comparisons passed.")


if __name__=="__main__":
    main()
