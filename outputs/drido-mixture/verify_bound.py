"""Numerical checks supplement the proof in notes.ru.txt."""
import numpy as np
from scipy.special import logsumexp
from scipy.linalg import expm


def main():
    rng=np.random.default_rng(2026)
    size=(10000,5,1)
    lam,rho,d0,g=(10**rng.uniform(-3,1.5,size) for _ in range(4))
    p=rng.random(size);t=np.arange(4)
    b=lam+rho+g
    gap=np.sqrt((lam-g)**2+rho*(rho+2*(lam+g)))
    r1=d0+2*lam*g/(b+gap)
    a_minus_1=(r1-d0-g*p)/gap
    logS=-r1*t+np.log1p(a_minus_1*(-np.expm1(-gap*t)))
    weights=rng.dirichlet(np.ones(5),len(lam))[:,:,None]
    logmix=logsumexp(logS+np.log(weights),axis=1)
    for array in (logS,logmix):
        m=-np.diff(array,axis=-1)
        assert np.isfinite(m).all() and (m[...,2] <= 5*m[...,1]/3+1e-10).all()
    S=[]
    for h in [4,0]:
        M=np.array([[-(1+h),1],[.1,-(.1+h+1)]])
        S.append([expm(M*j)[0].sum() for j in t])
    m=-np.diff(np.log(np.array([.2,.8])@S))
    assert (np.diff(m)>0).all() and np.diff(m,2).item()>0
    print("10,000 mixtures and 50,000 components passed; simple example",m)


if __name__=="__main__":main()
