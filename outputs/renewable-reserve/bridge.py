"""Recover the earlier single-type branching law in the dilute, fixed-time limit."""
from dynamics import D
import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp
from scipy.stats import poisson
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import expm_multiply

def finite(M):
    # No growth here. The terminal rate is .03 times the current count.
    i,r=np.indices((M+1,M+1)).reshape(2,-1)
    x=i/M
    j=np.arange(len(i))
    diag=-.03*i
    rows=[];cols=[];entries=[]
    for step,rate in [
        (M+1,(M-i)*(.2/M+.6*x+.4*x*x)),(-M-1,.05*i),
        (-M-2,i*r/M),(1,(M-r)*(.1+.25*x)),(-1,.1*r)]:
        use=rate>0
        rows.extend(j[use]+step);cols.extend(j[use]);entries.extend(rate[use])
        diag-=rate
    Q=coo_matrix((np.r_[entries,diag],(np.r_[rows,j],np.r_[cols,j])),shape=(len(i),len(i))).tocsr()
    assert np.allclose(np.asarray(Q.sum(axis=0)).ravel(),-.03*i,atol=1e-12)
    assert np.allclose(Q.T@i+.03*i*i,(M-i)*(.2/M+.6*x+.4*x*x)-.05*i-i*r/M)
    assert np.allclose(Q.T@r+.03*i*r,(M-r)*(.1+.25*x)-.1*r-i*r/M)
    start=np.where(r==M//2,poisson.pmf(i,2),0.)
    start[M*(M+1)+M//2]+=poisson.sf(M,2)
    assert abs(start.sum()-1)<1e-12
    return expm_multiply(Q*5,start).sum()

def main():
    def ode(t,state):
        q,H=state
        return [(1-q)*(.03+.6*q)-.55*q,.2*q]
    sol=solve_ivp(ode,[0,5],[0.,0.],rtol=1e-12,atol=1e-14)
    assert sol.success
    q,H=sol.y[:,-1]
    limit=np.exp(-2*q-H)
    results=[]
    for M in [10,30,60,120]:
        S=finite(M)
        results.append(dict(M=M,S=S,limit=limit,error=abs(S-limit)))
    out=pd.DataFrame(results)
    out.to_csv(D/'bridge.csv',index=False)
    print(out.to_string(index=False))
    assert abs(limit-.707696)<1e-6 and out.error.iloc[-1]<.002
if __name__=='__main__':main()

