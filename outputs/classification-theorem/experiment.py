"""Three fixed graphs. Parameters are fixed before numerical integration. Time units are arbitrary."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp
from scipy.linalg import eigh
from scipy.optimize import brentq

D=Path(__file__).resolve().parent
graphs={
    'path':[(i,i+1) for i in range(9)],
    'double':[(0,1)]+[(0,i) for i in range(2,6)]+[(1,i) for i in range(6,10)],
    'star':[(0,i) for i in range(1,10)]
}
delta=(1+np.sqrt(17))/2
m=np.ones(10)/10
nu=.1*m
k=np.ones(10)
def matrix(name):
    B=np.zeros((10,10))
    for i,j in graphs[name]:
        B[i,j]=B[j,i]=1
    return B

def integral(r,t):
    return np.expm1(r*t)/r if abs(r)>1e-12 else t

def parameters(name,scale):
    B=matrix(name)
    A=B-delta*np.eye(10)
    eigen,V=eigh(A)
    rho=eigen[-1]
    weights=(m@V)*(V.T@k)
    assert np.min(weights)>-1e-12
    if name=='path':
        assert rho<0 and np.max(A.T@m+nu)<0
        C=nu@np.linalg.solve(-A,k)
        time=lambda x:x/(scale*C)
        target=lambda x:x
        rate=lambda t:np.full_like(t,scale*C)
    elif name=='double':
        assert abs(rho)<1e-12
        C=.1*weights[-1]
        time=lambda x:x*np.sqrt(2/(scale*C))
        target=lambda x:x*x
        rate=lambda t:scale*C*t
    else:
        assert rho>0
        C=weights[-1]*(1+.1/rho)
        time=lambda x:(x+np.log(rho/(scale*C)))/rho
        target=np.exp
        rate=lambda t:scale*C*np.exp(rho*t)
    return rho,C,time,target,rate

def solve(B,delta,m,nu,k,N,eps,end,method='Radau'):
    # y=q/eps avoids loss of precision for rare fatal transitions.
    n=len(k)
    def drift(y):
        return (1-eps*y)*(k+B@y)-delta*y
    def rhs(t,state):
        y=state[:n]
        return np.r_[drift(y),nu@y]
    sol=solve_ivp(rhs,(0,end),np.zeros(n+1),dense_output=True,method=method,rtol=2e-11,atol=2e-13)
    assert sol.success
    def evaluate(t):
        state=sol.sol(np.atleast_1d(t))
        y=state[:n]
        H=N*eps*(m@y+state[-1])
        dy=(1-eps*y)*(k[:,None]+B@y)-np.broadcast_to(delta,(n,))[:,None]*y
        h=N*eps*(m@dy+nu@y)
        return H,h
    return evaluate

def star_bound(N,eps,t0,T):
    # Uniform relative hazard error on [t0,T], including all other modes.
    rho,C,_,_,_=parameters('star',N*eps)
    B=matrix('star')
    eig,V=eigh(B-delta*np.eye(10))
    weights=(m@V)*(V.T@k)
    r=abs(V[:,-1]);r/=r.max()
    K=max(k/r)
    eta=eps*(max(k)*T+2*max(B@r)*K*(integral(rho,T)-T)/rho)
    error=K*((m+nu/rho)@r)*eta/C
    # In the star all secondary eigenvalues are negative.
    assert max(eig[:-1])<0
    rest=.1*weights[-1]/rho+sum(w*(np.exp(l*t0)+.1*integral(l,T)) for l,w in zip(eig[:-1],weights[:-1]))
    return error+rest*np.exp(-rho*t0)/C

def run():
    rows=[];curves=[]
    for N,eps in [(100,1e-4),(10000,1e-7),(1000000,1e-10),(1000000,1e-9)]:
        for name in graphs:
            rho,C,time,target,rate=parameters(name,N*eps)
            grid=np.linspace(-2,1.5,351) if name=='star' else np.linspace(.1,2.5,351)
            t=time(grid)
            assert t.min()>0
            exact=solve(matrix(name),delta,m,nu,k,N,eps,t.max())
            H,h=exact(t)
            assert np.all(h>0)
            median=brentq(lambda x:exact(x)[0][0]-np.log(2),0,t.max())
            theory_median=time({'path':np.log(2),'double':np.sqrt(np.log(2)),'star':np.log(np.log(2))}[name])
            error=abs(h/rate(t)-1)
            bound=star_bound(N,eps,t.min(),t.max()) if name=='star' else np.nan
            if name=='star':assert error.max()<=bound
            rows.append(dict(graph=name,N=N,eps=eps,rho=rho,C=C,t0=t.min(),T=t.max(),
                median=median,limit_median=theory_median,max_survival_error=abs(np.exp(-H)-np.exp(-target(grid))).max(),
                max_relative_hazard_error=error.max(),star_uniform_bound=bound))
            curves.append(pd.DataFrame(dict(graph=name,N=N,eps=eps,x=grid,t=t,H=H,h=h,
                h_limit=rate(t),S=np.exp(-H),S_limit=np.exp(-target(grid)))))
    summary=pd.DataFrame(rows)
    summary.to_csv(D/'results.csv',index=False)
    pd.concat(curves).to_csv(D/'curves.csv',index=False)
    print(summary.round(7).to_string(index=False))
if __name__=='__main__':run()

