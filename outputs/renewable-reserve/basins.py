"""One-pool bifurcation and the local boundary between the two basins."""
import numpy as np
import pandas as pd
from numpy.polynomial import Polynomial
from scipy.integrate import solve_ivp
from dynamics import D

def stock(x):
    return (.15+.25*x)/(.3+1.25*x)
def rhs(t,state):
    x,r=state
    return [x*((1-x)*(.64+.4*x)-.15-r),.15+.25*x-(.3+1.25*x)*r]
x=Polynomial([0,1])
def polynomial(j):
    return ((1-x)*(.64+.4*x)-.15)*(.3+(1+j)*x)-(.15+j*x)
roots=np.sort(polynomial(.25).roots())
assert roots[0]<0<roots[1]<roots[2]<1
assert np.max(polynomial(.85).coef)<0
saddle,high=roots[1:]
def eigen(z):
    values=np.linalg.eigvals([[z*(-.24-.8*z),-z],[.25-1.25*stock(z),-.3-1.25*z]])
    assert np.isreal(values).all()
    return values.real
slope=(saddle*(-.24-.8*saddle)-min(eigen(saddle)))/saddle
assert min(eigen(saddle))<0<max(eigen(saddle)) and max(eigen(high))<0
def boundary(r_target,eps):
    sign=np.sign(r_target-stock(saddle))
    start=[saddle+sign*eps,stock(saddle)+sign*slope*eps]
    def event(t,z):return z[1]-r_target
    event.terminal=True
    sol=solve_ivp(rhs,(0,-160),start,events=event,rtol=1e-12,atol=2e-15,method='DOP853',dense_output=True)
    assert sol.status==1
    return sol.sol(np.linspace(0,sol.t[-1],300)).T

if __name__=='__main__':
    print('saddle,high,stock at roots,local boundary slope',saddle,high,stock(saddle),stock(high),slope)
    for r in [.30,.40,.48,.50]:
        a=boundary(r,1e-7)[-1,0];b=boundary(r,1e-9)[-1,0]
        assert abs(a-b)<1e-8
        print('r and boundary x',r,b)
    curve=np.vstack([boundary(.25,1e-9)[::-1],[saddle,stock(saddle)],boundary(.50,1e-9)])
    pd.DataFrame(curve,columns=['x','r']).to_csv(D/'boundary.csv',index=False)
    rows=[]
    for z in [.008,.014,.1,.6]:
        t=np.linspace(0,1200,601)
        sol=solve_ivp(rhs,(0,1200),[z,stock(z)],t_eval=t,rtol=1e-10,atol=1e-13)
        assert sol.success and abs(sol.y[0,-1]-(0 if z<saddle else high))<1e-5
        rows.append(pd.DataFrame(dict(start=z,t=t,x=sol.y[0],r=sol.y[1])))
    pd.concat(rows).to_csv(D/'basins.csv',index=False)

