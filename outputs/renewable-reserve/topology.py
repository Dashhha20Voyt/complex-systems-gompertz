"""Two graphs with identical leading eigenvalue and opposite quadratic corrections."""
import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp
from dynamics import D

def run(name):
    n=10
    B=np.zeros((n,n))
    if name=='ring':
        for i in range(n):
            B[i,(i+1)%n]=B[(i+1)%n,i]=.65/2
    else:
        B[0,1:]=.65/3
        B[1:,0]=.65/3
    vals,V=np.linalg.eigh(B)
    assert abs(vals[-1]-.65)<1e-12
    ell=V[:,-1]/V[:,-1].sum()
    v=ell/(ell@ell)
    rprime=(.5*.8-.5)/.3
    C=ell@(.4*v*v-v*(B@v))-rprime*v.mean()
    assert abs(C-(1/12 if name=='ring' else -1/15))<1e-12
    # Uniformly selected service types. Fixed positive growth rate.
    def rhs(t,state):
        x=state[:n];r=state[n];z=x.mean()
        dx=(1-x)*(a+B@x+.4*x*x)-(.05+r+.1)*x
        dr=(.1+.8*z)*(1-r)-.1*r-r*z+.1*(.5-r)
        return np.r_[dx,dr,z*z/h]
    s=np.linspace(0,3.8,381)
    y=np.tan(np.sqrt(C)*s)/np.sqrt(C) if C>0 else np.tanh(np.sqrt(-C)*s)/np.sqrt(-C)
    H=v.mean()**2*(y-s)/C
    target=np.exp(-H)
    frames=[]
    for h in [.04,.005,.0005]:
        a=h*h
        sol=solve_ivp(rhs,(0,s.max()/h),np.r_[np.zeros(n),.5,0.],t_eval=s/h,
                      method='Radau',rtol=1e-10,atol=1e-13)
        assert sol.success
        S=np.exp(-sol.y[-1])
        print(name,h,'C',C,'max error',abs(S-target).max(),'S(2)',S[200],target[200])
        frames.append(pd.DataFrame(dict(graph=name,C=C,h=h,s=s,S=S,target=target,
            projected_damage=ell@sol.y[:n]/h,limit_damage=y,mean_damage=sol.y[:n].mean(0)/h,
            reserve=sol.y[n])))
    return pd.concat(frames)
if __name__=='__main__':
    pd.concat([run('ring'),run('star')]).to_csv(D/'topology.csv',index=False)

