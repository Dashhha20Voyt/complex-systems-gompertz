"""Growing, interacting repair network. All rates are in a single arbitrary time unit."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

D=Path(__file__).resolve().parent
feedback=[.25,.85,1.45]
growth=.1
charged=.5
leak=.1
j0=.1
repair=1.
base=.05
synergy=.4
contact=.65
r0=(j0+growth*charged)/(j0+growth+leak)

def coefficients(j):
    slope=((1-r0)*j-repair*r0)/(j0+leak+growth)
    return contact-base-repair*r0-growth,synergy-contact-repair*slope

def limit(j,s):
    if j==feedback[0]:
        safe=np.minimum(s,np.pi/2-1e-10)
        return np.where(s<np.pi/2,np.exp(safe-np.tan(safe)),0.)
    if j==feedback[1]:
        return np.exp(-s**3/3)
    return np.exp(np.tanh(s)-s)

def fluid(j,a,omega,t,b=contact,k=2):
    # Fractions x and r arise from the jump drift, H is cumulative hazard.
    def rhs(_,state):
        x,r,H=state
        dx=a*(1-x)+x*(b*(1-x)+synergy*x*(1-x)-base-repair*r-growth)
        dr=(j0+j*x)*(1-r)-leak*r-repair*r*x+growth*(charged-r)
        return [dx,dr,omega*x**k]
    sol=solve_ivp(rhs,(0,float(np.max(t))),[0,r0,0],method='Radau',rtol=3e-10,atol=2e-13,dense_output=True)
    assert sol.success
    return sol.sol(t)

def main():
    s=np.linspace(0,3,601)
    records=[];rows=[]
    for j in feedback:
        lam,C=coefficients(j)
        assert abs(lam)<1e-14 and abs(C-(1- feedback.index(j)))<1e-13
        median=brentq(lambda z:float(limit(j,z))-.5,0,3)
        for h in [.2,.05,.01,.002,.0005]:
            x,r,H=fluid(j,h*h,1/h,s/h)
            S=np.exp(-H)
            err=np.max(abs(S-limit(j,s)))
            records.append(dict(j=j,C=C,h=h,limit_median=median,max_grid_error=err,S1=S[200]))
            rows.append(pd.DataFrame(dict(j=j,h=h,s=s,x=x,r=r,S=S,target=limit(j,s))))
    out=pd.DataFrame(records)
    out.to_csv(D/'feedback_summary.csv',index=False)
    pd.concat(rows).to_csv(D/'feedback_curves.csv',index=False)
    print(out.round(6).to_string(index=False))
    # Three ordinary asymptotic regimes with the same interaction and replenishment.
    # omega=a^-1, k=2, x starts at zero.
    results=[]
    for a in [1e-3,1e-5,1e-7]:
        omega=1/a
        for b in [.35,.65,.95]:
            lam=round(b-contact,4)
            if lam<0:
                u=np.linspace(.1,2.4,301)
                t=u/(omega*(a/abs(lam))**2);target=np.exp(-u)
            elif lam==0:
                u=np.linspace(.1,2.1,301)
                t=u*(3/(omega*a*a))**(1/3);target=np.exp(-u**3)
            else:
                u=np.linspace(-2,1.4,301)
                t=(np.log(2*lam/(omega*(a/lam)**2))+u)/(2*lam)
                if t.min()<0:continue
                target=np.exp(-np.exp(u))
            x,r,H=fluid(.85,a,omega,t,b)
            results.append(dict(a=a,b=b,lam=lam,t_first=t.min(),t_last=t.max(),
                                max_grid_error=max(abs(np.exp(-H)-target))))
    results=pd.DataFrame(results)
    results.to_csv(D/'regimes.csv',index=False)
    print(results.to_string(index=False))
if __name__=='__main__':main()

