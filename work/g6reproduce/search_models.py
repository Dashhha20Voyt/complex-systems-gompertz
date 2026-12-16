"""Candidate search only. verify.py checks the saved witnesses independently.
Python 3.10+, numpy and scipy. No network. Ages in years.
"""
import numpy as np, csv,math as m
from scipy.optimize import linprog
from pathlib import Path
P=Path(__file__).resolve().parent
raw=list(csv.DictReader((P/'observed.csv').open()))
tols=[1.01,1.02,1.05,1.1]
def write(name,labels,records):
    with (P/name).open('w',newline='') as f:
        w=csv.writer(f);w.writerow(labels.split());w.writerows(records)
def inputs(g):
    d=[z for z in raw if z['group']==g]
    t,q,w=[np.array([float(z[k]) for z in d]) for k in ['age','q','rounding_half_width']]
    return t,-np.log1p(-q+w),-np.log1p(-q-w)
def obstruction(t,l,h,R):
    best=0;arg=None
    for n in range(2,8):
        for step in range(1,1+12//(2*n-2)):
            for i in range(13-(2*n-2)*step):
                ids=i+step*np.arange(2*n-1)
                a,b=l[ids]*(t[ids[0]]/t[ids])**(R-1),h[ids]*(t[ids[0]]/t[ids])**(R-1)
                A=((a+b)/2)[np.add.outer(np.arange(n),np.arange(n))];D=1/np.sqrt(A.diagonal())
                eig,v=np.linalg.eigh(A*np.outer(D,D))
                for j in np.nonzero(eig<0)[0]:
                    vec=v[:,j]*D;c=np.convolve(vec,vec)
                    plus=np.maximum(c,0)@b;minus=np.maximum(-c,0)@a
                    if minus>plus and minus/plus>best:
                        best=minus/plus;arg=(i,step,' '.join('%.14g'%z for z in vec))
    return m.sqrt(best),arg
def dictionary(t,l,h,cap=180):
    # A column is the one-year integral of t^k exp(beta*t).
    # All columns are feasible by taking r=k+1, alpha=beta/r, mu=-alpha for k>0.
    z,w=np.polynomial.legendre.leggauss(40);x=t[:,None]+(z+1)/2
    mats=[];types=[];scale=[]
    for k in range(cap):
        first=t[0] if t[0]>0 else t[1]
        if k==0:rates=np.arange(-120,121)/(t[-1]-first)/3
        else:rates=-k/np.geomspace(.9*first,3*t[-1],95)
        rates=np.unique(np.round(np.r_[rates,0,-.1*(k+1)/t[-1]],7))
        if t[0]==0:rates=np.unique(np.r_[rates,[-.5,-1.,-2.,-3.]]) 
        y=k*np.log(x)[None,:,:]+rates[:,None,None]*x[None,:,:]
        m0=y.max(axis=(1,2))
        H=np.exp(y-m0[:,None,None])@(w/2)
        norm=(H/l).max(axis=1)
        mats.append(H/norm[:,None]);scale.extend(-m0-np.log(norm))
        types.extend((k,b) for b in rates)
    return np.vstack(mats).T,np.array(scale),types
def run(birth=False):
    neg=[];pos=[]
    for g in ['men','women','dogs']:
        t,l,h=inputs(g)
        if birth:
            row=next(z for z in csv.DictReader((P/'birth.csv').open()) if z['group']==g)
            q=float(row['q']);w=float(row['rounding_half_width'])
            t=np.r_[0,t];l=np.r_[-m.log1p(-q+w),l];h=np.r_[-m.log1p(-q-w),h]
            tests={}
        else:tests={R:obstruction(t,l,h,R) for R in range(1,81)}
        mat,scale,types=dictionary(t,l,h)
        K=np.array([a for a,b in types]);cache={}
        def solve(R):
            if R in cache:return cache[R]
            n=(K<R).sum();X=mat[:,:n]
            A=np.vstack([np.column_stack([-X/l[:,None],np.zeros(len(t))]),np.column_stack([X/h[:,None],-np.ones(len(t))])])
            res=linprog(np.r_[np.zeros(n),1.],A_ub=A,b_ub=np.r_[-np.ones(len(t)),np.zeros(len(t))],method='highs-ds')
            if not res.success:raise RuntimeError(res.message)
            F=max(1.,m.sqrt(res.fun));terms=[]
            for j in np.where(res.x[:-1]>0)[0]:
                k,b=types[j];s=scale[j]+m.log(res.x[j]/F)
                e=int(m.floor(s/m.log(10)))
                terms.append([k,f'{b:.7f}',f'{m.exp(s-e*m.log(10)):.15g}e{e}'])
            cache[R]=F,terms
            return cache[R]
        for tol in ([1.02,1.05] if birth else tols):
            forbidden=max([r for r,(v,arg) in tests.items() if v>tol]+[0])
            if forbidden:
                v,arg=tests[forbidden];neg.append([g,tol,forbidden,*arg])
            lo=0;hi=180
            while hi-lo>1:
                mid=(lo+hi)//2
                if solve(mid)[0]<tol-1e-7:hi=mid
                else:lo=mid
            F,terms=solve(hi)
            print(g,tol,forbidden+1,hi,F,len(terms),flush=True)
            if F<tol:
                for term in terms:pos.append([g,tol,*term])
    if not birth:write('lower_witnesses.csv','group tolerance R start_index stride coefficients',neg)
    write('birth_witnesses.csv' if birth else 'upper_witnesses.csv','group tolerance k beta weight',pos)
if __name__=='__main__':run();run(True)

