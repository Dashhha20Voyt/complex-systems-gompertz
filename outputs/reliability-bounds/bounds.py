from pathlib import Path
import numpy as np,pandas as pd,itertools
from scipy.integrate import solve_ivp
from scipy.linalg import expm
O=Path(__file__).resolve().parent
def check(n,kind,rng,case):
 X=np.array(list(itertools.product([0,1],repeat=n)));m=len(X)
 # f is a monotone Boolean function of failed components.
 if kind=='series':f=X.any(1)
 elif kind=='parallel':f=X.all(1)
 elif kind=='threshold':f=X.sum(1)>=max(1,n//2)
 else:
  cuts=rng.random((n,n))<.42
  for i in range(n):cuts[i,rng.integers(n)]=True
  f=(X@cuts.T==cuts.sum(1)).any(1)
 f=f.astype(float);p=rng.uniform(.06,.85,n)
 a=rng.uniform(.01,1.3,n);b=rng.uniform(.01,1.4,n);v0=rng.uniform(.04,1.6)
 ii,jj=np.where(X==0);kk=ii+2**(n-1-jj)
 def rates(t):return a*(1+.65*np.sin(1.7*t+np.arange(n))),b*(1+.7*np.cos(t)),v0*(1+.7*np.sin(.8*t))
 def dist(p):return np.prod(np.where(X,p,1-p),axis=1)
 def rhs(t,u):
  a,b,v=rates(t);w=u[:m];flux=w[ii]*a[jj]-w[kk]*b[jj]
  dw=np.bincount(kk,weights=flux,minlength=m)-np.bincount(ii,weights=flux,minlength=m)-v*f*w
  lo,hi=u[m:].reshape(2,n)
  return np.r_[dw,a*(1-lo)-b*lo-v*lo*(1-lo),a*(1-hi)-b*hi]
 sol=solve_ivp(rhs,[0,4],np.r_[dist(p),p,p],t_eval=np.linspace(0,4,81),method='DOP853',rtol=2e-11,atol=2e-14)
 assert sol.success
 out=[]
 for t,u in zip(sol.t,sol.y.T):
  w=u[:m];lo,hi=u[m:].reshape(2,n);v=rates(t)[2]
  c=w[kk]/(w[ii]+w[kk]);err=max(0.,max(lo[jj]-c),max(c-hi[jj]))
  l=v*(dist(lo)@f);h=v*(w@f)/w.sum();r=v*(dist(hi)@f)
  assert max(l-h,h-r,err)<2e-8,(case,t,l,h,r,err,w.min())
  # Conditional pivotal probabilities and signed contributions to dQ/dt.
  aa,bb,_=rates(t);dv=.56*v0*np.cos(.8*t)
  q=h/v;ql=l/v;qu=r/v
  fv=f[kk]-f[ii]
  derivative=(fv@(aa[jj]*w[ii]-bb[jj]*w[kk]))/w.sum()-v*q*(1-q)
  dw=rhs(t,u)[:m];assert abs(derivative-(dw@f-q*dw.sum())/w.sum())<1e-10
  lower=upper=0.
  pl,pu=dist(lo),dist(hi)
  for j in range(n):
   a0=ii[jj==j];a1=kk[jj==j]
   dl=pl[a0]+pl[a1];du=pu[a0]+pu[a1]
   left=max(0.,dl@f[a1]-du@f[a0]);right=max(left,min(1.,du@f[a1]-dl@f[a0]))
   rates_i=[aa[j]-(aa[j]+bb[j])*p for p in (lo[j],hi[j])]
   corners=[x*y for x in (left,right) for y in rates_i]
   lower+=min(corners);upper+=max(corners)
  qm=np.clip(.5,ql,qu)
  lower-=v*qm*(1-qm);upper-=v*min(ql*(1-ql),qu*(1-qu))
  exact=dv*q+v*derivative
  lower=v*lower+min(dv*ql,dv*qu);upper=v*upper+max(dv*ql,dv*qu)
  assert lower-2e-8<=exact<=upper+2e-8
  out.append(dict(case=case,n=n,graph=kind,t=t,low=l,h=h,high=r,error=err,dh=exact,dlo=lower,dhi=upper,sign=int(lower>1e-8)-int(upper< -1e-8)))
 return out
def block(n,t):
 p=.7;a=1.5;b=.1;v=.12/n;beta=(a*(1-p)-b*p)/p
 from scipy.stats import binom
 w=binom.pmf(np.arange(n+1),n,p);L=np.zeros((n+1,n+1))
 for j in range(n+1):
  if j<n:L[j,j+1]=(n-j)*a/n
  if j>0:L[j,j-1]=j*b/n
  L[j,j]=-L[j].sum()
 L[-1,-1]-=v
 w=w@expm(t*L);ratio=w[-1]/w.sum()/p**n
 top=np.exp(beta*t);E=v*t+(a+b+beta)*beta*t*t/(2*n)
 assert top*np.exp(-E)-1e-10<=ratio<=top+1e-9
 return dict(n=n,t=t,exact=ratio,low=top*np.exp(-E),high=top,log_error_bound=E)
if __name__=='__main__':
 rng=np.random.default_rng(413)
 z=pd.DataFrame(r for i in range(80) for r in check(2+(i//4)%5,['series','parallel','threshold','cuts'][i%4],rng,i))
 z.to_csv(O/'exact_checks.csv',index=False)
 print('Cases, time points, largest conditional violation',z.case.nunique(),len(z),z.error.max())
 b=pd.DataFrame(block(n,t) for n in [4,8,12,24,48] for t in np.linspace(0,2,81))
 b.to_csv(O/'gompertz.csv',index=False);print(b[np.isclose(b.t,1.7)].to_string(index=False))
 print(z[z.t>0].groupby(['graph','sign']).size())



