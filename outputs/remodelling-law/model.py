"""Ageing of networks with route turnover. All examples are synthetic."""
from pathlib import Path
import math as m,csv,numpy as np
from scipy.integrate import quad,solve_ivp
from scipy.linalg import expm
from scipy.optimize import brentq
O=Path(__file__).resolve().parent
def save(name,rows):
 with (O/name).open('w',newline='',encoding='utf8') as f:
  w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
nu0=4*m.exp(5)/m.expm1(4)
# (initial effective reserve, final reserve, per-route probability)
cases={'one':([(5,1,.25)],nu0),'many':([(5,1,.25/16)],nu0),
       'parallel':([(5,1,.02),(1,3,.02)],2.),'series':([(5,1,.02),(1,3,.02)],2.)}
def R(a,b,t):return a+(b-a)*t
def prob(tag,z):
 if len(z)==1:return z[0]
 x,y=z
 return x+y-x*y if tag=='series' else x*y
def mean(tag,t):
 groups,nu=cases[tag]
 return nu*prob(tag,[m.exp(-R(a,b,t)) for a,b,w in groups])
def corr(tag,s,t):
 groups,nu=cases[tag]
 pairs=[]
 for a,b,w in groups:
  x=m.exp(-R(a,b,s));y=m.exp(-R(a,b,t));z=x*y*m.exp(w*(a*(1-t)+b*s))
  pairs.append((x,y,z))
 if tag=='series':
  x,y,z=pairs[0];u,v,w=pairs[1]
  joint=1-(1-x)*(1-u)-(1-y)*(1-v)+(1-x-y+z)*(1-u-v+w)
 else:joint=m.prod(q[2] for q in pairs)
 return nu**2*joint/(mean(tag,s)*mean(tag,t))-1
def bounds(tag,t):
 M=quad(lambda u:mean(tag,u),0,t,epsabs=1e-13)[0]
 E=m.exp(M)*quad(lambda s:mean(tag,s)*corr(tag,s,t),0,t,epsabs=1e-12)[0]
 assert E>=-1e-12
 g=mean(tag,t)
 return dict(t=t,mean=g,M=M,Sbase=m.exp(-M),E=E,lo=g*max(0.,1-E))
def gate():
 rows=[]
 # State order: protected, exposed. Half in each state initially.
 for c in [0.,.1,2.,20.]:
  Q=np.array([[-c,c],[c,-c-2.]])
  for t in np.linspace(0,3,121):
   v=expm(Q*t)@np.array([.5,.5]);h=2*v[1]/v.sum()
   if c==0:assert abs(h-2/(1+m.exp(2*t)))<1e-12
   E=m.exp(t)*(t if c==0 else -m.expm1(-2*c*t)/(2*c))
   assert max(0,1-E)-1e-11<=h<=1+1e-11
   rows.append(dict(c=c,t=t,h=h,S=v.sum(),E=E))
 save('memory.csv',rows)
def batch(tag,n,grid,rng):
 # Lifetimes exactly one. Old departures and new births are independent
 # homogeneous Poisson processes on [0,1]. Integrate k between exact jumps.
 groups,nu=cases[tag];d=len(groups)
 events=[];initial=[]
 for j,(a,b,w) in enumerate(groups):
  for v,sgn in [(a,-1),(b,1)]:
   count=rng.poisson(v/w,n)
   if sgn==-1:initial.append(count)
   ix=np.repeat(np.arange(n),count)
   events.append((ix,rng.random(len(ix)),np.full(len(ix),sgn*(j+1),dtype=np.int8)))
 events.append((np.repeat(np.arange(n),len(grid)),np.tile(grid,n),np.zeros(n*len(grid),dtype=np.int8)))
 i,t,label=[np.concatenate(g) for g in zip(*events)]
 order=np.lexsort((t,i));i=i[order];t=t[order];label=label[order]
 starts=np.flatnonzero(np.r_[True,i[1:]!=i[:-1]])
 z=[]
 for j,(a,b,w) in enumerate(groups):
  change=(label==j+1).astype(int)-(label==-j-1)
  pref=np.cumsum(change)
  N=initial[j][i]+pref-(pref[starts]-change[starts])[i]
  assert N.min()>=0
  z.append(np.exp(m.log1p(-w)*N))
 k=nu*prob(tag,z)
 dt=np.diff(t,append=t[-1]);dt[np.r_[i[1:]!=i[:-1],True]]=0.
 exposure=np.r_[0.,np.cumsum(k[:-1]*dt[:-1])]
 exposure-=exposure[starts][i]
 keep=label==0
 W=np.exp(-exposure[keep].reshape(n,-1));x=k[keep].reshape(n,-1);V=x*W
 return np.array([a.sum(0) for a in [W,V,W*W,V*V,W*V,x,x*x]]),np.einsum('ij,ik->jk',x,x)
def simulate():
 rows=[];rng=np.random.default_rng(20261208);grid=np.linspace(0,1,51);n=60000
 for tag in cases:
  T=0;C=0
  for i in range(n//500):
   a,b=batch(tag,500,grid,rng);T+=a;C+=b
  W,V,WW,VV,WV,x,xx=T/n;h=V/W
  se=np.sqrt(np.maximum(0,VV-2*h*WV+h*h*WW)/(n-1))/W
  for j,t in enumerate(grid):
   q=bounds(tag,t)
   assert abs(x[j]-q['mean'])<=7*m.sqrt(max(0,xx[j]-x[j]**2)/(n-1))+1e-10
   assert q['lo']-7*se[j]-1e-10<=h[j]<=q['mean']+7*se[j]+1e-10
   rows.append(dict(graph=tag,**q,S=W[j],seS=m.sqrt(max(0,WW[j]-W[j]**2)/(n-1)),h=h[j],seH=se[j],raw=x[j],joint0=C[0,j]/n,expectedJoint0=(1+corr(tag,0,t))*mean(tag,0)*q['mean']))
  print(tag,flush=True)
  for r in rows[-51::25]:print(*[f'{r[k]:.7g}' for k in ['t','mean','E','lo','h','seH','S','Sbase']],flush=True)
 save('paths.csv',rows)
if __name__=='__main__':gate();simulate()

