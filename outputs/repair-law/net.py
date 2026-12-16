"""Reproduce the finite-network calculations. Python 3, numpy, scipy."""
from pathlib import Path
import math as m, numpy as np, itertools as it,csv,os
from scipy.linalg import expm,eigh
O=Path(__file__).resolve().parent
def save(name,rows):
 with (O/name).open('w',newline='',encoding='utf8') as f:
  w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
def bits(x,n):return [j for j in range(n) if x>>j&1]
def minimal(bad,n):
 return tuple(x for x in range(1,2**n) if bad(x) and all(not bad(x^(1<<i)) for i in bits(x,n)))
class Net:
 def __init__(self,C,l,u):
  self.C=C;self.l=l=np.array(l,float);self.u=u=np.array(u,float);self.n=n=len(l)
  self.g=l+u;self.p=l/self.g
  live=[x for x in range(1<<n) if all(x&c!=c for c in C)]
  self.live=live;ix={x:i for i,x in enumerate(live)};N=len(live)
  Q=np.zeros((N,N));k=np.zeros(N);pi=np.ones(N)
  for j,x in enumerate(live):
   for i in range(n):
    z=x^(1<<i);broken=x>>i&1
    rate=u[i] if broken else l[i]
    pi[j]*=self.p[i] if broken else 1-self.p[i]
    Q[j,j]-=rate
    if z in ix:Q[ix[z],j]+=rate
    else:k[j]+=rate
  assert np.max(abs(Q.sum(0)+k))<1e-10
  self.Q=Q;self.k=k;self.pi=pi/pi.sum();s=np.sqrt(self.pi)
  A=Q*s[None,:]/s[:,None];assert np.max(abs(A-A.T))<1e-9
  ev,V=eigh(A);v=abs(V[:,-1])*s;self.plateau=k@v/v.sum()
  self.cuts=[(i,bits(c^(1<<i),n)) for c in C for i in bits(c,n)]
 def bound(self,t):
  g=min(self.g);q=self.p*(-np.expm1(-self.g*t))
  B=0.;L=0.
  for i,J in self.cuts:
   v=self.l[i]*m.prod(q[j] for j in J);B+=v
   L+=v*m.prod(1-q[j] for j in range(self.n) if j not in J)
  penalty=max(self.k)*min(t,(1+m.log(self.n))/g)
  return max(0.,L-penalty*B),B
 def exact(self,t):
  w=expm(t*self.Q);v=w[:,0];s=v.sum();h=self.k@v/s
  y=w@self.pi;he=self.k@y/y.sum()
  lo,b=self.bound(t)
  assert lo-1e-12*max(1,b)<=h<=b+1e-12*max(1,b)
  return dict(t=t,h=h,S=s,equilibrium=he,lower=lo,B=b)
def graphs():
 # Physical links 0..3. An extra independent cause, bit 4, removes
 # links 0 and 2, one on each branch of A.
 def bad(x,tag):
  if tag=='shock' and x&16:x|=5
  if tag in ['A','shock']:return bool(x&3 and x&12)
  if tag=='B':return (x&3)==3 or (x&12)==12
  if tag=='C':return (x&15)==15
 for tag in ['A','B','C','shock']:
  n=5 if tag=='shock' else 4
  yield tag,minimal(lambda x:bad(x,tag),n)
def examples():
 curves=[];res=[]
 for tag,C in graphs():
  for u in [4.,49.,499.]:
   n=5 if tag=='shock' else 4
   net=Net(C,[1.]*4+([.003] if n==5 else []),[u]*n)
   tau=1/(u+1);z=net.exact(5*tau);lo,b=net.bound(1e6)
   res.append(dict(graph=tag,cuts=str(C),repair=u,plateau=net.plateau,Binf=b,lowerInf=lo,death5=1-z['S'],h5=z['h'],eq0=net.pi@net.k))
   assert lo-1e-11<=net.plateau<=b+1e-11
   for x in np.linspace(0,7,141):
    a=net.exact(x*tau);curves.append(dict(graph=tag,repair=u,x=x,**a))
    if tag=='B':
     # Two independent series blocks. One block has decay rates a,b.
     b=(3+u+m.sqrt((3+u)**2-8))/2;d=2/b
     e=m.exp(-(b-d)*x*tau)
     assert abs(a['h']-2*d*b*(1-e)/(b-d*e))<2e-12
   if tag=='shock':
    v=[r for r in curves if r['graph']=='A' and r['repair']==u]
    assert max(abs(j['h']-i['h']-.003) for i,j in zip(v,curves[-141:]))<2e-12
 save('examples.csv',res);save('curves.csv',curves)
 for r in res:print(r['graph'],r['repair'],*[f"{r[k]:.7g}" for k in ['plateau','Binf','lowerInf','death5','eq0']])
def antichains(pool):
 while pool:
  a,*pool=pool
  yield (a,)
  for tail in antichains([b for b in pool if a&b!=a]):yield (a,)+tail
def catalogue():
 n=5;maps=[tuple(sum(1<<p[j] for j in bits(x,n)) for x in range(32)) for p in it.permutations(range(n))]
 seen=set();rows=[];rng=np.random.default_rng(815)
 for C in antichains(list(range(1,32))):
  if C in seen:continue
  orbit={tuple(sorted(f[x] for x in C)) for f in maps};seen.update(orbit)
  for regime in ['fast','slow','unequal']:
   l=np.ones(n);u=np.full(n,199. if regime=='fast' else 2.)
   if regime=='unequal':l=rng.uniform(.1,2,n);u=rng.uniform(30,300,n)
   net=Net(C,l,u);r=min(c.bit_count() for c in C)
   grid=np.geomspace(.04,18,24)/min(net.g)
   a=[net.exact(t) for t in grid]
   assert max(np.diff([z['equilibrium'] for z in a]))<2e-10
   lo,b=net.bound(1e6)
   assert lo-1e-9*b<=net.plateau<=b*(1+1e-9)
   err=max(1-z['h']/z['B'] for z in a)
   rows.append(dict(cuts=str(C),orbit=len(orbit),regime=regime,fail=str(l.tolist()),repair=str(u.tolist()),r=r,relevant=int(np.bitwise_or.reduce(C))==31,plateau=net.plateau,Binf=b,lowerInf=lo,maxGap=err))
 assert len(seen)==7579
 save('catalogue.csv',rows)
 for k in ['fast','slow','unequal']:
  R=[r for r in rows if r['regime']==k]
  print(k,len(R),sum(r['relevant'] for r in R),sum(r['orbit'] for r in R if r['relevant']),max(r['maxGap'] for r in R),max(1-r['lowerInf']/r['Binf'] for r in R))
if __name__=='__main__':examples();catalogue();print('All checks passed.')

