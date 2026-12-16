"""Independent finite calculations. Only Python 3 standard library."""
from decimal import Decimal as D,getcontext
from pathlib import Path
import math,random,csv,itertools,json
from fractions import Fraction as F
out=Path(__file__).parent
getcontext().prec=85
def write(name,rows):
 with (out/name).open('w',newline='',encoding='utf8') as f:
  w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
# Matrix entries are dual numbers (value, derivative with respect to time).
def add(a,b):return a[0]+b[0],a[1]+b[1]
def mul(a,b):return a[0]*b[0],a[0]*b[1]+a[1]*b[0]
one=(D(1),D(0));zero=(D(0),D(0))
def neg(a):return -a[0],-a[1]
def prod(A,B):
 return [[add(mul(A[i][0],B[0][j]),mul(A[i][1],B[1][j])) for j in range(2)] for i in range(2)]
def line(M,n,z,dz):
 # Each of M functions uses two adjacent shared elements and n-2 private elements.
 a=(1-z,-dz);b=(z,dz)
 c=(z**(n-2) if n>2 else D(1),(n-2)*z**(n-3)*dz if n>2 else D(0))
 A=[[a,b],[a,mul(b,add(one,neg(c)))]]
 V=[[one,zero],[zero,one]]
 while M:
  if M%2:V=prod(V,A)
  A=prod(A,A);M//=2
 s,d=add(mul(a,add(*V[0])),mul(b,add(*V[1])))
 return s,-d/s
def gav(n,t):
 v=(-D(t)/n).exp()/2;z=1-v
 return line(2**n,n,z,v/n)
def chain(M,t):
 v=(-D(t)).exp()
 return line(M,2,1-v,v)
def star(M,t):
 v=(-D(t)).exp();z=1-v
 S=v+z*v**M
 return S,(v-v**(M+1)+M*z*v**M)/S
def check_gav():
 rows=[];curves=[]
 for n in (4,8,16,32,64,128):
  S0=gav(n,0)[0];pts=[];err=0;errS=0
  for i in range(101):
   t=D(i)/50;s,h=gav(n,t);sur=s/S0
   goal=t.exp();sur0=(1-goal).exp()
   err=max(err,abs(h/goal-1));errS=max(errS,abs(sur-sur0))
   v=(-t/n).exp()/2;z=1-v;p=z**n;M=2**n;P=(1-p)**M
   H=M*z**(n-1)*v/(1-p)
   # Bounds for survival and intensity. Here each cut has at most 2 neighbors.
   assert abs(s-P)<=D(2)*M*p*z**(n-1)+D('1e-35')
   assert abs(h/H-1)*s<=2*z**(n-1)+D('1e-35')
   pts.append([float(t),float(h),float(goal),float(sur),float(sur0)])
  rows.append(dict(n=n,M=2**n,S_at_birth=float(S0),max_relative_rate_error=float(err),max_absolute_survival_error=float(errS)))
  curves.append(dict(n=n,points=pts))
 write('overlap_gompertz.csv',rows)
 return curves
def check_topology():
 rows=[];curves=[]
 for M in (10,30,100,300,1000,3000):
  a=[];b=[];e1=e2=0
  for i in range(101):
   u=D(i)*3/100
   S,h=chain(M,u/D(M).sqrt());P,k=star(M,u)
   e1=max(e1,abs(S-(-u*u).exp()));e2=max(e2,abs(P-(-u).exp()))
   a.append([float(u),float(S),float(h/D(M).sqrt())]);b.append([float(u),float(P),float(k)])
  med=[]
  for fun in [chain,star]:
   lo=D(0);hi=D(3)
   for _ in range(80):
    mid=(lo+hi)/2
    if fun(M,mid)[0]>.5:lo=mid
    else:hi=mid
   med.append(float(mid))
  rows.append(dict(M=M,chain_median=med[0],star_median=med[1],chain_error=float(e1),star_error=float(e2)))
  curves.append(dict(M=M,chain=a,star=b,med=med))
 write('topology.csv',rows)
 return curves
def exact_checks():
 rng=random.Random(137);count=0
 for n in range(3,10):
  for rep in range(16):
   k=rng.randint(2,min(4,n-1));pool=list(itertools.combinations(range(n),k))
   sets=[set(c) for c in rng.sample(pool,rng.randint(1,min(11,len(pool))))]
   M=len(sets);z=F(rng.randint(1,9),10);v=1-z
   alive=[True]*(1<<n)
   masks=[sum(1<<j for j in c) for c in sets]
   for state in range(1<<n):alive[state]=not any((state&m)==m for m in masks)
   S=F();flux=F()
   for state in range(1<<n):
    if not alive[state]:continue
    j=state.bit_count();p=z**j*v**(n-j);S+=p
    flux+=p*sum(not alive[state|(1<<i)] for i in range(n) if not state&(1<<i))
   A=M*k*z**(k-1)*v/(1-z**k)
   R=max(sum((z**len(b-a) for b in sets if b!=a and a&b),F()) for a in sets)
   assert abs(S-(1-z**k)**M)<=M*z**k*R
   assert abs(flux-A*S)<=A*R
   count+=1
 return count
if __name__=='__main__':
 data=dict(gav=check_gav(),topology=check_topology(),rational_checks=exact_checks())
 (out/'curves.json').write_text(json.dumps(data),encoding='utf8')
 print('exact checks:',data['rational_checks'])
 for n in ['overlap_gompertz.csv','topology.csv']:print((out/n).read_text())

