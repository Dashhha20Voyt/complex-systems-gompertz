from extract import *
from fractions import Fraction as Q
import math
z=pd.read_csv(O/'matrices.csv')
m=z[(z.kind=='Individual')&(z.t==5)&(z.n>=2)]
c=pd.read_csv(O/'comparison.csv');c=c[(c['mode']=='all')&(c.eps==.02)].set_index('id')
def positive(A,B,C):
 # Is a quadratic positive somewhere on [0,1]?
 if max(C,A+B+C)>0:return True
 return A<0 and 0<B< -2*A and 4*A*C<B*B
def exists(S,sign):
 for i,j in itertools.combinations(range(len(S[0])),2):
  a=S[5][i]-S[5][j];b=S[5][j];u=S[1][i]-S[1][j];v=S[1][j]-sign*Q(1,100)
  if positive(sign*a*u,sign*(a*v+b*u-S[6][i]+S[6][j]),sign*(b*v-S[6][j])):return True
 return False
def grid(S,W):
 # Independent necessary conditions from 101 mixtures on each edge.
 i,j=np.triu_indices(S.shape[1],1);p=np.linspace(0,1,101)
 V=(S[:,i,None]*p+S[:,j,None]*(1-p)).reshape(7,-1)
 x=V[1];y=V[2:];t=np.arange(2,7)
 mask=(x>0)&(x<1)
 if np.any(abs(y[:,~mask]-x[~mask])>.02+1e-12):return False
 with np.errstate(divide='ignore',invalid='ignore'):
  lo=(np.log(np.minimum(1,y[:,mask]+.02+1e-12))/np.log(x[mask])).max(1,initial=0)
  hi=(np.log(np.maximum(0,y[:,mask]-.02-1e-12))/np.log(x[mask])).min(1,initial=np.inf)
 def power(r):return t**np.log2(1+r) if W else (np.cumsum(r**np.arange(6)))[1:]
 if np.any(power(2)<lo):return False
 l,h=.25,2.
 for _ in range(49):
  v=(l+h)/2
  if np.all(power(v)>=lo):h=v
  else:l=v
 return np.all(power(h)<=hi+1e-10)
extra=0
for row in m.itertuples():
 S=json.loads(row.survival,parse_float=Q,parse_int=Q)
 assert exists(S,1)==(row.hi>1) and exists(S,-1)==(row.lo< -1)
 for w,col in [(False,'gLow'),(True,'wLow')]:
  result=grid(np.array(S,float),w);exact=pd.notna(c.loc[row.id,col])
  assert not exact or result
  extra+=int(result!=exact)
print('Exact rational threshold checks on serialized survival values:',len(m),'matrices, both directions.')
print('Grid discrepancies for shape compatibility at 0.02:',extra,'of',2*len(m))
p=c[(c.db=='plant')&(c.gLow>1)]
assert len(p)==19 and (p.wLow>1).all()
assert (c.loc[m[m.db=='plant'].id].label=='neither').sum()==879
print('All 19 increasing Gompertz cases excluding constant risk also allow increasing Weibull.')
print('Checks passed.')

