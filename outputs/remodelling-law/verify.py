"""Independent deterministic calculation at t=1 for one type of route."""
from model import *
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import expm_multiply
def cutoff(a):
 n=int(a)+1
 while n-a+n*m.log(a/n)>m.log(1e-14):n+=1
 return n-1
def check(tag):
 (r,s,w),=cases[tag][0]
 a=r/w;b=s/w;D=cutoff(a);J=cutoff(b)
 d,j=np.indices((D+1,J+1)).reshape(2,-1)
 i=np.arange(len(d));k=nu0*(1-w)**(d+j)
 row=np.r_[i,i[d>0]-J-1,i[j<J]+1]
 col=np.r_[i,i[d>0],i[j<J]]
 z=np.r_[-a-b-k,np.full(D*(J+1),a),np.full((D+1)*J,b)]
 A=coo_matrix((z,(row,col)),shape=(i.size,i.size)).tocsr()
 y=expm_multiply(A,(j==0).astype(float))
 S=y[d==0].sum();h=y[d==0]@k[d==0]/S
 B=bounds(tag,1.);assert B['lo']<=h<=B['mean'] and S>=B['Sbase']-1e-12
 with (O/'paths.csv').open() as f:
  result=next(r for r in csv.DictReader(f) if r['graph']==tag and float(r['t'])==1)
 assert abs(float(result['S'])-S)<5*float(result['seS'])
 assert abs(float(result['h'])-h)<5*float(result['seH'])
 return dict(tag=tag,D=D,J=J,S=S,h=h,ratio=h/B['mean'])
if __name__=='__main__':
 rows=[check(tag) for tag in ['one','many']]
 save('independent.csv',rows)
 for row in rows:print(row)

