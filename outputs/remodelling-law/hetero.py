"""Two types of mandatory repairable blocks, no external shock process."""
from model import *
def family(n,g,t):
 j=np.arange(n);p=.2
 Q=np.zeros((n+1,n+1))
 Q[j,j]=-(n-j)*p-j*(1-p);Q[j+1,j]=(n-j)*p;Q[j[1:]-1,j[1:]]=j[1:]*(1-p)
 v=expm(Q*(g*t))[:,0]
 return m.log1p(-v[n]),g*p*v[n-1]/v[:-1].sum()
def make():
 out=[]
 for n in [8,32,128]:
  for x in np.linspace(-4,4,41):
   H=0;h=0;L=0;l=0;counts=[]
   for g in [m.log(2),m.log(16)]:
    f=-m.expm1(-g)
    B=g*n*.2**n*(1-.2*f)*f**(n-1)
    M=round(.5*n/B);counts.append(M)
    logS,k=family(n,g,1+x/n)
    H-=M*logS;h+=M*k/n
    b=g/m.expm1(g);z=.5*m.exp(b*x)
    L+=z/b;l+=z
   out.append(dict(n=n,x=x,M1=counts[0],M2=counts[1],hazard=h,limitHazard=l,S=m.exp(-H),limitS=m.exp(-L)))
  a=[r for r in out if r['n']==n];print(n,max(abs(r['S']-r['limitS']) for r in a),max(abs(r['hazard']/r['limitHazard']-1) for r in a),a[20])
 save('heterogeneous.csv',out)
if __name__=='__main__':make()

