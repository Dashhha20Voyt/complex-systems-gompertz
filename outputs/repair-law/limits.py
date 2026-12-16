"""Identical blocks. Time in units 1/(failure rate + repair rate)."""
from net import *
from scipy.optimize import brentq
from scipy.special import exp1
from decimal import Decimal as D, localcontext
def params(n,reg):
 with localcontext() as ctx:
  ctx.prec=300
  unit=D(n)*D('.8')*D('.2')**n
  target={'plateau':1/D(n),'middle':D(1),'growth':(D('.35')*n).exp()}[reg]
  M=round(target/unit);A=float(M*unit)
  return M,A,float(unit)
def shift(n,A,reg):
 if reg=='middle':return m.log(n),1.
 if reg=='plateau':return m.log(n),A
 def t(b):return m.log1p((n-1)/b)
 def fun(b):return m.log(b)+(n-1)*m.log1p(b/(n-1))-m.log(A)-m.log1p(.25*m.exp(-t(b)))
 b=brentq(fun,1e-14,max(A,10.) if A<1000 else 10.*n)
 return t(b),b
def calc(n,times):
 # Uniformization of the backward equation for density relative to product equilibrium.
 # The last coordinate integrates v[n-1], avoiding subtraction of nearly equal probabilities.
 j=np.arange(n);p=.2;u=.8
 pi=np.array([m.comb(n,i)*p**i*u**(n-i) for i in range(n)])
 a=(n-j)*p/n;d=j*u/n;stay=1-a-d
 V=np.zeros(n+1);V[0]=1/pi[0]
 end=max(times)
 N=int(n*end+22*m.sqrt(n*end+1)+4*n+100)
 # Keep only neighborhoods of each Poisson mode to avoid a large dense matrix.
 result=np.zeros((len(times),n+1));times=np.array(times);z=n*times
 logz=np.log(np.maximum(z,1e-300))
 for k in range(N+1):
  ix=np.flatnonzero(abs(z-k)<=22*np.sqrt(z+1)+4*n+90)
  weight=np.exp(-z[ix]+k*logz[ix]-m.lgamma(k+1))
  result[ix]+=weight[:,None]*V
  W=V.copy();W[:n]=stay*V[:n];W[:n-1]+=a[:-1]*V[1:n];W[1:n]+=d[1:]*V[:n-1];W[n]+=V[n-1]/n;V=W
 return result,pi
def main():
 rows=[]
 for n in [8,32,128]:
  for reg in ['plateau','middle','growth']:
   M,A,unit=params(n,reg);t,b=shift(n,A,reg)
   grid=np.linspace(0,2.5,26) if reg=='plateau' else np.linspace(-2,2,41)
   xs=np.array([x for x in grid if t+x/b>=0]);ts=t+xs/b
   V,pi=calc(n,ts)
   if n<=32:
    j=np.arange(n);G=np.zeros((n+1,n+1))
    G[j,j]=-(n-j)*.2-j*.8;G[j[:-1],j[:-1]+1]=(n-j[:-1])*.2;G[j[1:],j[1:]-1]=j[1:]*.8;G[n,n-1]=1.
    for i in [0,len(ts)//2,-1]:
     y=expm(G*ts[i])[:,0]/pi[0]
     assert np.allclose(y[-2:],V[i,-2:],rtol=3e-10,atol=1e-220)
   for x,time,v in zip(xs,ts,V):
    loss=unit*v[-1];alive=v[:-1]@pi
    assert abs(alive+loss-1)<2e-9
    S=m.exp(A*m.log1p(-loss)/unit);h=A*v[n-1]/alive/b
    H={'plateau':x,'middle':exp1(m.exp(-x)),'growth':m.exp(x)}[reg]
    hlim={'plateau':1.,'middle':m.exp(-m.exp(-x)),'growth':m.exp(x)}[reg]
    rows.append(dict(n=n,regime=reg,M=M,A=A,center=t,scale=b,x=x,time=time,S=S,limitS=m.exp(-H),hazardX=h,limitHazardX=hlim))
   R=[r for r in rows if r['n']==n and r['regime']==reg]
   print(n,reg,'M',f'{M:.4g}','center',round(t,4),'scale',round(b,4),'max abs S error',round(max(abs(r['S']-r['limitS']) for r in R),6),flush=True)
 save('limits.csv',rows)
if __name__=='__main__':main()

