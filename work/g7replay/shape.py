from extract import *
# Descriptive extension after the primary analysis. All starts share the growth rate.
def envelope(S,weibull=False):
 x=S[1];y=S[2:];i,j=np.triu_indices(len(x),1)
 keep=x[i]!=x[j];i=i[keep];j=j[keep]
 dx=x[i]-x[j];dy=y[:,i]-y[:,j];slope=dy/dx
 def errors(r):
  b=np.cumsum(r**np.arange(len(S)-1))[1:,None]
  if weibull:b=(np.arange(2,len(S))**np.log2(1+r))[:,None]
  z=y-x**b
  lo=z.min();hi=z.max()
  if len(i):
   root=(np.maximum(slope,0)/b)**(1/(b-1))
   w=np.clip((root-x[j])/dx,0,1)
   hi=max(hi,(y[:,j]+w*dy-np.maximum(0,x[j]+w*dx)**b).max())
  return float(lo),float(hi)
 return errors
def interval(err,eps,start=1.,end=2.):
 lo,hi=err(start);L,H=err(end)
 if hi>eps+1e-12 or L< -eps-1e-12:return np.nan,np.nan
 def bis(test):
  a,b=start,end
  for _ in range(40):
   v=(a+b)/2
   if test(err(v)):b=v
   else:a=v
  return (a+b)/2
 a=start if lo>=-eps-1e-12 else bis(lambda e:e[0]>=-eps-1e-12)
 b=end if H<=eps+1e-12 else bis(lambda e:e[1]>eps+1e-12)
 return (a,b) if a<=b+2e-12 else (np.nan,np.nan)
def run():
 z=pd.read_csv(O/'matrices.csv');out=[]
 for r in z[(z.t==5)&(z.kind=='Individual')&(z.n>=2)].itertuples():
  S=np.array(json.loads(r.survival));err=envelope(S)
  q=1-S[1:]/S[:-1]
  edges=[bounds(S[t+1]/S[t],q[t+1],q[t]) for t in range(5)]
  # Reweight the initial mixture to the distribution of its surviving origin groups at t.
  mono=(np.any((np.diff(q,axis=0)>=-1e-11).all(0)&(q[5]-q[0]>.01)) and np.any((np.diff(q,axis=0)<=1e-11).all(0)&(q[5]-q[0]<-.01)))
  for v in [1.,2**.2,2.]:
   lo,hi=err(v);w=rng.dirichlet(np.ones(r.n),150).T
   h=S[2:]@w-(S[1]@w)**np.cumsum(v**np.arange(6))[1:,None]
   assert h.min()>=lo-1e-10 and h.max()<=hi+1e-10
  for eps in [.01,.02,.05]:
   a,b=interval(err,eps);ok=np.isfinite(a)
   if ok:
    for v in [a,b,(a+b)/2]:assert max(map(abs,err(v)))<=eps+1e-8
   const=max(map(abs,err(1.)))<=eps+1e-12
   assert const==(ok and a==1.)
   out.append(dict(id=r.id,db=r.db,species=r.species,form=r.form,eps=eps,minRatio=a,maxRatio=b,compatible=ok,constant=const,requiresGrowth=ok and not const,fast=ok and b>=2**.2,exampleMonotone=mono,opposite=r.lo< -1 and r.hi>1,allUp=min(x[0][0] for x in edges)>=-1e-11,allDown=max(x[1][0] for x in edges)<=1e-11,errConstant=max(map(abs,err(1.))),errDoubling5=max(map(abs,err(2**.2)))))
 d=pd.DataFrame(out);d.to_csv(O/'shape.csv',index=False)
 print(d.groupby(['db','eps'])[['compatible','constant','requiresGrowth','fast','exampleMonotone','allUp','allDown']].sum().to_string())
 print(d[(d.form=='Tree')&(d.eps==.02)][['compatible','constant','requiresGrowth','fast','exampleMonotone']].sum())
 print(d[(d.id==247375)&(d.eps==.02)].to_string(index=False))
if __name__=='__main__':run()

