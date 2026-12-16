import numpy as np, csv,math as m
ds=list(csv.DictReader(open('outputs/overlap-law/observed.csv')))
for g in ['men','women','dogs']:
 d=[z for z in ds if z['group']==g]
 t,q,w=[np.array([float(z[k]) for z in d]) for k in ['age','q','rounding_half_width']]
 l,h=-np.log1p(-q+w),-np.log1p(-q-w)
 for sz in ['triple','all']:
  best={}
  for R in range(1,151):
   opts=[]
   for n in range(2,3 if sz=='triple' else 8):
    for step in range(1,1+12//(2*n-2)):
     for i in range(13-(2*n-2)*step):
      ids=i+step*np.arange(2*n-1)
      a,b=l[ids]*(t[ids[0]]/t[ids])**(R-1),h[ids]*(t[ids[0]]/t[ids])**(R-1)
      A=((a+b)/2)[np.add.outer(np.arange(n),np.arange(n))];D=1/np.sqrt(A.diagonal())
      eig,v=np.linalg.eigh(A*np.outer(D,D))
      for j in np.nonzero(eig<0)[0]:
       vec=v[:,j]*D;c=np.convolve(vec,vec)
       plus=np.maximum(c,0)@b;minus=np.maximum(-c,0)@a
       if minus>plus:opts.append((m.sqrt(minus/plus),i,step,n,vec))
   if not opts:break
   best[R]=max(opts,key=lambda x:x[0])
  print(g,sz,R-1,[(k,round(v[0],5),v[1:4]) for k,v in best.items() if k<6 or k in [10,20,30,40,R-1]])
  if best:print(best[R-1])

