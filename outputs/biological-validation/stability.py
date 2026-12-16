"""Refit after deleting one of five sets of training clusters, or one plant block."""
from model import *
import pandas as pd,sys,hashlib
from pathlib import Path
D=Path(__file__).resolve().parent
p=pd.read_csv(Path(sys.argv[1])/'pairs.csv')
r=pd.read_csv(D/'rates.csv').query("model=='full'").set_index('species')
rows=[]
for s,b in p[p.train].groupby('species'):
    keys=sorted(b.cluster.unique(),key=lambda x:hashlib.sha256(x.encode()).digest())
    groups=b.cluster.map({k:i%5 for i,k in enumerate(keys)})
    fields=['a1','a2','a3','d1','d2','d3']+['B%d%d'%(i+1,j+1) for i,j in links]
    for fold in sorted(groups.unique()):
        h=b[groups!=fold]
        t,n=cells(h)
        scale=np.median(h.dt)
        start=np.r_[r.loc[s,fields].to_numpy(float)*scale,r.loc[s,'gamma']]
        bounds=[(1e-5,15.)]*6+[(0.,15.)]*6+[(-3.,3.)]
        fits=[minimize(objective,x,args=(t/scale,n),jac=True,method='L-BFGS-B',bounds=bounds,
                  options={'maxiter':600,'ftol':1e-12,'gtol':1e-7,'maxls':45}) for x in [start,np.r_[[.25]*6,[.05]*6,0.]]]
        m=min(fits,key=lambda v:v.fun)
        B=np.zeros((3,3))
        for ij,val in zip(links,m.x[6:12]):B[ij]=val
        lam=np.linalg.eigvals(B-np.diag(m.x[3:6])).real.max()/scale
        rows.append(dict(species=s,fold=fold,pairs=len(h),success=m.success,lam=lam,gamma=m.x[12]))
pd.DataFrame(rows).to_csv(D/'stability.csv',index=False)

