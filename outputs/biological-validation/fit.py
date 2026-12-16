from model import *
from pathlib import Path
import pandas as pd,sys
D=Path(__file__).resolve().parent
cache=Path(sys.argv[1])
a=pd.read_csv(cache/'base.csv',dtype={'id':str})
p=pd.read_csv(cache/'pairs.csv')
rates=[];cal=[];pred=[];mat=[]
for s,b in a.groupby('species'):
    t=p[p.species==s]
    h=b[b.train & b.y.notna()]
    v=b[~b.train].copy()
    v['area']=np.where(v.region=='original','local','away')
    lo,hi=h.age.quantile([.25,.75])
    assert lo<hi
    v['group']=np.select([v.age<=lo,v.age>=hi],[-1,1],0)
    for name,cols in [('flat',[]),('ageonly',['age']),('count',['count']),('both',['age','count'])]:
        v[name]=simple(h,v,cols)
    v['burden']=K[v.z]
    for name,Q,row in estimate(t[t.train],t[~t.train]):
        rates.append(dict(species=s,**row))
        for k in ([1,2,3] if name=='full' else [1]):
            tag=name if k==1 else 'k'+str(k)
            w,err=calibrate(Q,k,h)
            cal.append(dict(species=s,model=tag,w=w,error=err,lo=lo,hi=hi,n=len(h),deaths=h.y.sum(),missing=int(b.train.sum()-len(h))))
            v[tag]=predict(Q,w,k,v.z,v.dt)
            if tag=='full':
                mat.append((s,Q,w))
                v['exposure']=exposure(Q,v.z,v.dt)
                v['half']=predict(Q,w,k,v.z,v.dt*(5/11 if s.startswith('Plantago') else .5))
    pred.append(v)
    print(s,round(rates[-1]['lam'],4),flush=True)
pd.DataFrame(rates).to_csv(D/'rates.csv',index=False)
pd.DataFrame(cal).to_csv(D/'calibration.csv',index=False)
pd.concat(pred).to_csv(cache/'pred.csv',index=False)
np.savez(cache/'models.npz',**{s:np.r_[Q.ravel(),w] for s,Q,w in mat})

