from pathlib import Path
import pandas as pd,numpy as np,sys
D=Path(__file__).resolve().parent;C=Path(sys.argv[1])
a=pd.concat([pd.read_csv(C/f,low_memory=False) for f in ['pred27.csv','labels27.csv']],axis=1)
# A single missing month 3 record belongs to a plant alive the next month.
a.loc[(a.model=='rosettes')&(a.time==3)&a.y.isna(),'y']=0
def stats(v):
    u=v.dropna(subset='y')
    return dict(n=len(u),dead=u.y.sum(),obs=u.y.mean(),pred=u.pred.mean(),bias=(u.pred-u.y).mean(),brier=((u.pred-u.y)**2).mean(),low=v.y.sum()/len(v),all_pred=v.pred.mean())
rows=[];bins=[];curves=[]
for (sp,m,s,g,mode),v in a.groupby(['species','model','retention','group','mode']):
    key=dict(species=sp,model=m,retention=s,group=g,mode=mode)
    last=v[v.time==v.time.max()].copy()
    rows.append(dict(**key,**stats(last)))
    if m=='rosettes':last['bin']=last.age
    else:last['bin']=pd.qcut(last.age if m=='crown' else last.x,4,labels=False,duplicates='drop')+1
    for b,h in last.groupby('bin'):bins.append(dict(**key,bin=b,**stats(h)))
    if m in ['rosettes','area']:
        prev=[0,0]
        for time,h in v.groupby('time'):
            z=stats(h);curves.append(dict(**key,time=time,**z,step_obs=(z['obs']-prev[0])/(1-prev[0]),step_pred=(z['pred']-prev[1])/(1-prev[1])))
            prev=[z['obs'],z['pred']]
r=pd.DataFrame(rows);b=pd.DataFrame(bins)
for name,v in [('systems',r),('groups',b),('curves',pd.DataFrame(curves))]:v.to_csv(D/(name+'.csv'),index=False)
old=pd.read_csv(D/'old_scores.csv')
for v in r[r['mode']=='base'].itertuples():
    h=old[(old.species==v.species)&(old.model==v.model)&(old.group==v.group)].iloc[0]
    assert np.allclose([h.pred,h.observed,h.brier],[v.pred,v.obs,v.brier],atol=1e-10)
tot=[]
for (m,s,g,mode),v in r.groupby(['model','retention','group','mode']):
    z=b[(b.model==m)&(b.retention==s)&(b.group==g)&(b['mode']==mode)]
    w=z.groupby('species')[['obs','pred']]
    delta=w.last()-w.first()
    tot.append(dict(model=m,retention=s,group=g,mode=mode,n=v.n.sum(),obs=np.average(v.obs,weights=v.n),pred=np.average(v.pred,weights=v.n),brier=np.average(v.brier,weights=v.n),mae=v.bias.abs().mean(),same_sign=(delta.obs*delta.pred>0).sum(),below=(v.all_pred<v.low).sum()))
t=pd.DataFrame(tot);t.to_csv(D/'total.csv',index=False)
print(t.round(5).to_string(index=False))

