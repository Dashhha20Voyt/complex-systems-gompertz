from pathlib import Path
import pandas as pd,numpy as np,sys
from scipy.stats import rankdata
C=Path(sys.argv[1]);D=Path(__file__).resolve().parent
a=pd.concat([pd.read_csv(C/(s+'.csv'),low_memory=False) for s in ['pred','truth']],axis=1)
assert a.p.between(0,1).all()
def stats(v):
    u=v.dropna(subset=['y']);p=u.p.to_numpy();y=u.y.to_numpy()
    d=y.sum();n=len(u)
    auc=(rankdata(p)[y==1].sum()-d*(d+1)/2)/(d*(n-d)) if 0<d<n else np.nan
    return dict(total=len(v),n=n,dead=int(d),observed=y.mean(),pred=p.mean(),diff=p.mean()-y.mean(),brier=np.mean((p-y)**2),auc=auc,alternative=u.alt.mean(),years=u.dt.mean(),age=u.age.mean(),size=u.x.mean(),all_pred=v.p.mean(),min_risk=d/len(v),max_risk=(d+len(v)-n)/len(v))
summary=[];groups=[];strata=[];curves=[]
rng=np.random.default_rng(2609)
for (sp,m,g),v in a.groupby(['species','model','group']):
    k=dict(species=sp,model=m,group=g)
    last=v[v.time.eq(v.time.max())].copy()
    ss=stats(last)
    ss['horizon']=last.time.max()
    for cl,h in last.groupby('cluster' if m not in ['volume','length','crown','sqrt_crown'] else 'fold'):
        strata.append(dict(**k,fold=cl,**stats(h)))
    if m in ['crown','sqrt_crown','volume','length']:
        # conditional cluster bootstrap of fixed predictions, no refit
        u=last.dropna(subset='y')
        ag=u.assign(err=u.p-u.y).groupby('cluster').err.agg(['sum','size']).to_numpy()
        samp=rng.integers(len(ag),size=(1000,len(ag)))
        z=ag[samp].sum(axis=1)
        ss['lo'],ss['hi']=np.quantile(z[:,0]/z[:,1],[.025,.975])
        ss['clusters']=len(ag)
    summary.append(dict(**k,**ss))
    if sp=='Plantago':last['bin']=last.age
    elif m in ['crown','sqrt_crown']:last['bin']=pd.qcut(last.age,4,labels=False,duplicates='drop')+1
    else:last['bin']=pd.qcut(last.x,4,labels=False,duplicates='drop')+1
    for b,h in last.groupby('bin'):groups.append(dict(**k,bin=b,**stats(h)))
    if v.time.nunique()>1:
        prev_obs=prev_pred=0
        for t,h in v.groupby('time'):
            # plant month 3 missing status followed by survival. Absorbing death implies alive.
            h=h.copy()
            if sp=='Plantago' and t==3:
                for i in h.index[h.y.isna()]:
                    assert v.loc[v.id.eq(h.loc[i,'id'])&v.time.eq(4),'y'].item()==0
                    h.loc[i,['y','alt']]=0
            s=stats(h);obs=s['observed'];pred=s['pred']
            curves.append(dict(**k,time=t,**s,step_obs=(obs-prev_obs)/(1-prev_obs),step_pred=(pred-prev_pred)/(1-prev_pred)))
            prev_obs,prev_pred=obs,pred
for name,rows in [('scores',summary),('groups',groups),('strata',strata),('curves',curves)]:
    pd.DataFrame(rows).to_csv(D/(name+'.csv'),index=False)
g=pd.read_csv(D/'growth.csv').groupby(['species','model'])[['n','sse','persistence']].sum()
g['rmse_ratio']=(g.sse/g.persistence)**.5
g.to_csv(D/'change.csv')
s=pd.DataFrame(summary)
print(s[s.model.ne('sqrt_crown')][['species','model','group','n','dead','observed','pred','auc']].round(4).to_string(index=False))

