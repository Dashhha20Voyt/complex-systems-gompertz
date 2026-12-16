"""Only this stage joins frozen forecasts with target test outcomes."""
import hashlib,sys
from pathlib import Path
import numpy as np
import pandas as pd
from network import K
from prepare import OUT
from predict import kingdom

rng=np.random.default_rng(31233)
models=['hit3_net','hit3_ind','hit2_net','hit2_ind']+[f'{hold}_{m}' for hold in ['species','kingdom'] for m in ['net','ind','scale','age']]

def cluster_mean(values,clusters,n=2000):
    v=np.asarray(values).reshape(len(clusters),-1)
    ids,group=np.unique(clusters,return_inverse=True)
    total=np.zeros((len(ids),v.shape[1]+1))
    np.add.at(total,group,np.column_stack([v,np.ones(len(v))]))
    chunks=[]
    for _ in range(n//50):
        w=rng.integers(len(ids),size=(50,len(ids)))
        t=total[w].sum(axis=1)
        chunks.append(t[:,:-1]/t[:,[-1]])
    return np.quantile(np.vstack(chunks),[.025,.975],axis=0)

def age_gap(g,col):
    a=g[g.quartile==1];b=g[g.quartile==4]
    if min(len(a),len(b))==0:return np.nan
    return b[col].mean()-a[col].mean()

def main(folder):
    file=folder/'frozen23.csv'
    assert hashlib.sha256(file.read_bytes()).hexdigest()==(OUT/'prediction.sha256').read_text().split()[0]
    t=pd.read_csv(file).set_index('row').join(pd.read_csv(folder/'outcomes23.csv'))
    assert not t.train.any()
    scores=[];profiles=[];counts=[];paired=[]
    for sp,data in t.groupby('species'):
        trans=pd.read_csv(folder/('trans23_'+sp+'.csv'))
        low,high=cluster_mean(trans.ind-trans.full,trans.cluster)[:,0]
        g=data.dropna(subset=['y']).copy()
        counts.append(dict(species=sp,kingdom=kingdom(sp),base=len(data),known=len(g),missing=len(data)-len(g),
            clusters=g.cluster.nunique(),deaths=int(g.y.sum()),bad_baseline=int((data.z==7).sum()),
            alive_bad_next=int((trans.end==7).sum()),from_better=int(((trans.end==7)&(trans.z!=7)).sum()),
            observed=g.y.mean(),alternative=data.alt.mean(),alternative_n=data.alt.count(),
            worst_low=data.y.fillna(0).mean(),worst_high=data.y.fillna(1).mean(),
            transition_lo=low,transition_hi=high))
        for q,a in g.groupby('quartile'):
            lo,hi=cluster_mean(a.y,a.cluster)[:,0]
            profiles.append(dict(species=sp,quartile=q,n=len(a),age_min=a.age.min(),age_max=a.age.max(),
                mean_age=a.age.mean(),years=a.dt.mean(),observed=a.y.mean(),lo=lo,hi=hi,
                **{m:a[m].mean() for m in models}))
        err=(g[models].to_numpy()-g.y.to_numpy()[:,None])**2
        diff=g[models].to_numpy()-g.y.to_numpy()[:,None]
        ci=cluster_mean(diff,g.cluster)
        for j,m in enumerate(models):
            valid=(K[g.z.to_numpy()]<int(m[3])) if m.startswith('hit') else np.ones(len(g),bool)
            alt=data.dropna(subset=['alt'])
            scores.append(dict(species=sp,kingdom=kingdom(sp),model=m,n=len(g),obs=g.y.mean(),
                pred=g[m].mean(),error=diff[:,j].mean(),lo=ci[0,j],hi=ci[1,j],brier=err[:,j].mean(),
                eligible=int(valid.sum()),eligible_pred=g.loc[valid,m].mean(),eligible_obs=g.loc[valid,'y'].mean(),
                eligible_brier=err[valid,j].mean(),alt_error=(alt[m]-alt.alt).mean(),
                obs_gap=age_gap(g,'y'),pred_gap=age_gap(g,m)))
        comps=[('hit3_net','hit3_ind')]+[(hold+'_net',hold+'_'+other)
                for hold in ['species','kingdom'] for other in ['ind','age','scale']]
        changes=np.column_stack([err[:,models.index(b)]-err[:,models.index(a)] for a,b in comps])
        ci=cluster_mean(changes,g.cluster)
        for j,(a,b) in enumerate(comps):
            paired.append(dict(species=sp,model=a,reference=b,gain=changes[:,j].mean(),lo=ci[0,j],hi=ci[1,j]))
    for name,rows in [('scores',scores),('profiles',profiles),('counts',counts),('paired',paired)]:
        pd.DataFrame(rows).to_csv(OUT/(name+'.csv'),index=False)
    s=pd.DataFrame(scores)
    s['mae']=s.error.abs()
    s['gap_hit']=s.obs_gap*s.pred_gap>0
    s['outside']=(s.lo>0)|(s.hi<0)
    for k,g in [('all',s),*list(s.groupby('kingdom'))]:
        print(k,g.groupby('model').agg(dict(mae='mean',brier='mean',gap_hit='sum',outside='sum')).round(5))
    print(pd.DataFrame(counts)[['species','base','known','deaths','bad_baseline','from_better']].to_string(index=False))
if __name__=='__main__':main(Path(sys.argv[1]))

