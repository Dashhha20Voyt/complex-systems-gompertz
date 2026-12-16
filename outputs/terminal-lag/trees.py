"""Transfer the post-injury distribution between trees, within experimental subplots."""
import hashlib
import numpy as np
import pandas as pd
from animals import ROOT, OUT, classify, assess, CONTRASTS, MARGIN

if __name__=='__main__':
    all_trees=pd.read_csv(ROOT/'work/terminal-lag/trees.csv')
    g=all_trees[all_trees.mortality.isin(['Died','Survived'])].copy()
    assert g.TagNumber.is_unique and len(g)==209
    g['detected']=pd.to_datetime(g.GirdlingDeathDate)
    assert g.detected.notna().equals(g.mortality.eq('Died'))
    g['sort']=g.TagNumber.map(lambda s:hashlib.sha256(('girdle38/'+str(s)).encode()).hexdigest())
    g=g.sort_values(['Subplot','sort']);g['arm']=g.groupby('Subplot').cumcount()%2
    cuts=np.arange(0,361,90)
    rows=[];times=[]
    for anchor in ['2016-01-28','2016-02-01','2016-02-05']:
        start=pd.Timestamp(anchor)
        assert start+pd.Timedelta(days=360)<pd.Timestamp('2017-02-07')
        g['since']=(g.detected-start).dt.days.fillna(np.inf)
        source=[];rng=np.random.default_rng(515);boot=2500
        for subplot,h in g.groupby('Subplot'):
            arms=[]
            for arm,v in h.groupby('arm'):
                wt=np.vstack([np.ones(len(v)),rng.exponential(size=(boot,len(v)))])
                arms.append((wt@(v.since.to_numpy()[:,None]>cuts))/wt.sum(axis=1)[:,None])
            source.append(arms)
        surv=np.mean(source,axis=0);q=1-surv[:,:,1:]/surv[:,:,:-1]
        for i,name in enumerate(['donor_delay','held_out']):
            prob=q[i,0];label=classify(prob);band='unclear'
            rp=q[i,1:]
            if label!='unclear' and (rp>0).all():
                ctr=np.stack([np.log(rp[:,j]/rp[:,k]) for k,j in CONTRASTS],axis=1)
                band=assess(label,*np.quantile(ctr,[.005,.995],axis=0),MARGIN)
            for j,t in enumerate(cuts[:-1]):
                low,high=np.quantile(rp[:,j],[.025,.975])
                rows.append(dict(anchor=anchor,arm=name,start_day=t,risk=prob[j],low=low,high=high,
                    point=label,interval_class=band,n_arm=int(g.arm.eq(i).sum())))
        vals=np.sort(g.since); med=vals[len(g)//2]
        times.append(dict(anchor=anchor,n=len(g),registered_deaths=g.detected.notna().sum(),
                     end_alive=g.detected.isna().sum(),median_detection_day=med,
                     first_detection_day=g.since.min()))
    pd.DataFrame(times).to_csv(OUT/'tree_times.csv',index=False)
    pd.DataFrame(rows).to_csv(OUT/'tree_transfer.csv',index=False)
    g.groupby(['Subplot','Family','arm','mortality'],dropna=False).size().rename('n').to_csv(OUT/'tree_conditions.csv')
    print(pd.DataFrame(times).to_string(index=False))
    print(pd.DataFrame(rows).query("anchor=='2016-02-01'")[['arm','risk','point','interval_class','n_arm']].to_string(index=False))
