"""Verify the frozen forecasts, then join the previously separated outcomes."""
import hashlib
import json
import sys
from pathlib import Path
import itertools

import numpy as np
import pandas as pd
from scipy.stats import rankdata

cache,out=map(Path,sys.argv[1:3])
digest=hashlib.sha256((out/'predictions.csv').read_bytes()).hexdigest()
assert digest==json.loads((out/'freeze.json').read_text())['prediction_sha256']
p=pd.read_csv(out/'predictions.csv')
y=pd.read_csv(cache/'outcomes.csv')
assert set(p.id)==set(y.id) and not p.id.duplicated().any()
a=p.merge(y,on='id',validate='one_to_one')
labels=[]
for row in a[['y1','y2','y3']].itertuples(index=False,name=None):
    status='neither'
    for level in row:
        if pd.isna(level):
            status='unknown'
        elif level<=.5:
            status='failed'
        elif level>=.9:
            status='recovered'
        else:
            continue
        break
    labels.append(status)
a['status']=labels
a['outcome']=a.status.map({'failed':1.,'neither':0.,'recovered':0.})
scores=[]
differences=[]
models=['dynamics','personal','frequency','reserve_only']


def describe(part,group,category):
    known=group[group.outcome.notna()]
    for model in models:
        m=known[model].to_numpy()
        obs=known.outcome.to_numpy()
        k=int(obs.sum())
        n=len(obs)
        auc=(rankdata(m)[obs==1].sum()-k*(k+1)/2)/(k*(n-k)) if 0<k<n else np.nan
        scores.append(dict(part=part,group=category,model=model,n=len(group),known=n,sites=group.site.nunique(),
            failed=k,recovered=int(group.status.eq('recovered').sum()),neither=int(group.status.eq('neither').sum()),
            predicted_all=group[model].mean(),predicted_known=np.mean(m),observed=np.mean(obs),
            brier=np.mean((m-obs)**2),auc=auc))


for part,group in a.groupby('part'):
    describe(part,group,'all')
    for env,s in group.groupby('env'):
        describe(part,s,env)
    for old,s in group.groupby(group.age.ge(60)):
        describe(part,s,'age60plus' if old else 'ageUnder60')
    for site,s in group.groupby('site'):
        describe(part,s,'site/'+site)
    for model,base in itertools.product(['dynamics','personal'],['frequency','reserve_only']):
        obs=group.outcome
        delta=(group[base]-obs)**2-(group[model]-obs)**2
        dg=delta.groupby(group.site).agg(['sum','count'])
        # Exact distribution of the ordinary site bootstrap for five sites.
        nsites=len(dg)
        assert nsites<=6
        draws=np.array(list(itertools.product(range(nsites),repeat=nsites)))
        nums=dg['sum'].to_numpy()[draws].sum(axis=1)
        dens=dg['count'].to_numpy()[draws].sum(axis=1)
        boot=nums[dens>0]/dens[dens>0]
        loo=(delta.sum()-dg['sum'])/(delta.count()-dg['count'])
        unknown=group[obs.isna()]
        zero=unknown[base]**2-unknown[model]**2
        one=(1-unknown[base])**2-(1-unknown[model])**2
        differences.append(dict(part=part,model=model,reference=base,n=len(group),known=delta.count(),
            improvement=delta.mean(),site_boot_lo=np.quantile(boot,.025),site_boot_hi=np.quantile(boot,.975),
            leave_site_out_min=loo.min(),leave_site_out_max=loo.max(),
            sites_improved=int(dg['sum'].gt(0).sum()),sites_observed=int(dg['count'].gt(0).sum()),
            missing_bound_lo=(delta.sum()+np.minimum(one,zero).sum())/len(group),
            missing_bound_hi=(delta.sum()+np.maximum(one,zero).sum())/len(group)))
result=pd.DataFrame(scores)
result.to_csv(out/'scores.csv',index=False)
pd.DataFrame(differences).to_csv(out/'comparisons.csv',index=False)
a[['id','status','outcome']].to_csv(out/'observed.csv',index=False)
print(result[result.group.eq('all')].round(4).to_string(index=False))
print(pd.DataFrame(differences).round(4).to_string(index=False))
