"""Score the fixed forecasts on the held-out trees; no re-estimation."""
import hashlib
import itertools
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata


def outcome(row,h):
    for y in row[:h]:
        if not np.isfinite(y):
            return np.nan
        if y<=.5:
            return 1.
        if y>=.9:
            return 0.
    return 0.


def describe(g,model,y):
    good=y.notna()
    vals=y[good].to_numpy()
    m=g.loc[good,model].to_numpy()
    n,k=len(vals),int(vals.sum())
    auc=(rankdata(m)[vals==1].sum()-k*(k+1)/2)/(k*(n-k)) if 0<k<n else np.nan
    return dict(n=len(g),known=n,failed=k,observed=k/n if n else np.nan,
                predicted=m.mean() if n else np.nan,
                brier=np.mean((m-vals)**2) if n else np.nan,auc=auc)


def compare(g,y,model,base):
    diff=(g[base]-y)**2-(g[model]-y)**2
    sites=diff.groupby(g.site).agg(['sum','count']).query('count>0')
    nsites=len(sites)
    if nsites>1:
        draws=np.array(list(itertools.product(range(nsites),repeat=nsites)))
        bs=sites['sum'].to_numpy()[draws].sum(axis=1)/sites['count'].to_numpy()[draws].sum(axis=1)
        lo,hi=np.quantile(bs,[.025,.975])
        omitted=(diff.sum()-sites['sum'])/(diff.count()-sites['count'])
        low_loo,high_loo=omitted.min(),omitted.max()
    else:
        lo=hi=low_loo=high_loo=np.nan
    un=g[y.isna()]
    d0=un[base]**2-un[model]**2
    d1=(1-un[base])**2-(1-un[model])**2
    return dict(gain=diff.mean(),site_boot_lo=lo,site_boot_hi=hi,omit_test_min=low_loo,
                omit_test_max=high_loo,sites_improved=int(sites['sum'].gt(0).sum()),sites=nsites,
                unknown_lo=(diff.sum()+np.minimum(d0,d1).sum())/len(g),
                unknown_hi=(diff.sum()+np.maximum(d0,d1).sum())/len(g))


def main(cache,out):
    predfile=out/'predictions.csv'
    assert hashlib.sha256(predfile.read_bytes()).hexdigest()==json.loads((out/'freeze.json').read_text())['sha256']
    p=pd.read_csv(predfile)
    obs=pd.read_csv(cache/'outcomes.csv')
    assert not p.duplicated(['drop_train_site','id']).any() and obs.id.is_unique
    assert set(p.loc[p.drop_train_site.eq('none'),'id'])==set(obs.id)
    for h in (1,3):
        obs[f'outcome{h}']=[outcome(x,h) for x in obs[['y1','y2','y3']].to_numpy()]
    obs[['id','outcome1','outcome3']].to_csv(out/'outcomes.csv',index=False)
    a=p.merge(obs,on='id',validate='many_to_one')
    scores=[]; comparisons=[]; sensitivity=[]
    for (drop,part),grp in a.groupby(['drop_train_site','part']):
        cats={'all':grp,**dict(list(grp.groupby('env')))}
        for cat,g in cats.items():
            for h,references in [(1,['old1']),(3,['old3','reserve3','frequency3'])]:
                y=g[f'outcome{h}']
                model=f'tail{h}'
                common=dict(part=part,group=cat,years=h)
                if drop!='none':
                    ref=f'old{h}'
                    gain=((g[ref]-y)**2-(g[model]-y)**2).mean()
                    sensitivity.append(dict(**common,omitted_source_site=drop,
                                            predicted_trees=len(g),known=y.count(),gain=gain))
                    continue
                for m in [model,*references]:
                    scores.append(dict(**common,model=m,**describe(g,m,y)))
                for ref in references:
                    comparisons.append(dict(**common,reference=ref,**compare(g,y,model,ref)))
    scores=pd.DataFrame(scores)
    comparisons=pd.DataFrame(comparisons)
    scores.to_csv(out/'scores.csv',index=False)
    comparisons.to_csv(out/'comparisons.csv',index=False)
    balanced=comparisons[comparisons.group.isin(['karst','nonkarst'])].groupby(
        ['part','years','reference'],as_index=False).gain.mean()
    balanced.to_csv(out/'equal_environment.csv',index=False)
    pd.DataFrame(sensitivity).to_csv(out/'source_sensitivity.csv',index=False)
    print(scores[scores.group.eq('all')].round(5).to_string(index=False))
    print(comparisons[comparisons.reference.isin(['old1','old3'])].round(5).to_string(index=False))


if __name__=='__main__':
    main(*map(Path,sys.argv[1:3]))
