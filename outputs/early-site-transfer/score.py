import numpy as np
import pandas as pd
from common import OUT,direction

MODELS=['local','external','selection','zero']

def metrics(g,tol,weighted):
    rows=[]
    labels=np.array([direction(a,tol) if direction(a,tol)==direction(b,tol) else 'unknown' for a,b in zip(g.obs_low,g.obs_high)])
    w=(1/g.groupby('species').species.transform('size')).to_numpy() if weighted else np.ones(len(g))
    signed=np.isin(labels,['up','down']);resolved=labels!='unknown'
    exact=np.isclose(g.obs_low,g.obs_high,atol=1e-12)
    if not len(g):return []
    for model in MODELS:
        pred=g[model].map(lambda v:direction(v,tol)).to_numpy()
        def weighted_mean(vals,subset):
            return np.average(np.asarray(vals)[subset],weights=w[subset]) if subset.any() else np.nan
        err=100*np.abs(g[model]-g.observed)
        err_lo=100*np.maximum.reduce([g.obs_low-g[model],g[model]-g.obs_high,np.zeros(len(g))])
        err_hi=100*np.maximum(abs(g.obs_low-g[model]),abs(g.obs_high-g[model]))
        acc=[weighted_mean(pred==k,labels==k) for k in ['up','down']]
        rows.append(dict(model=model,n=len(g),signed_n=int(signed.sum()),correct=int(((pred==labels)&signed).sum()),flat_forecast_on_signed=int(((pred=='level')&signed).sum()),up=int(sum(labels=='up')),down=int(sum(labels=='down')),level=int(sum(labels=='level')),unknown=int(sum(labels=='unknown')),sign_accuracy=weighted_mean(pred==labels,signed),balanced_sign=np.nanmean(acc) if np.isfinite(acc).any() else np.nan,three_class=weighted_mean(pred==labels,resolved),exact_n=int(exact.sum()),mae_points_exact=weighted_mean(err,exact),mae_lower=np.average(err_lo,weights=w),mae_upper=np.average(err_hi,weights=w)))
    return rows

def main():
    m=pd.read_csv(OUT/'matrix_sites.csv');i=pd.read_csv(OUT/'individual_sites.csv')
    m['obs_low']=m['obs_high']=m.observed
    valid=i[i.status=='ok'].copy()
    primary=valid[(valid.feature_half==0)&(valid.states==4)&(valid.donor_mode=='region')]
    p=primary.copy()
    groups=[('matrices',m),('matrices_strict_all_columns',m[m.all_columns_valid]),('matrices_species_equal',m),('individual_region',p),('individual_region_n10_n5',p[(p.n0>=10)&(p.n1>=5)])]
    for name,g in m.groupby('species'):groups.append(('species '+name,g))
    for name,g in primary.groupby('region'):groups.append(('region '+name,g))
    for drying,g in primary.groupby(primary.MAP_2014.lt(primary.MAP_2013)):
        groups.append(('realized_precipitation_'+('decreased' if drying else 'stable_or_increased'),g))
    for key,g in valid.groupby(['feature_half','states','donor_mode']):groups.append(('individual_%s_%s_%s'%key,g))
    period=m.dropna(subset=['stage_component']).copy()
    period['observed']=period['obs_low']=period['obs_high']=period.stage_component
    groups.append(('matrices_future_year_fixed',period))
    summary=[]
    for group,g in groups:
        for tol in [0,.005,.01]:
            for row in metrics(g,tol,group=='matrices_species_equal'):
                summary.append(dict(group=group,tolerance=tol,**row))
    scores=pd.DataFrame(summary)
    scores.to_csv(OUT/'scores.csv',index=False)
    m[['species','site','eco','habitat','year','observed','stage_component','period_component']].to_csv(OUT/'year_decomposition.csv',index=False)
    # Descriptive paired bootstrap resampling clusters, conditional on the forecasts.
    # For missing fates, bracket each paired error difference on the whole outcome interval.
    ci=[];rng=np.random.default_rng(20261214)
    for name,g,key in [('matrix',m,'species'),('individual',primary,'region')]:
        h=g.copy()
        a=[];b=[]
        for r in h.itertuples():
            y=np.clip([r.obs_low,r.obs_high,r.local,r.external],r.obs_low,r.obs_high)
            paired=100*(np.abs(r.local-y)-np.abs(r.external-y))
            a.append(min(paired));b.append(max(paired))
        h['a']=a;h['b']=b
        z=h.groupby(key)[['a','b']].mean().to_numpy()
        boot=z[rng.integers(len(z),size=(12000,len(z)))].mean(axis=1)
        ci.append(dict(source=name,cluster=key,n_clusters=len(z),diff_lower=z[:,0].mean(),diff_upper=z[:,1].mean(),quantile025=np.quantile(boot[:,0],.025),quantile975=np.quantile(boot[:,1],.975)))
    pd.DataFrame(ci).to_csv(OUT/'error_differences.csv',index=False)
    print(scores[scores.group.isin(['matrices','individual_region','matrices_future_year_fixed'])&scores.tolerance.eq(.01)][['group','model','n','signed_n','correct','flat_forecast_on_signed','up','down','level','unknown','exact_n','mae_lower','mae_upper']].round(2).to_string(index=False))
    print('direct counts',primary[['n0','n1','d0','d1_known','lost']].sum().to_dict(), 'regions',primary.region.nunique())

if __name__=='__main__':main()
