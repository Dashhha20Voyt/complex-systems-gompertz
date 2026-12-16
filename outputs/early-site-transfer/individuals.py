import hashlib
import numpy as np
import pandas as pd
from scipy.stats import beta
from common import OUT,ROOT,forecast

CACHE=ROOT/'work/early-site-transfer'

def load():
    x=pd.read_csv(next(CACHE.glob('*Mcard*.csv')),encoding='latin1')
    x=x[~x.NotARecruit.eq(1)&~x.NotAnIndividual.eq(1)&x.ID.notna()&x.Class.isin(['J','A'])].copy()
    x['id']=x.ID.astype(int)
    assert not x.duplicated(['Site','Year','id']).any()
    x['half']=[hashlib.sha256(f'early-site-v1|{s}|{i}'.encode()).digest()[0]%2 for s,i in zip(x.Site,x.id)]
    return x

def codes(data,cut,four,next_state=False):
    sizes=data.logSizeNext if next_state else data.logSize
    classes=data.ClassNext if next_state else data.Class
    states=sizes.gt(cut).astype(float)
    if four:states+=2*classes.eq('A')
    return states.where(sizes.notna()&classes.isin(['A','J']))

def estimates(data,cut,four):
    n=4 if four else 2
    d=np.full(n,np.nan);p=np.full((n,n),np.nan)
    src=codes(data,cut,four);dest=codes(data,cut,four,True)
    for j in range(n):
        events=data.loc[src.eq(j),'Surv'].dropna()
        if len(events):d[j]=1-events.mean()
        ok=src.eq(j)&data.Surv.eq(1)
        cnt=dest[ok].dropna().value_counts()
        if cnt.sum():p[:,j]=cnt.reindex(range(n),fill_value=0)/cnt.sum()
    return p,d

def cp(n,d,upper):
    # 97.5% two-sided interval per risk; a simultaneous bound of at least 95%.
    if upper:return 1. if d==n else beta.ppf(.9875,d+1,n-d)
    return 0. if d==0 else beta.ppf(.0125,d,n-d+1)

def run():
    data=load();cl=pd.read_csv(next(CACHE.glob('*Weather*')))
    hist=cl[cl.Year<2010].groupby('ID1')[['MAT','MAP']].mean()
    climate=cl.set_index(['ID1','Year'])
    records=[]
    for site,site_data in data.groupby('Site'):
        region=site_data.Region.iloc[0]
        donors=data[(data.Site!=site)&data.Region.eq(region)&data.Year.isin([2010,2011])]
        for half in [0,1,2]:
            early=site_data[site_data.Year.isin([2010,2011])]
            base=site_data[site_data.Year.eq(2012)&site_data.Class.eq('A')].copy()
            if half==2:
                # Supplement: all early data, testing on different individuals first
                # observed as living starting plants no earlier than the 2012 census.
                base=base[~base.id.isin(early.id)]
            else:
                early=early[early.half.eq(half)]
                base=base[base.half.ne(half)]
            next_year=site_data[site_data.Year.eq(2013)].set_index('id')
            assert set(base.id).isdisjoint(early.id)
            for mode in ['region','climate']:
                available=sorted(set(donors.Site))
                if mode=='climate' and available:
                    train=hist.loc[available]
                    scale=train.std(ddof=0).replace(0,1)
                    dist=((train-hist.loc[site])/scale).pow(2).sum(axis=1)
                    available=dist.sort_values(kind='stable').index[:3].tolist()
                donor=donors[donors.Site.isin(available)]
                cut=donor[donor.Class.eq('A')].logSize.median()
                for four in [True,False]:
                    rec=dict(site=site,region=region,feature_half=half,donor_mode=mode,states=4 if four else 2,donor_sites='|'.join(available),cut=cut,early_local_rows=len(early),donor_early_rows=len(donor))
                    records.append(rec)
                    rec.update(MAT_pre=hist.loc[site,'MAT'],MAP_pre=hist.loc[site,'MAP'],MAT_2013=climate.loc[(site,2013),'MAT'],MAP_2013=climate.loc[(site,2013),'MAP'],MAT_2014=climate.loc[(site,2014),'MAT'],MAP_2014=climate.loc[(site,2014),'MAP'])
                    n=len(base);rec['n0']=n
                    if n==0:rec['status']='no starting tagged adults';continue
                    if base.Surv.isna().any():rec['status']='unknown first-year fate';continue
                    survivors=base[base.Surv.eq(1)]
                    n1=len(survivors);rec['n1']=n1
                    if not n1:rec['status']='no survivors for second risk';continue
                    y=next_year.Surv.reindex(survivors.id)
                    lost=int(y.isna().sum());d1=int(y.eq(0).sum());d0=n-n1
                    q0=d0/n;q1lo=d1/n1;q1hi=(d1+lost)/n1
                    rec.update(d0=d0,d1_known=d1,lost=lost,q0=q0,q1_low=q1lo,q1_high=q1hi,obs_low=q1lo-q0,obs_high=q1hi-q0,observed=d1/(n1-lost)-q0 if n1>lost else np.nan,unc_low=cp(n1,d1,False)-cp(n,d0,True),unc_high=cp(n1,d1+lost,True)-cp(n,d0,False))
                    if not np.isfinite(cut):rec['status']='no external size reference';continue
                    w=codes(base,cut,four).value_counts().reindex(range(rec['states']),fill_value=0).to_numpy()/n
                    assert abs(w.sum()-1)<1e-10
                    p,_=estimates(early,cut,four);p_ext,d=estimates(donor,cut,four)
                    rec.update(local=forecast(w,p,d),external=forecast(w,p_ext,d),selection=forecast(w,np.eye(len(w)),d),zero=0.)
                    rec['status']='ok' if np.isfinite([rec['local'],rec['external']]).all() else 'missing early transition or stage risk'
    df=pd.DataFrame(records);df.to_csv(OUT/'individual_sites.csv',index=False)
    return df

if __name__=='__main__':
    r=run();print(r.groupby(['feature_half','donor_mode','states','status']).size().to_string())
