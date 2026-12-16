from pathlib import Path
from itertools import combinations
import sys
import numpy as np
import pandas as pd
from scipy.special import logit

OUT=Path(__file__).resolve().parent
OLD=OUT.parent/'early-site-transfer'
sys.path.insert(0,str(OLD))
import matrices, individuals

def comparisons(meta, names, donors, future, donor_n=None, target_n=None):
    rows=[]; levels=[]
    idx=np.flatnonzero(np.isfinite(donors)&np.isfinite(future))
    for j in idx:
        levels.append(dict(**meta,name=names[j],pred=donors[j],obs=future[j],
                           n0=donor_n[j] if donor_n is not None else np.nan,
                           n1=target_n[j] if target_n is not None else np.nan))
    for a,b in combinations(idx,2):
        x=np.array([donors[a],donors[b],future[a],future[b]])
        rec=dict(**meta,a=names[a],b=names[b],pa=x[0],pb=x[1],oa=x[2],ob=x[3],
                 pred=x[1]-x[0],obs=x[3]-x[2],interior=(x.min()>1e-10 and x.max()<1-1e-10))
        if donor_n is not None:
            rec['min_n']=min(donor_n[a],donor_n[b],target_n[a],target_n[b])
            sizes=np.array([donor_n[a],donor_n[b],target_n[a],target_n[b]])
            x=(x*sizes+.5)/(sizes+1)
        if donor_n is not None or rec['interior']:
            v=logit(x)
            rec.update(pred_log=v[1]-v[0],obs_log=v[3]-v[2])
        rows.append(rec)
    return rows,levels

def matrix_tests():
    rows=[];levels=[];parts=[]
    source={r['id']:r for r in matrices.load('plant')}
    for r in pd.read_csv(OLD/'matrix_sites.csv').itertuples():
        ids=[int(s) for s in str(r.donor_ids).split('|')];first=source[r.start_id]
        w=first['reproductive'].astype(float);w/=w.sum()
        active=(w>0)|np.any(first['u'][:,w>0]>0,axis=1)
        donors=np.mean([source[i]['d'] for i in ids],axis=0)
        later=[source[int(s)] for s in r.test_ids.split('|')]
        for horizon,year in enumerate(later,1):
            meta=dict(source='matrix',species=r.species,site=r.site,year=year['year'],horizon=horizon)
            new,lv=comparisons(meta,first['stages'],np.where(active,donors,np.nan),year['d'])
            rows+=new;levels+=lv
        mass=later[0]['u'][:,w>0]@w[w>0];w1=mass/mass.sum()
        domain=(w>1e-12)|(w1>1e-12)
        d0=later[0]['d'][domain];d1=later[1]['d'][domain];a=w[domain];b=w1[domain]
        period=(d1-d0)@((a+b)/2); comp=(b-a)@((d1+d0)/2)
        if np.isfinite(period):assert np.isclose(period+comp,r.observed)
        parts.append(dict(species=r.species,site=r.site,sym_period=period,sym_comp=comp,
                          orig_period=r.period_component,orig_comp=r.stage_component,
                          observed=r.observed,forecast=r.local))
    pd.DataFrame(parts).to_csv(OUT/'decomposition.csv',index=False)
    return rows,levels

def frog_tests():
    data=individuals.load().dropna(subset=['Surv','logSize'])
    names=['small nonflowering','large nonflowering','small flowering','large flowering']
    rows=[];levels=[]
    for site,sub in data.groupby('Site'):
        donors=data[(data.Site!=site)&data.Region.eq(sub.Region.iloc[0])&data.Year.le(2011)]
        cut=donors.loc[donors.Class.eq('A'),'logSize'].median()
        if not np.isfinite(cut):continue
        def risk(z):
            events=z.groupby(individuals.codes(z,cut,True)).Surv.agg(['mean','size']).reindex(range(4))
            return (1-events['mean']).to_numpy(),events['size'].to_numpy()
        q,n=risk(donors)
        for year,future in sub[sub.Year.ge(2012)].groupby('Year'):
            obs,num=risk(future)
            meta=dict(source='tagged',species='Erythranthe cardinalis',site=site,year=year,horizon=year-2011)
            new,lv=comparisons(meta,names,q,obs,n,num);rows+=new;levels+=lv
    return rows,levels

def summarize(pairs,levels):
    sums=[]
    for src,allp in pairs.groupby('source'):
        subsets=[('all',allp),('first horizon',allp[allp.horizon==1]),('second horizon',allp[allp.horizon==2])]
        if src=='tagged':
            same_flowering=allp.a.str.split(n=1).str[1]==allp.b.str.split(n=1).str[1]
            subsets += [('at least 5 in each cell',allp[allp.min_n>=5]),('at least 10 in each cell',allp[allp.min_n>=10]),('size within flowering state',allp[same_flowering])]
        for subset,p in subsets:
            p=p.copy()
            keys=['species','site','year']
            q=p.loc[abs(p.obs)>.0100000001].copy()
            q['hit']=np.sign(q.obs)*np.sign(q.pred)*(abs(q.pred)>.0100000001)
            q['right']=q.hit==1;q['tie']=q.hit==0
            p['error']=abs(p.obs-p.pred);p['null']=abs(p.obs)
            l=p.dropna(subset=['pred_log','obs_log'])
            def macro(d,col):
                return d.groupby(keys)[col].mean().groupby(['species','site']).mean().mean()
            sums.append(dict(source=src,subset=subset,sites=p.groupby(['species','site']).ngroups,
               pairs=len(p),separated=len(q),correct=int(q.right.sum()),no_call=int(q.tie.sum()),
               balanced_sites=macro(q,'right'),gradient_mae=macro(p,'error'),zero_gradient_mae=macro(p,'null'),
               log_pairs=len(l),log_mae=macro(l.assign(e=abs(l.obs_log-l.pred_log)),'e'),
               zero_log_mae=macro(l.assign(e=abs(l.obs_log)),'e')))
    pd.DataFrame(sums).to_csv(OUT/'gradient_scores.csv',index=False)
    z=levels.copy();keys=['source','species','site','year']
    z['avgdonor']=z.groupby(keys).pred.transform('mean')
    z['stage_mae']=abs(z.pred-z.obs);z['flat_mae']=abs(z.avgdonor-z.obs)
    z.groupby(keys)[['stage_mae','flat_mae']].mean().groupby(['source','species','site']).mean().groupby('source').mean().to_csv(OUT/'absolute_errors.csv')

if __name__=='__main__':
    r,l=matrix_tests();t,u=frog_tests()
    p=pd.DataFrame(r+t);lv=pd.DataFrame(l+u)
    p.to_csv(OUT/'contrasts.csv',index=False);lv.to_csv(OUT/'levels.csv',index=False);summarize(p,lv)
