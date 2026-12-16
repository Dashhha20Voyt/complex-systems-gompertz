"""Transfer incident sign patterns and post-detection death probabilities across plots."""
import hashlib
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from climate import attach

out,clim=map(Path,sys.argv[1:3])
d=attach(pd.read_csv(out/'panel.csv.gz',dtype={'site':str,'tree':str}),clim)
d=d[d.CR.between(21,100)&d.MIST_CL_CD.eq(0)].copy()
d['dry1']=d.frac1.ge(.25)
d['dry2']=d.frac2.ge(.25)
d['held']=d.site.map(lambda v:hashlib.sha256(v.encode()).digest()[0]%2)
d['recorded']=d['first'].isin(['break','intact']) & d.CRb.between(0,100) & d.MIST_CL_CDb.between(0,6)
d['pattern']=np.where(d.recorded,d['first'].eq('break').astype(int)+2*d.CRb.le(20).astype(int)+4*d.MIST_CL_CDb.gt(0).astype(int),-1)
d['n']=1
g=['SPCD','ageband']
def flags(a):
    p=a.pattern.clip(lower=0).astype(int)
    return pd.DataFrame({'top':(p&1)>0,'crown':(p&2)>0,'mistletoe':(p&4)>0,'any':p>0},index=a.index)
signs=flags(d)
inc=d.join(signs).groupby(g)[['n','recorded','top','crown','mistletoe','any']].sum()
inc.to_csv(out/'tree_onsets.csv')
at=d[d.recorded].copy()
dead=at['last'].eq('dead')
unknown=at['last'].eq('unknown')
at['cause']=np.where(dead,at.AGENTCDc.fillna(-1),np.where(unknown,-2,0))
at.groupby(g+['pattern','cause']).size().rename('n').to_csv(out/'tree_causes.csv')
fatal=at[dead & at.pattern.gt(0)].copy()
dl=np.maximum(fatal.year1,fatal.MORTYRc)
du=np.minimum(fatal.year2,fatal.MORTYRc+1)
valid=dl.lt(du)
fatal['lag_min']=np.where(valid,dl-fatal.year1,0)
fatal['lag_max']=np.where(valid,du-fatal.year,fatal.year2-fatal.year)
fatal.groupby(g+['pattern','cause']).agg(n=('n','sum'),median_lag_low=('lag_min','median'),median_lag_high=('lag_max','median')).to_csv(out/'tree_lags.csv')
print('initial, observable, pre-visit2 dead, other',len(d),len(at), d['first'].eq('dead').sum(),(~(d.recorded|d['first'].eq('dead'))).sum())
print('at 2 statuses',at['last'].value_counts().to_dict(), 'patterns',at.pattern.value_counts().to_dict())
print('third agents',at.loc[dead,'cause'].value_counts().to_dict())
print('across ages',d.join(signs).groupby('ageband')[['n','top','crown','mistletoe','any']].sum().to_dict('index'))
print('post-sign medians',fatal.groupby('pattern')[['lag_min','lag_max']].median().round(1).to_dict('index'))
env=['SPCD','state','dry1','dry2']
at=at[at.division.notna()].copy()
rows=[]
scope=[]
individual=[]
components={}
for horizon in ['5y','visit']:
    death=at['last'].eq('dead')
    lost=at['last'].eq('unknown')
    admissible=at.MORTYRc.notna()&(at.MORTYRc.lt(at.year2))&((at.MORTYRc+1).gt(at.year1))
    early=(admissible&(at.MORTYRc+1).le(at.year1+5)) if horizon=='5y' else pd.Series(True,index=at.index)
    possible=(~admissible|at.MORTYRc.lt(at.year1+5)) if horizon=='5y' else pd.Series(True,index=at.index)
    for target in ['agent10_60','all']:
        codes=at.cause.isin([10,20,30,40,50,60]) if target!='all' else death
        dubious=at.cause.isin([-1,70]) if target!='all' else pd.Series(False,index=at.index)
        at['low']=(death&codes&early).astype(float)
        at['high']=(lost|(death&(codes|dubious)&possible)).astype(float)
        train=at[at.held.eq(0)].copy()
        test=at[at.held.eq(1)].copy()
        for label,mask in [('none',0),('top',1),('multi',7),('multi_only',7)]:
            train['s']=train.pattern.astype(int)&mask
            test['s']=test.pattern.astype(int)&mask
            # An empirical cause-specific delay distribution evaluated at the horizon.
            # No death-age curve enters the conditional post-marker probability.
            kernel=train.groupby(env+['s'])[['low','high']].mean()
            kernel.columns=['pl','ph']
            if label=='multi_only':
                kernel.loc[kernel.index.get_level_values('s')==0,:]=0
            # Strict forecast uses only training estimates of age-specific onset patterns.
            freq=train.groupby(env+['ageband','s']).size().rename('count').reset_index().join(kernel,on=env+['s'])
            for name in ['pl','ph']:
                freq[name]*=freq['count']
            expected=freq.groupby(env+['ageband'])[['pl','ph','count']].sum()
            expected[['pl','ph']]=expected[['pl','ph']].div(expected['count'],axis=0)
            comp=freq[env+['ageband','s','count']].copy()
            comp['mass']=comp['count']/comp.groupby(env+['ageband'])['count'].transform('sum')
            components[(target,horizon,label)]=comp.join(kernel,on=env+['s'])
            train_sites=train.groupby(env+['ageband']).site.nunique().rename('training_sites')
            for mode in ['external','at_visit']:
                pred=test.join(expected[['pl','ph']],on=env+['ageband']) if mode=='external' else test.join(kernel,on=env+['s'])
                pred=pred[pred.pl.notna()].copy()
                pred=pred.join(train_sites,on=env+['ageband'])
                pred['pred']=(pred.pl+pred.ph)/2
                sel=pred.low.eq(pred.high)
                scope.append(dict(horizon=horizon,target=target,model=label,mode=mode,n=len(pred),
                                  n_clear=int(sel.sum()),Brier=((pred.loc[sel,'pred']-pred.loc[sel,'low'])**2).mean()))
                if mode=='external' and horizon=='5y' and label in ['none','top','multi']:
                    v=pred.loc[sel,['site','tree','low','pred']].copy()
                    v['error']=(v.pred-v.low)**2
                    individual.append(v.assign(target=target,model=label))
                agg=pred.groupby(env+['ageband','site'])[['low','high','pl','ph','n']].sum().reset_index()
                agg=agg.assign(model=label,mode=mode,horizon=horizon,target=target)
                agg=agg.join(train_sites,on=env+['ageband'])
                rows.append(agg)
sites=pd.concat(rows,ignore_index=True)
sites.to_csv(out/'tree_validation_cells.csv.gz',index=False)
pd.DataFrame(scope).to_csv(out/'tree_scores.csv',index=False)
contrasts=[]
for (species,target,horizon,model),frame in sites[sites['mode'].eq('external')].groupby(['SPCD','target','horizon','model']):
    groups=['state','dry1','dry2']
    tab=frame.groupby(groups+['ageband'])[['low','high','pl','ph','n']].sum()
    young=tab.xs('1-49',level='ageband')
    old=tab.xs('150+',level='ageband')
    ix=young.index.intersection(old.index)
    support=frame.groupby(groups+['ageband']).agg(test_sites=('site','nunique'),train_sites=('training_sites','first'))
    support=support[(support.test_sites>=5)&(support.train_sites>=5)]
    ix=ix.intersection(support.xs('1-49',level='ageband').index).intersection(support.xs('150+',level='ageband').index)
    def avg(a):
        x=a.loc[ix]
        return x[['low','high','pl','ph']].div(x.n,axis=0).mean()
    y,o=avg(young),avg(old)
    # The same post-onset probability applies in both age groups, so subtract
    # their pattern masses before taking the bounds for that shared probability.
    cc=components[(target,horizon,model)]
    cc=cc[cc.SPCD.eq(species)&cc.ageband.isin(['1-49','150+'])].set_index(groups).loc[ix].reset_index()
    pv=cc.pivot_table(index=groups+['s','pl','ph'],columns='ageband',values='mass',fill_value=0)
    dm=pv['150+']-pv['1-49']
    left=dm*pv.index.get_level_values('pl')
    right=dm*pv.index.get_level_values('ph')
    sharp_low=np.minimum(left,right).sum()/len(ix)
    sharp_high=np.maximum(left,right).sum()/len(ix)
    # Test plots are the independent resampling units. Both age groups may be at one plot.
    # Cap information at the level of held-out observations; donor uncertainty is separate.
    keys=pd.Index(frame.site.unique())
    rng=np.random.default_rng(921)
    weights=rng.poisson(1,(1000,len(keys)))
    boot={}
    for band in ['1-49','150+']:
        group=frame[frame.ageband.eq(band)].set_index(groups)
        parts=[]
        for key in ix:
            v=group.loc[[key]]
            w=weights[:,keys.get_indexer(v.site)]
            n=w@v.n.to_numpy()
            parts.append((w@v[['low','high']].to_numpy())/np.where(n>0,n,np.nan)[:,None])
        boot[band]=np.mean(parts,axis=0)
    l=boot['150+'][:,0]-boot['1-49'][:,1]
    h=boot['150+'][:,1]-boot['1-49'][:,0]
    contrasts.append(dict(species=species,target=target,horizon=horizon,model=model,cells=len(ix),
                          pred_low=sharp_low,pred_high=sharp_high,obs_low=o.low-y.high,obs_high=o.high-y.low,
                          obs95_low=np.nanquantile(l,.025),obs95_high=np.nanquantile(h,.975),
                          boot_valid=np.isfinite(l).sum()))
c=pd.DataFrame(contrasts)
c.to_csv(out/'tree_age_test.csv',index=False)
print(c[c.target.eq('agent10_60')&c.horizon.eq('5y')].round(4).to_string(index=False))
data=pd.concat(individual)
score=[]
for target,sub in data.groupby('target'):
    wide=sub.pivot(index=['site','tree'],columns='model',values='error').dropna().reset_index()
    for base in ['none','top']:
        wide['diff']=wide.multi-wide[base]
        clusters=wide.groupby('site')['diff'].agg(['sum','count'])
        weights=np.random.default_rng(42).poisson(1,(2000,len(clusters)))
        bs=(weights@clusters['sum'].to_numpy())/(weights@clusters['count'].to_numpy())
        score.append(dict(target=target,base=base,n=len(wide),difference=wide['diff'].mean(),
                          low95=np.quantile(bs,.025),high95=np.quantile(bs,.975)))
print(pd.DataFrame(score).round(6).to_string(index=False))
pd.DataFrame(score).to_csv(out/'tree_score_differences.csv',index=False)
