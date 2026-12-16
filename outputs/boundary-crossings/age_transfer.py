"""Transfer young annual risks to older Plantago. Verify crude and diet-standardized mouse RRs."""
from pathlib import Path
import numpy as np
import pandas as pd

OUT = Path(__file__).resolve().parent
ROOT = OUT.parents[1] / 'work/plantago-baden-source'
CURRENT = (2015, 2016)


def load_plants():
    raw = pd.read_csv(ROOT/'PL_DEM.csv')
    visits = []
    for k in range(3):
        x = raw[raw[f'ALIVE_{14+k}']==1]
        visits.append(pd.DataFrame(dict(site=x.PlotNum, id=x.fID, year=2014+k,
                        size=x[f'T{k}_Leaf_max'], flowers=x[f'T{k}_Infl_fr'], alive=x[f'ALIVE_{15+k}'])))
    ages = pd.read_csv(ROOT/'PL_TRA.csv')[['fID3T','Yr3TS','AgebT','Sur3T']].rename(columns={'fID3T':'id','AgebT':'age'})
    ages['year'] = 2000 + ages.Yr3TS.str[1:3].astype(int)
    a = pd.concat(visits).merge(ages,on=['id','year'],how='left',validate='1:1')
    a = a.dropna(subset=['size','flowers','alive']).copy()
    assert (a.alive==a.Sur3T).all()
    a['dead'] = (1-a.alive).astype(int)
    a['age_group'] = np.select([a.age.between(1,2),a.age.ge(3)],['young','older'],default='unknown')
    return raw,a


def risk(g, smooth=True):
    if g.empty:
        return np.nan
    c = .5 if smooth else 0
    return (g.dead.sum()+c)/(len(g)+2*c)


def bootstrap_site(rows,keys):
    # Descriptive, conditional on transferred donor estimates and the fixed cutoffs.
    by = rows.groupby('site')[keys].sum().to_numpy()
    draws = np.random.default_rng(86451).integers(len(by),size=(12000,len(by)))
    v = by[draws].sum(axis=1)
    return np.quantile(v[:,0]/v[:,1],[.025,.975])


def plant_transfer():
    raw,a=load_plants()
    rows=[]; states=[]; contrasts=[]; local=[]; age_missing=[]
    old_thresholds=pd.read_csv(OUT/'plantago_flow.csv').groupby('site').cut.first()
    for site in sorted(a.site.unique()):
        ref=raw[(raw.PlotNum!=site)&raw.ALIVE_14.eq(1)&raw.T0_Infl_fr.gt(0)]
        cut=ref.T0_Leaf_max.median()
        assert np.isclose(cut,old_thresholds[site])
        x=a.assign(B=(a['size']<=cut)&a.flowers.eq(0))
        for year in CURRENT:
            target=x[(x.site==site)&(x.year==year)]
            for ag,sub in target.groupby('age_group'):
                age_missing.append(dict(site=site,year=year,group=ag,n=len(sub),deaths=sub.dead.sum()))
            y=target[target.age_group=='young']
            o=target[target.age_group=='older']
            for b in [False,True]:
                young=y[y.B==b]; old=o[o.B==b]
                local.append(dict(site=site,year=year,B=b,ny=len(young),no=len(old),
                                  dy=young.dead.sum(),do=old.dead.sum()))
            earlier=x[(x.site!=site)&(x.age_group=='young')]
            for mode,yrs in [('same_year',[year]),('past_only',[2014])]:
                train=earlier[earlier.year.isin(yrs)]
                assert set(train.id).isdisjoint(target.id)
                risks={b:risk(train[train.B==b]) for b in [False,True]}
                pooled=risk(train)
                for b in [False,True]:
                    h=o[o.B==b]
                    states.append(dict(site=site,year=year,mode=mode,B=b,ndonor=int((train.B==b).sum()),
                                       n=len(h),deaths=h.dead.sum(),expected=risks[b]*len(h)))
                assert np.isfinite(list(risks.values())).all()
                for group,h in [('older',o),('young',y)]:
                    if h.empty:
                        continue
                    pred=h.B.map(risks)
                    rows.append(dict(site=site,year=year,mode=mode,group=group,n=len(h),events=h.dead.sum(),
                                     expected=pred.sum(),flat_expected=len(h)*pooled,
                                     error_B=((h.dead-pred)**2).sum(),error_flat=((h.dead-pooled)**2).sum(),
                                     in_B=h.B.sum()))
                if y.empty or o.empty:
                    continue
                weight=len(y)*len(o)/(len(y)+len(o))
                qpred=(o.B.mean()-y.B.mean())*(risks[True]-risks[False])
                obs=o.dead.mean()-y.dead.mean()
                contrasts.append(dict(site=site,year=year,mode=mode,weight=weight,pred=qpred,obs=obs))
    df=pd.DataFrame(rows)
    # Previously reported Plantago sample with known state, next outcome and age.
    missing=pd.DataFrame(age_missing)
    assert missing.n.sum()==465 and missing.loc[missing.group!='unknown','n'].sum()==382
    missing.to_csv(OUT/'plantago_age_coverage.csv',index=False)
    df.to_csv(OUT/'plantago_age_transfer_folds.csv',index=False)
    state=pd.DataFrame(states)
    state.to_csv(OUT/'plantago_age_transfer_states.csv',index=False)
    contrasts=pd.DataFrame(contrasts)
    contrasts.to_csv(OUT/'plantago_age_sign.csv',index=False)
    summary=[]
    for (mode,group),h in df.groupby(['mode','group']):
        for period,g in [('pooled',h),*h.groupby('year')]:
            delta=g.expected-g.events
            lower,upper=bootstrap_site(g.assign(delta=delta),['delta','n'])
            summary.append(dict(mode=mode,group=group,period=period,n=g.n.sum(),events=g.events.sum(),
                                forecast=g.expected.sum()/g.n.sum(),observed=g.events.sum()/g.n.sum(),
                                flat_forecast=g.flat_expected.sum()/g.n.sum(),
                                difference=delta.sum()/g.n.sum(),low=lower,high=upper,
                                brier=g.error_B.sum()/g.n.sum(),flat_brier=g.error_flat.sum()/g.n.sum()))
    pd.DataFrame(summary).to_csv(OUT/'plantago_age_transfer_summary.csv',index=False)
    # Conservative bounds on *observed crude* age differences when age is missing.
    # Do not impute age from number of visits or take these for bounds on forecasts.
    bounds=[]
    for period,g in [('pooled',missing),*missing.groupby('year')]:
        agg=g.groupby('group')[['n','deaths']].sum()
        ny,dy=agg.loc['young']; no,do=agg.loc['older']; nu,du=agg.loc['unknown']
        su=nu-du
        bounds.append(dict(period=period,unknown_n=nu,unknown_deaths=du,
                           crude_gap_old_minus_young=do/no-dy/ny,
                           lower=do/(no+su)-(dy+du)/(ny+du),
                           upper=(do+du)/(no+du)-dy/(ny+su)))
    pd.DataFrame(bounds).to_csv(OUT/'plantago_missing_age_bounds.csv',index=False)
    for mode,c in contrasts.groupby('mode'):
        print(mode,'same-environment observed vs predicted age difference',
              np.average(c.obs,weights=c.weight),np.average(c.pred,weights=c.weight))
        print(pd.crosstab(np.sign(c.pred.round(10)),np.sign(c.obs.round(10))))
    z=pd.DataFrame(local)
    z=z[(z.ny>0)&(z.no>0)].copy()
    z['w']=z.ny*z.no/(z.ny+z.no)
    z['weighted']=z.w*(z['do']/z.no-z.dy/z.ny)
    print('Local observed contrasts by B:')
    for b,g in z.groupby('B'):
        print(b,len(g),g.weighted.sum()/g.w.sum(),bootstrap_site(g,['weighted','w']))
    z.to_csv(OUT/'plantago_local_age_contrasts.csv',index=False)


def mouse_rr():
    from mouse_boundary import build
    data=build()
    a=data[data.known & (data.cut==.8)]
    index=pd.MultiIndex.from_product([sorted(a.cohort.unique()),[450,900],sorted(a.diet.unique()),[0,1]],
                                     names=['cohort','age','diet','B'])
    counts=a.groupby(index.names).dead.agg(['sum','size']).reindex(index,fill_value=0)
    cube=counts.to_numpy().reshape(-1,2,5,2,2)
    rng=np.random.default_rng(7461)
    weights=rng.multinomial(len(cube),np.ones(len(cube))/len(cube),size=16000)
    pooled=np.einsum('kc,cadbs->kadbs',np.vstack([np.ones(len(cube)),weights]),cube)
    rows=[]
    for label in ['crude','equal_diets']:
        with np.errstate(divide='ignore',invalid='ignore'):
            if label=='crude':
                tab=pooled.sum(axis=2)
                q=tab[...,0]/tab[...,1]
            else:
                q=(pooled[...,0]/pooled[...,1]).mean(axis=2)
            rr=q[:,:,1]/q[:,:,0]
            age_interaction=rr[:,1]/rr[:,0]
        for name,v in [('RR450',rr[:,0]),('RR900',rr[:,1]),('RR900_over_RR450',age_interaction)]:
            tmp=v[1:][np.isfinite(v[1:])]
            lo,hi=np.quantile(tmp,[.025,.975])
            rows.append(dict(weight=label,measure=name,estimate=v[0],low=lo,high=hi,valid=len(tmp),draws=len(v)-1))
    pd.DataFrame(rows).to_csv(OUT/'mouse_age_relative_risk.csv',index=False)


if __name__=='__main__':
    plant_transfer()
    mouse_rr()
