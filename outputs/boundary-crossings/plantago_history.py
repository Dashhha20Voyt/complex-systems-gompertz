"""Diagnostics of selection, missing age and prior measured state in Plantago."""
import numpy as np
import pandas as pd
from age_transfer import OUT, load_plants, risk


def histories(raw,cut):
    states=[]
    for k in range(3):
        x=raw[raw[f'ALIVE_{14+k}']==1]
        size,flowers=x[f'T{k}_Leaf_max'],x[f'T{k}_Infl_fr']
        state=np.select([(size>cut)|(flowers>0),(size<=cut)&(flowers==0)],
                        ['outside','inside'],default='unknown')
        states.append(pd.DataFrame(dict(id=x.fID,year=2014+k,state=state)))
    state=pd.concat(states).pivot(index='id',columns='year',values='state')
    records=[]
    for yr in [2015,2016]:
        h=state.loc[:,state.columns<yr]
        any_out=h.eq('outside').any(axis=1)
        any_in=h.eq('inside').any(axis=1)
        uncertain=h.eq('unknown').any(axis=1)
        records.append(pd.DataFrame(dict(id=state.index,year=yr,
            hist=np.select([any_out,uncertain,any_in],['prior_out','unknown','prior_in'],default='no_prior'),
            last=state[yr-1].fillna('no_prior'),prior_visits=h.notna().sum(axis=1))))
    return pd.concat(records,ignore_index=True)


def bounds(g,measure_mask):
    """Exact raw risk contrast bounds under a one-way age classification by ID.

    With fixed numbers assigned to the older group, the risk difference increases
    with the number of deaths assigned to it. Keep both extremes by group size.
    """
    selected=g[measure_mask]
    sizes=selected.groupby('age_group').dead.agg(['size','sum'])
    ny,dy=sizes.loc['young']; no,do=sizes.loc['older']; nu,du=sizes.loc['unknown']
    states={0:(0,0)}
    for _,h in g.groupby('id'):
        mask=h.index.isin(selected.index)&h.age_group.eq('unknown')
        if not mask.any():
            continue
        # Switch to older at or before 2015, in 2016, or after both visits.
        options=set()
        for switch in [2015,2016,2017]:
            older=h.year>=switch
            if (older & h.age_group.eq('young')).any() or (~older & h.age_group.eq('older')).any():
                continue
            take=older&mask
            options.add((int(take.sum()),int(h.loc[take,'dead'].sum())))
        assert options
        updated={}
        for n,(lo,hi) in states.items():
            for add,events in options:
                num=n+add
                l,u=updated.get(num,(np.inf,-np.inf))
                updated[num]=(min(l,lo+events),max(u,hi+events))
        states=updated
    def diff(n,d):
        return (do+d)/(no+n)-(dy+du-d)/(ny+nu-n)
    return dict(n=len(selected),unknown=nu,unknown_deaths=du,observed=do/no-dy/ny,
                record_low=diff(nu-du,0),record_high=diff(du,du),
                person_low=min(diff(n,l) for n,(l,u) in states.items()),
                person_high=max(diff(n,u) for n,(l,u) in states.items()))


def within_site(g,label,kind):
    rows=[]
    for (site,year),sub in g.groupby(['site','year']):
        n=sub.groupby(label).dead.agg(['size','sum'])
        if not {False,True}.issubset(n.index):
            continue
        a,b=n.loc[False],n.loc[True]
        weight=a['size']*b['size']/(a['size']+b['size'])
        rows.append(dict(site=site,year=year,weight=weight,
                         delta=b['sum']/b['size']-a['sum']/a['size']))
    z=pd.DataFrame(rows)
    if z.empty:
        return dict(contrast=kind,cells=0)
    z['num']=z.weight*z.delta
    sites=z.groupby('site')[['num','weight']].sum().to_numpy()
    rng=np.random.default_rng(5150)
    b=sites[rng.integers(len(sites),size=(12000,len(sites)))].sum(axis=1)
    low,high=np.quantile(b[:,0]/b[:,1],[.025,.975])
    return dict(contrast=kind,cells=len(z),sites=len(sites),delta=z.num.sum()/z.weight.sum(),low=low,high=high)


def main():
    raw,a=load_plants()
    cuts=pd.read_csv(OUT/'plantago_flow.csv').groupby('site').cut.first()
    a=a[a.year>2014].merge(raw[['fID','RecruitsNum']].rename(columns={'fID':'id'}),on='id',validate='m:1')
    assembled=[]; tests=[]
    for site,cut in cuts.items():
        x=a.merge(histories(raw,cut),on=['id','year'],validate='1:1')
        x['B']=x.flowers.eq(0)&(x['size']<=cut)
        assembled.append(x[x.site==site])
        for yr,h in x[(x.site==site)&x.B&x.age_group.eq('older')].groupby('year'):
            train=x[(x.site!=site)&x.B&x.age_group.eq('young')&(x.year==yr)]
            assert set(train.id).isdisjoint(h.id)
            for hist in ['prior_in','prior_out']:
                target=h[h['hist']==hist]
                local=train[train['hist']==hist]
                # Both models are evaluated on the same supported histories;
                # baseline uses the original young risk for B regardless of history.
                p0=risk(train);p1=risk(local)
                tests.append(dict(site=site,year=yr,hist=hist,n=len(target),deaths=target.dead.sum(),
                                  donor_n=len(local),pred_B=p0,pred_history=p1,
                                  brier_B_sum=((target.dead-p0)**2).sum(),
                                  brier_history_sum=((target.dead-p1)**2).sum() if len(local) else np.nan))
    x=pd.concat(assembled,ignore_index=True)
    assert len(x)==465 and not x.duplicated(['id','year']).any()
    x['class']=pd.cut(x.age,[0,1,2,3,4,np.inf],labels=['1','2','3','4','5+'])
    x[x.age_group.eq('unknown')].groupby(['year','RecruitsNum']).dead.agg(['size','sum']).to_csv(OUT/'plantago_unknown_origin.csv')
    z=x[x.age_group.eq('older')&x.B]
    z.groupby(['year','hist']).dead.agg(['size','sum']).to_csv(OUT/'plantago_prior_state.csv')
    x.groupby(['year','class','B'],observed=True).dead.agg(['size','sum']).to_csv(OUT/'plantago_age_steps.csv')
    comparisons=[]
    for key in ['hist','last']:
        names=['prior_out','prior_in'] if key=='hist' else ['outside','inside']
        g=z[z[key].isin(names)].copy()
        g['earlier_outside']=g[key]==names[0]
        comparisons.append(within_site(g,'earlier_outside',key+' outside minus inside, older B'))
    for name,l,u in [('2 minus 1',[1],[2]),('3 minus 2',[2],[3]),('5+ minus 3-4',[3,4],list(range(5,12)))]:
        h=x[x.age.isin(l+u)].copy()
        h['older_bin']=h.age.isin(u)
        for subgroup,frame in [('all',h),('B',h[h.B])]:
            comparisons.append(within_site(frame,'older_bin',name+' '+subgroup))
    pd.DataFrame(comparisons).to_csv(OUT/'plantago_history_contrasts.csv',index=False)
    bd=[]
    for label,mask in [('pooled',x.year>0),('2015',x.year==2015),('2016',x.year==2016),
                       ('B',x.B),('outside B',~x.B)]:
        bd.append(dict(scope=label,**bounds(x,mask)))
    pd.DataFrame(bd).to_csv(OUT/'plantago_linked_bounds.csv',index=False)
    pd.DataFrame(tests).to_csv(OUT/'plantago_history_transfer.csv',index=False)


if __name__=='__main__':
    main()
