"""Exploratory landmark analysis of two open longitudinal data sets.

Usage: python analyze.py INPUT_DIRECTORY OUTPUT_DIRECTORY
Run prepare.py first. Requires numpy and pandas.
"""
import sys
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

raw, out = map(Path, sys.argv[1:3])
out.mkdir(parents=True, exist_ok=True)


def first_crossing(values, threshold, upper):
    """Return visit of first observed crossing, or zero. Missing stays unknown."""
    for visit, x in enumerate(values, 1):
        if np.isfinite(x) and (x >= threshold if upper else x < threshold):
            return visit
    return 0


def window(row, threshold, recovered, horizon, horizon2):
    """Each step is one recorded year or one scheduled half-day test."""
    x = row[0]
    low = x < threshold
    after = row[1:horizon + 1]
    hit = first_crossing(after, recovered, True) if low else 0
    full = np.isfinite(after).all()
    recovery = float(bool(hit)) if low and (hit or full) else np.nan
    recur = np.nan
    if hit:
        future = row[hit + 1:hit + horizon2 + 1]
        relapse = first_crossing(future, threshold, False)
        if relapse or np.isfinite(future).all():
            recur = float(bool(relapse))
    return x, float(low), recovery, hit or np.nan, recur


def forest():
    d = pd.read_csv(raw / 'events.csv').dropna(subset=['Year'])
    # One exposure per site and drought, independently of the number of cores or
    # trees and before selecting trees with complete growth measurements.
    env_keys = ['SiteID', 'Year', 'Type']
    environment = d.groupby(env_keys, as_index=False).agg(
        habitat=('HabitatType', 'first'), regolith_water_loss_rate=('RWLR', 'first'),
        spei_min=('SPEI', 'min'), spei_max=('SPEI', 'max'),
        spei_values=('SPEI', 'nunique'))
    assert d.groupby(env_keys)[['HabitatType', 'RWLR']].nunique().eq(1).all().all()
    years = environment.Year.str.partition('-')
    environment['start_year'] = years[0].astype(int)
    environment['end_year'] = years[2].where(years[2].ne(''), years[0]).astype(int)
    environment['duration_years'] = environment.end_year - environment.start_year + 1
    environment = environment.sort_values(['SiteID', 'start_year'])
    previous_end = environment.groupby('SiteID').end_year.shift()
    environment['intervening_years_since_previous_catalogued_event'] = (
        environment.start_year - previous_end - 1).astype('Int64')
    environment.to_csv(out/'environment.csv', index=False)
    dates = pd.read_csv(raw / 'dating.csv')
    id_cols = ['SiteID', 'TreeID']
    # A reused core ID with disjoint calendars makes the tree identity ambiguous.
    duplicated = dates[dates.duplicated(id_cols + ['Core'], keep=False)]
    bad = set(duplicated.TreeID)
    dates = dates[~dates.TreeID.isin(bad)]
    first = dates.groupby(id_cols)['first'].min()
    d['start'] = d.Year.str.split('-').str[0].astype(int)
    calendar = d[['SiteID','start']].drop_duplicates()
    later = {k: sorted(g.start) for k,g in calendar.groupby('SiteID')}
    years = ['P4','P3','P2','P1'] + ['C' + str(j) for j in range(6)]
    span=dates.rename(columns={'first':'core_start','last':'core_end'})
    one = d[d.Type.eq('Short')].merge(span,on=id_cols+['Core'],validate='many_to_one')
    one = one[one.start.sub(4).ge(one.core_start)&one.start.le(one.core_end)].merge(first,on=id_cols)
    for year in range(1,6):
        one.loc[one.start+year>one.core_end,'C'+str(year)]=np.nan
    one = one.dropna(subset=years[:5]).copy()
    assert not one.duplicated(id_cols + ['Core','start']).any()
    assert (one[years].min().min() >= 0)
    # Ratio is on the scale of the tree's mean index; all cores used at baseline
    # must also be present at a subsequent visit to compare the same material.
    keys = id_cols + ['Species','start','first']
    group = one.groupby(keys)
    x = group[years].mean().where(group[years].count().eq(group.size(),axis=0))
    baseline = x[years[:4]].mean(axis=1)
    x = x[baseline > 0].div(baseline[baseline > 0],axis=0).reset_index()
    x['age'] = x.start - x['first'] + 1
    assert x.age.gt(0).all()
    x['next_gap'] = [min((n-y for n in later[s] if n>y),default=1000)
                     for s,y in zip(x.SiteID,x.start)]
    x['group'] = np.where(x.age < 60, 'early', 'late')
    x['cluster'] = x.SiteID
    x['stratum'] = x.SiteID + '/' + x.Species + '/' + x.start.astype(str)
    x['id'] = x.TreeID
    return x


def nematodes():
    with zipfile.ZipFile(raw / 'worm.zip') as archive:
        def table(name):
            path = f'SourceData_Figure3/{name}/{name}_N2.csv'
            return pd.read_csv(archive.open(path),header=None)
        src = table('StimulatedLocomotion').set_index(0)
        life = table('Lifespan')[0].to_numpy()
    times = src.index.to_numpy()
    assert np.allclose(np.diff(times[times<=life.max()]),.5) and src.shape[1]==len(life)==445
    assert not (np.isfinite(src.to_numpy()) & (times[:,None]>=life)).any()
    base = src.loc[2:4].median()
    base[src.loc[2:4].count()<3] = np.nan
    assert (base.dropna()>0).all()
    norm = src.div(base, axis=1)
    frames=[]
    for age in [6,14]:
        frame=pd.DataFrame({f'C{j}':norm.loc[age+j/2].values for j in range(9)})
        frame['prior']=norm.loc[age-.5].values
        frame['id']=src.columns
        frame['age']=age
        frame['group']='early' if age==6 else 'late'
        frame['life']=life
        frame['cluster']=frame.id
        frame['stratum']='N2'
        frames.append(frame[frame.C0.notna()])
    return pd.concat(frames,ignore_index=True)


def episodes(x, low, high, h, h2, dead=False):
    a=x.copy()
    cols=['C'+str(i) for i in range(1+h+h2)]
    # Death prevents further recovery or relapse; preserve it as a competing
    # outcome. -inf is not used as a relapse observation.
    vals=[window(row,low,high,h,h2) for row in a[cols].to_numpy()]
    names=['level','low','recovery','visit','recurrence']
    a[names]=vals
    if dead:
        complete=a.life<=a.age+h/2
        a.loc[a.low.eq(1)&a.recovery.isna()&complete,'recovery']=0.
        end=a.age+(a.visit+h2)/2
        a.loc[a.visit.notna()&a.recurrence.isna()&a.life.le(end),'recurrence']=0.
    a['initial_depth']=np.floor((a.level/low).clip(0,0.99999)*4).astype(int)
    return a


def report(a, label, low, high):
    summaries=[]
    contrasts=[]
    for k,g in a.groupby('group'):
        summaries.append(dict(sample=label,threshold=low,returned_at=high,group=k,
            n=len(g),individuals=g.id.nunique(),clusters=g.cluster.nunique(),
            mean_level=g.level.mean(),median_level=g.level.median(),low=int(g.low.sum()),
            recovery_known=g.recovery.count(),recovered=int(g.recovery.sum()),
            median_visit_among_returns=g.visit.median(),recurrence_known=g.recurrence.count(),
            recurrence=int(g.recurrence.sum())))
    for metric in ['level','low','recovery','recurrence']:
        for depth in ([False,True] if metric in ['recovery','recurrence'] else [False]):
            dat=a.dropna(subset=[metric]).copy()
            keys=['stratum']+(['initial_depth'] if depth else [])
            by=dat.groupby(keys+['group'])[metric].agg(['mean','size']).unstack('group').dropna()
            if by.empty or ('size','late') not in by or ('size','early') not in by:
                continue
            n0,n1=by['size']['early'],by['size']['late']
            weight=n0*n1/(n0+n1)
            delta=by['mean']['late']-by['mean']['early']
            effect=np.average(delta,weights=weight)
            # Bootstrap forest sites with all their trees/years. For worms,
            # resample the same animal at both ages and recompute strata.
            rng=np.random.default_rng(20261211)
            if label.startswith('forest'):
                site=by.index.get_level_values('stratum') if depth else by.index
                contrib=pd.DataFrame({'num':(weight*delta).values,'den':weight.values,
                                      'site':[s.split('/')[0] for s in site]}).groupby('site').sum()
                n_clusters=len(contrib)
                w=rng.multinomial(n_clusters,np.full(n_clusters,1/n_clusters),size=2000)
                boot=(w@contrib.num)/(w@contrib.den)
            else:
                # All animals, including those absent at an older landmark,
                # remain intact during resampling.
                ids=np.array(sorted(a.id.unique()))
                ix=pd.Index(ids)
                w=rng.multinomial(len(ids),np.full(len(ids),1/len(ids)),size=2000)
                numerator=np.zeros(2000)
                denominator=np.zeros(2000)
                for _,cell in dat.groupby(keys):
                    count=[]; total=[]
                    for age in ['early','late']:
                        b=cell[cell.group.eq(age)]
                        z=w[:,ix.get_indexer(b.id)]
                        count.append(z.sum(axis=1))
                        total.append(z@b[metric].to_numpy(dtype=float))
                    n,m=count
                    denom=np.where(n+m>0,n+m,1)
                    numerator+=(total[1]*n-total[0]*m)/denom
                    denominator+=n*m/denom
                boot=np.divide(numerator,denominator,out=np.full(2000,np.nan),where=denominator>0)
                n_clusters=dat.id.nunique()
            lo,hi=np.nanquantile(boot,[.025,.975])
            contrasts.append(dict(sample=label,threshold=low,returned_at=high,metric=metric,
                match_initial_depth=depth,strata=len(by),clusters=n_clusters,
                n_early=int(n0.sum()),n_late=int(n1.sum()),
                difference_late_minus_early=effect,bootstrap_lo=lo,bootstrap_hi=hi))
    return summaries,contrasts


def main():
    f,w=forest(),nematodes()
    summaries, contrasts=[],[]
    timing=[]
    followup=[]
    for name,x,threshold,high,h,h2 in [
        ('forest',f,.8,.9,3,2),('forest_low70',f,.7,.9,3,2),
        ('forest_no_new_drought',f[f.next_gap>5],.8,.9,3,2),
        ('forest_age40',f.assign(group=np.where(f.age<40,'early','late')),.8,.9,3,2),
        ('forest_age80',f.assign(group=np.where(f.age<80,'early','late')),.8,.9,3,2),
        ('worm',w,.5,.8,4,4),('worm_low40',w,.4,.8,4,4),
        ('worm_low60',w,.6,.8,4,4),('worm_survive14',w[w.life>14],.5,.8,4,4),
        ('worm_survive18',w[w.life>18],.5,.8,4,4),
        ('worm_fresh',w[w.prior>=.5],.5,.8,4,4)]:
        a=episodes(x,threshold,high,h,h2,name.startswith('worm'))
        if name in ['forest','worm']:
            print(name, 'rows/individuals',len(a),a.id.nunique(),
                  'sites or individuals',a.cluster.nunique(),
                  'species',a.Species.nunique() if 'Species' in a else 1)
            for age,b in a[a.low.eq(1)].groupby('group'):
                for visit in range(1,h+1):
                    cols=['C'+str(j) for j in range(1,visit+1)]
                    returned=b[cols].ge(high).any(axis=1)
                    unknown=(~returned)&b[cols].isna().any(axis=1)
                    if name=='worm':
                        unknown &= b.life>b.age+visit/2
                    timing.append(dict(sample=name,group=age,elapsed=visit/(2 if name=='worm' else 1),
                         n=len(b),returned_by=int(returned.sum()),unknown=int(unknown.sum())))
        if name=='forest':
            # The next *catalogued* drought must be a short event with a valid
            # measurement on the same tree. Never skip an intervening event.
            eligible=a[a.visit.notna()&a.visit.lt(a.next_gap)&a.next_gap.lt(1000)].copy()
            eligible['next_year']=eligible.start+eligible.next_gap
            next_event=a[['id','start','level']].rename(columns={'start':'next_year',
                                                                 'level':'later_level'})
            data=eligible.merge(next_event,on=['id','next_year'],validate='many_to_one')
            for age,g in data.groupby('group'):
                followup.append(dict(group=age,pairs=len(g),individuals=g.id.nunique(),
                    sites=g.cluster.nunique(),declines=int(g.later_level.lt(threshold).sum()),
                    median_years_to_drought=g.next_gap.median()))
        if name=='worm':
            # Two successive above-threshold readings reduce isolated measurement spikes.
            b=a[a.low.eq(1)]
            for age,g in b.groupby('group'):
                v=g[[f'C{i}' for i in range(1,h+1)]].ge(high).to_numpy()
                ok=(v[:,1:]&v[:,:-1]).any(axis=1)
                timing.append(dict(sample='worm_two_confirmations',group=age,elapsed=2,
                         n=len(g),returned_by=int(ok.sum()),unknown=0))
        s,c=report(a,name,threshold,high)
        summaries.extend(s)
        contrasts.extend(c)
    pd.DataFrame(summaries).to_csv(out/'counts.csv',index=False)
    pd.DataFrame(contrasts).to_csv(out/'contrasts.csv',index=False)
    pd.DataFrame(timing).to_csv(out/'timing.csv',index=False)
    pd.DataFrame(followup).to_csv(out/'next_drought.csv',index=False)


if __name__=='__main__':
    main()
