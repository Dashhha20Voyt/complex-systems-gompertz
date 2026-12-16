"""Reproduce the age-specific marker audit and the environment-matched transfer tests."""
from pathlib import Path
import hashlib
import sys
import numpy as np
import pandas as pd

OUT = Path(__file__).resolve().parent
ROOT = OUT.parents[1]
sys.path.insert(0, str(OUT.parent / 'terminal-lag'))
from animals import load, classify, CONTRASTS, MARGIN, assess


def save(name, rows):
    pd.DataFrame(rows).to_csv(OUT / (name + '.csv'), index=False)


def paired():
    w, _, _ = load('worm')
    keys = ['Experiment', 'Plate.Name', 'Group.ID']
    raw = ROOT / 'work/terminal-lag/manual.csv.gz'
    assert hashlib.sha256(raw.read_bytes()).hexdigest() == 'a649f346de03fa7c892d2c8857396b5a539394adaa12d6a9dccfd5175e55fcd3'
    h = pd.read_csv(raw)
    m = h.merge(w[keys + ['cell', 'unit', 'U']], on=keys, validate='1:1')
    m = m.rename(columns={'movement_cessation':'hand', 'expansion':'death', 'U':'auto'})
    assert len(m) == 922 and np.isfinite(m[['hand','death','auto']]).all().all()
    return split_plates(m)


def split_plates(m):
    # Balance numbers within experiment using plate sizes only.
    folds = {}
    for cell, g in m.groupby('cell'):
        sizes = g.groupby('unit').size().sort_index().sort_values(ascending=False, kind='stable')
        counts = np.zeros(4, int)
        for plate, n in sizes.items():
            arm = int(counts.argmin())
            counts[arm] += n
            folds[plate] = arm
        assert counts.min() > 0
    m['arm'] = m.unit.map(folds)
    return m


def groups(df):
    yield 'pooled_descriptive', df
    yield from df.groupby('cell')


def animal_age(g, species, edges):
    rows = []
    for cell, h in groups(g):
        u, t = h.hand.to_numpy(), h.death.to_numpy()
        usable = u <= t
        for l, r in zip(edges, edges[1:]):
            ev = (l < u) & (u <= r) & usable
            risk = np.minimum(u,t) > l
            deaths = (l < t) & (t <= r)
            yes = deaths & usable
            entry = dict(species=species, cell=cell, left=l, right=r, risk_set=risk.sum(),
                         first_markers=ev.sum(), observed_risk=ev.sum()/risk.sum() if risk.any() else np.nan,
                         deaths=deaths.sum(), marker_by_death=yes.sum(), marker_before_death=(deaths & (u<t)).sum(),
                         deaths_without_marker=(deaths & ~usable).sum())
            if species=='fly':
                # If visible positives are specific and irreversible but may be late,
                # onset by the end of observation may precede the first positive.
                # With no validated negative, interval-specific onset has zero lower
                # bound after entry, and its upper bound is the number still eligible.
                entry['upper_count_missed_among_deaths']=int((deaths & ~usable).sum())
                entry['lower_count_missed_among_deaths']=0
                if l>=14:
                    entry['onset_count_lower_without_validated_negatives']=0
                    entry['onset_count_upper_without_validated_negatives']=int(risk.sum())
                else:
                    entry['observed_risk']=np.nan
                    entry['risk_set']=np.nan
            if species=='worm':
                for step in (1, 4):
                    # The expected fraction missed by a periodic visit with a uniform random phase.
                    p = np.minimum(1, (t[ev]-u[ev])/step)
                    entry[f'expected_miss_period_{step}d'] = 1-p.mean() if len(p) else np.nan
            if ev.any():
                entry['median_registered_lag_days']=np.median(t[ev]-u[ev])
            rows.append(entry)
    return rows


def band(x, start, step):
    return np.ceil((np.round(x,8)-start)/step).astype(int)


def local_values(ref_band, values, key):
    dist = np.abs(ref_band-key)
    return values[dist==dist.min()]


def after_delay(u, weights, ref_u, ref_d, grid, start, step):
    age = band(u, start, step)
    donors = band(ref_u, start, step)
    surv = np.zeros(len(grid))
    for k in np.unique(age):
        lag = np.sort(local_values(donors, ref_d, k))
        idx = age==k
        thresholds = np.round(grid[None,:]-u[idx,None],8)
        prob = 1-np.searchsorted(np.round(lag,8), thresholds, side='right')/len(lag)
        surv += np.sum(weights[idx,None]*prob, axis=0)
    return surv


def correct_times(values, donor, start, step):
    db = band(donor.auto.to_numpy(),start,step)
    err = (donor.hand-donor.auto).to_numpy()
    times, weights = [], []
    n = len(values)
    for x, k in zip(values, band(values,start,step)):
        e = local_values(db, err, k)
        times.extend(x+e)
        weights.extend([1/(n*len(e))]*len(e))
    assert np.isclose(sum(weights),1)
    return np.array(times), np.array(weights)


def machine_validation(m):
    path=ROOT/'work/terminal-lag/hmm_test.csv.gz'
    assert hashlib.sha256(path.read_bytes()).hexdigest()=='3124346e70b2fd825491a54f1de5cb153cb0154f06ad82792f965e61420f4c48'
    x=pd.read_csv(path,low_memory=False)
    x=x[x['Cross.Validation.Info'].eq('experiment')].copy()
    u='movement.cessation.'
    x['hand']=x[u+'time.by.hand..days.'].where(x[u+'identified.by.hand.'].eq('y'))
    x['auto']=x[u+'time.by.machine..days.'].where(x[u+'identified.by.machine.'].eq('y'),np.inf)
    t='death.associated.expansion.start.'
    x['death']=x[t+'time.by.hand..days.'].where(x[t+'identified.by.hand.'].eq('y'))
    assert x.hand.notna().all()
    keys=['Experiment','Plate.Name','Group.ID']
    rows=[]; summary=[]
    x['cell']=x.Experiment+'/'+x['Animal.Details'].fillna('unknown')
    for approach,h in x.groupby('Analysis.Approach'):
        assert not h.duplicated(keys).any()
        z=h.auto.to_numpy();a=h.hand.to_numpy()
        both=np.isfinite(z)
        summary.append(dict(algorithm=approach,n=len(h),never_seen=(~both).sum(),
                            correct_day=(np.ceil(a)==np.ceil(z)).sum(),
                            median_abs_error_days=np.median(np.abs(a[both]-z[both]))))
        if approach!='flexible_3D':continue
        for cell,sub in groups(h):
            for edges,label in [(np.arange(0,51),'days'),(np.r_[0,np.arange(6,47,4),50],'bands')]:
                a,z=sub.hand.to_numpy(),sub.auto.to_numpy()
                for l,r in zip(edges,edges[1:]):
                    ideal=(a>l)&(a<=r); observed=(z>l)&(z<=r)
                    rows.append(dict(cell=cell,grid=label,left=l,right=r,manual_events=ideal.sum(),
                            same_bin=(ideal&observed).sum(),machine_earlier=(ideal&(z<=l)).sum(),
                            machine_later=(ideal&np.isfinite(z)&(z>r)).sum(),
                            no_machine_event=(ideal&~np.isfinite(z)).sum(),
                            machine_only_in_bin=(observed&~ideal).sum()))
    save('machine_detection',rows);save('machine_algorithms',summary)
    # The all-spans table supplies identifiers and conditions only for this comparison.
    c=x.loc[x['Analysis.Approach'].eq('flexible_3D'),keys+['hand','death','auto']]
    c=c.merge(m[keys+['cell','unit']],on=keys,validate='1:1')
    assert c.death.notna().all()
    eligible=c.groupby('cell').unit.transform('nunique')>=4
    return split_plates(c[eligible].copy())


def risk(s):
    with np.errstate(divide='ignore',invalid='ignore'):
        return 1-s[...,1:]/s[...,:-1]


def validate(groups_v, grid):
    # Conditional uncertainty in the observed validation curve, not the fitted donor distributions.
    rng = np.random.default_rng(8561)
    curves = []
    for v in groups_v:
        counts = v.groupby('unit').size().to_numpy()
        split = [x.death.to_numpy() for _,x in v.groupby('unit')]
        alive = np.stack([(d[:,None]>grid).sum(axis=0) for d in split])
        w = rng.exponential(size=(3500,len(counts)))
        curves.append((w@alive)/(w@counts)[:,None])
    return risk(np.mean(curves,axis=0))


def evaluate(cells, rot, species, grid, sizes, forecasts, errors):
    # Equal initial weight per environment. Pool survival first, then condition on survival.
    methods = cells[0][1].keys()
    s = {m:np.mean([c[1][m] for c in cells],axis=0) for m in methods}
    for method, v in s.items():
        assert (v >= -1e-8).all() and (v <= 1+1e-8).all() and (np.diff(v)<=1e-8).all()
    vals = [v for _,_,v,_ in cells]
    ns = np.sum([(v.death.to_numpy()[:,None]>grid).sum(axis=0) for v in vals],axis=0)
    boot = validate(vals,grid)
    for env, ss in [('equal_environments',s)]+[(k,v) for k,v,_,_ in cells]:
        for method,surv in ss.items():
            rr = risk(surv)
            for i,(l,r) in enumerate(zip(grid,grid[1:])):
                forecasts.append(dict(species=species,rotation=rot,cell=env,method=method,left=l,right=r,
                                      survival_left=surv[i],survival_right=surv[i+1],risk=rr[i]))
    for ix,w in [(0,'early'),(3,'late')]:
        sl=slice(ix,ix+4)
        obs=risk(s['observed'])[sl]
        for key in methods:
            qs=risk(s[key])[sl]
            tag=classify(qs)
            verified='not_evaluated'
            if key=='observed':
                verified='unclear'
                b=boot[:,sl]
                if ns[ix:ix+4].min()>=25 and (-np.diff(ns)[sl]).min()>=5 and np.isfinite(b).all() and (b>0).all():
                    diffs=np.array([np.log(b[:,j]/b[:,i]) for i,j in CONTRASTS])
                    lo,hi=np.quantile(diffs,[.005,.995],axis=1)
                    verified=assess(tag,lo,hi,MARGIN)
            entry=dict(species=species,rotation=rot,window=w,method=key,point_class=tag,
                               validation_interval_class=verified,mae=np.abs(qs-obs).mean(),
                               n_env=len(cells),n_validation=int(sum(len(v) for v in vals)),
                               min_at_risk=int(ns[sl].min()),min_deaths=int((-np.diff(ns)[sl]).min()))
            if key!='observed':
                refs={'worm':['marker_only','delay'], 'fly':['donor_deaths'],
                      'worm_daily_replay':['delay_seen_only','reference_without_visits']}[species]
                for ref in refs:
                    paired_error=(np.abs(boot[:,sl]-qs)-np.abs(boot[:,sl]-risk(s[ref])[sl])).mean(axis=1)
                    if np.isfinite(paired_error).all():
                        low,high=np.quantile(paired_error,[.025,.975])
                        entry['conditional_delta_low_vs_'+ref]=low
                        entry['conditional_delta_high_vs_'+ref]=high
            errors.append(entry)
    for k,_,v,roles in cells:
        sizes.append(dict(species=species,rotation=rot,cell=k,n_validation=len(v),**roles))
    return s


def worm_test(m, sizes, forecasts, errors):
    grid=np.arange(6,35,4)
    for rot in range(4):
        cells=[]
        for k,g in m.groupby('cell'):
            a,b,c,v=[g[g.arm==(rot+i)%4] for i in range(4)]
            assert len(set.intersection(set(a.unit),set(v.unit)))==0
            x=c.auto.to_numpy()
            keep=np.isfinite(x); unseen=1-keep.mean()
            uniform=np.ones(keep.sum())/len(x)
            donors=a[np.isfinite(a.auto)]
            z,p=correct_times(x[keep],donors,6,4)
            p*=keep.mean()
            # Missing machine records remain unresolved unless observed among timing donors.
            absent=a[~np.isfinite(a.auto)]
            unresolved=unseen
            if unseen and len(absent):
                z=np.r_[z,absent.hand];p=np.r_[p,np.full(len(absent),unseen/len(absent))]
                unresolved=0
            d=b[b.death>=b.hand]
            assert len(d)>0
            lag=(d.death-d.hand).to_numpy()
            u=d.hand.to_numpy()
            ss={'marker_only':(x[:,None]>grid).mean(axis=0),
                'delay':after_delay(x[keep],uniform,u,lag,grid,6,4)+unseen,
                'timing_and_delay':after_delay(z,p,u,lag,grid,6,4)+unresolved,
                'donor_deaths':(b.death.to_numpy()[:,None]>grid).mean(axis=0),
                'observed':(v.death.to_numpy()[:,None]>grid).mean(axis=0)}
            cells.append((k,ss,v,dict(n_timing=len(a),n_lag=len(d),n_marker=len(c),
                                       n_invalid_lag=len(b)-len(d),validation_units=v.unit.nunique())))
        evaluate(cells,rot,'worm',grid,sizes,forecasts,errors)


def cadence_test(m,sizes,forecasts,errors):
    """A virtual daily observer on real hand-labelled trajectories; reference arms are disjoint."""
    m=m[m.hand<=m.death].copy()
    period=1.0
    grid=np.arange(6,35,4)
    phase=np.array([int.from_bytes(hashlib.sha256(
        f'daily-visit/{u}/{i}'.encode()).digest()[:8],'big')/2**64
        for u,i in zip(m.unit,m['Group.ID'])])
    next_visit=phase+np.ceil(m.hand.to_numpy()-phase)
    m['visit']=np.where(next_visit<m.death,next_visit,np.inf)
    for rot in range(4):
        cells=[]
        for k,g in m.groupby('cell'):
            a,b,c,v=[g[g.arm==(rot+i)%4] for i in range(4)]
            au=a.hand.to_numpy()
            end=np.minimum(au+period,a.death.to_numpy())
            # Integrate the uniform visit phase exactly in the reference sample.
            miss=1-(end-au)/period
            seen=c.visit[np.isfinite(c.visit)].to_numpy()
            p0=1-len(seen)/len(c)
            assert miss.sum()>0
            mass=p0*miss/miss.sum()
            for label,n in zip(*np.unique(band(seen,6,4),return_counts=True)):
                # If a training age bin has no observable transitions, use the
                # closest occupied bin; ties pool the two bins.
                possibilities=range(band(au.min(),6,4),band(end.max(),6,4)+1)
                kernels={}
                for j in possibilities:
                    l,r=6+4*(j-1),6+4*j
                    w=np.maximum(0,np.minimum(end,r)-np.maximum(au,l))/period
                    if w.sum()>0:
                        kernels[j]=w
                distance=min(abs(j-label) for j in kernels)
                w=sum(w for j,w in kernels.items() if abs(j-label)==distance)
                mass+=(n/len(c))*w/w.sum()
            assert np.isclose(mass.sum(),1)
            bu=b.hand.to_numpy()
            dt=(b.death-b.hand).to_numpy()
            ss={'delay_seen_only':after_delay(seen,np.ones(len(seen))/len(c),bu,dt,grid,6,4)+p0,
                'misses_and_delay':after_delay(au,mass,bu,dt,grid,6,4),
                'reference_without_visits':after_delay(au,np.ones(len(a))/len(a),bu,dt,grid,6,4),
                'observed':(v.death.to_numpy()[:,None]>grid).mean(axis=0)}
            cells.append((k,ss,v,dict(n_timing=len(a),n_lag=len(b),n_marker=len(c),
                         n_daily_seen=len(seen),n_daily_missed=len(c)-len(seen),validation_units=v.unit.nunique())))
        evaluate(cells,rot,'worm_daily_replay',grid,sizes,forecasts,errors)


def fly_test(g,sizes,forecasts,errors):
    grid=np.arange(14,85,10)
    bounds=[];examples=[]
    for rot in range(3):
        cells=[]
        for k,h in g.groupby('cell'):
            d,m,v=[h[h.fold==(rot+i)%3] for i in range(3)]
            ok=d[np.isfinite(d.hand)]
            if min(len(ok),len(m),len(v))==0:
                continue
            hit=m[np.isfinite(m.hand)]
            p0=1-len(hit)/len(m)
            u=hit.hand.to_numpy()
            a=after_delay(u,np.ones(len(u))/len(m),ok.hand.to_numpy(),
                          (ok.death-ok.hand).to_numpy(),grid,14,10)
            ss={'marker_only':(m.hand.to_numpy()[:,None]>grid).mean(axis=0),
                'delay':a+p0,'donor_deaths':(d.death.to_numpy()[:,None]>grid).mean(axis=0),
                'observed':(v.death.to_numpy()[:,None]>grid).mean(axis=0)}
            cells.append((k,ss,v,dict(n_lag=len(ok),n_marker=len(m),missing_mass=p0,validation_units=v.unit.nunique())))
        s=evaluate(cells,rot,'fly',grid,sizes,forecasts,errors)
        p0=np.mean([c[3]['missing_mass'] for c in cells])
        a=s['delay']-p0
        # All unmarked animals may survive the interval or die in it.
        lo=(a[:-1]-a[1:])/(a[:-1]+p0)
        hi=(a[:-1]-a[1:]+p0)/(a[:-1]+p0)
        for l,r,x,y in zip(grid,grid[1:],lo,hi):
            bounds.append(dict(rotation=rot,left=l,right=r,lower=x,upper=y,missing_mass=p0))
        for name,qs in [('rise',[.10,.15,.20,.30]),('plateau_after_rise',[.12,.20,.20,.20]),
                        ('fall',[.28,.25,.22,.18])]:
            # A common *standardized* profile; split the residual survival among cells
            # proportionally to their unmarked mass. No validation death is used.
            total=s['delay'][0]*np.r_[1,np.cumprod(1-np.array(qs))]
            rem=total-a[:5]
            valid=rem.min()>=-1e-10 and rem.max()<=p0+1e-10 and (np.diff(rem)<=1e-10).all()
            for j,item in enumerate(rem):
                examples.append(dict(rotation=rot,profile=name,feasible=valid,age=grid[j],
                                     unseen_survival_mass=item,recorded_survival_mass=a[j],
                                     total_survival=total[j],missing_mass=p0))
    save('fly_bounds',bounds)
    save('fly_compatible_profiles',examples)


def plants():
    g=pd.read_csv(ROOT/'work/data32/plant.csv').query('Individual!=90').copy()
    g['cell']=g.Block.astype(str)+'/'+g['Competition Treatment']
    rec=[]
    for ident,h in g.groupby('Individual'):
        live=h[h.Mortality.eq('alive')]
        deaths=h.loc[h.Mortality.eq('dead'),'Month']
        zeros=live.loc[live['Total Leaf #'].eq(0),'Month']
        pos=live.loc[live['Total Leaf #'].gt(0),'Month']
        death=deaths.min() if len(deaths) else np.inf
        hit=zeros.min() if len(zeros) else np.inf
        assert pos.max()<min(death,hit) and (len(deaths)==0 or live.Month.max()<death)
        rec.append(dict(id=ident,age=h.Age.iloc[0],cell=h.cell.iloc[0],death=death,hit=hit,
                        left=pos.max(),right=min(hit,death)))
    p=pd.DataFrame(rec)
    rows=[]; tot=[]; transfer=[]
    for age,ph in p.groupby('age'):
        for cell,h in groups(ph):
            death=h.death.to_numpy(); hit=h.hit.to_numpy()
            confirmed=np.isfinite(hit)
            tot.append(dict(age=age,cell=cell,n=len(h),marked=confirmed.sum(),deaths=np.isfinite(death).sum(),
                            unmarked_deaths=(np.isfinite(death)&~confirmed).sum()))
            for l in range(13):
                r=l+1
                at=(np.minimum(hit,death)>l)
                ev=(hit>l)&(hit<=r)
                L,R=h.left.to_numpy(),h.right.to_numpy()
                forced=(L>=l)&(R<=r)
                rows.append(dict(age=age,cell=cell,left_month=l,right_month=r,risk_set=at.sum(),
                        markers=ev.sum(),marker_risk=ev.sum()/at.sum() if at.any() and r<13 else np.nan,
                        deaths=((death>l)&(death<=r)).sum(),alive_at_start=(death>l).sum(),
                        leaves_measured_at_end=len(g[(g.Month==r)&g.Individual.isin(h.id)&g.Mortality.eq('alive')].dropna(subset=['Total Leaf #'])),
                        minimum_optional=int((forced&confirmed).sum()),minimum_obligatory=int(forced.sum()),
                        maximum_either=int(((L<r)&(R>l)).sum()),initial_cohort=len(h)))
    # Physical field block held out. Compare the same survey, competition and age;
    # donor plants supply frequency of zero leaves at the START of this survey interval.
    g['block']=g.Block.str[0]
    next_status=g[['Individual','Month','Mortality']].rename(columns={'Mortality':'next'})
    next_status['Month']-=1
    visits=g[g.Mortality.eq('alive')].merge(next_status,on=['Individual','Month'],validate='1:1')
    visits=visits[visits.next.isin(['alive','dead'])].copy()
    visits['hit']=visits['Total Leaf #'].eq(0)
    visits['recorded']=visits['Total Leaf #'].notna()
    visits['died']=visits.next.eq('dead')
    for block in sorted(visits.block.unique()):
        by=['Age','Competition Treatment','Month']
        test=visits[visits.block==block].groupby(by).agg(n=('died','size'),dead=('died','sum'))
        train=visits[visits.block!=block].groupby(by).agg(n_measured=('recorded','sum'),hits=('hit','sum'))
        joint=test.join(train,how='inner').query('n_measured>0').reset_index()
        joint=joint[joint.groupby(by[1:]).Age.transform('nunique')==2].copy()
        joint['pred']=joint.hits/joint.n_measured
        joint['actual']=joint.dead/joint.n
        # One-visit lag for the operational marker, tested rather than learned in the held-out block.
        for (env,age),h in joint.groupby(['Competition Treatment','Age']):
            transfer.append(dict(block=block,competition=env,age=age,n_months=len(h),
                                 predicted=h.pred.mean(),observed=h.actual.mean()))
    save('plant_age_by_visit',rows);save('plant_age_summary',tot);save('plant_transfer',transfer)


if __name__=='__main__':
    m=paired()
    f=load('fly')[0].rename(columns={'U':'hand'})
    assert f.death.equals(f['T'])
    # Additional end bins cover the entire observed study, including the single day-13 fly marker.
    edges_w=np.r_[0,np.arange(6,39,4),42]
    edges_f=np.r_[0,np.arange(14,125,10)]
    save('animal_age_bands',animal_age(m,'worm',edges_w)+animal_age(f,'fly',edges_f))
    save('animal_daily',animal_age(m,'worm',np.arange(0,42))+animal_age(f,'fly',np.arange(0,125)))
    sizes=[];forecasts=[];errors=[]
    worm_test(machine_validation(m),sizes,forecasts,errors)
    cadence_test(m,sizes,forecasts,errors)
    fly_test(f,sizes,forecasts,errors)
    save('test_groups',sizes);save('forecasts',forecasts);save('performance',errors)
    plants()
