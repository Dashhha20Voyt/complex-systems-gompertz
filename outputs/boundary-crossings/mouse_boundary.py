"""Observed threshold crossings and mortality at fixed-age landmarks in DRiDO."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy.linalg import expm
from scipy.optimize import brentq, minimize

OUT = Path(__file__).resolve().parent
sys.path.insert(0,str(OUT.parent/'fi-stop-test'))
from drido_weight import source_tables

H = 60


def build():
    weights, info = source_tables()
    long = weights[weights.age>=180].sort_values(['MouseID','age'])
    long = long.merge(info[['MouseID','Cohort','Diet','SurvDays','Died','COE']],on='MouseID',validate='m:1')
    records=[]
    for label,g in long.groupby('MouseID'):
        mouse=g.iloc[0]
        for age in [450,900]:
            days=mouse.SurvDays-age
            prior=g[g.age<=age]
            if days<=0 or len(prior)<3 or age-prior.age.iloc[-1]>14:
                continue
            dead=bool(mouse.Died and mouse.COE!='Missing (MSG)' and days<=H)
            known=dead or days>=H
            future=g[(g.age>age)&(g.age<=age+H)&(g.age<mouse.SurvDays)]
            peak=prior.weight.max()
            for cut in [.80,.85]:
                b=int(prior.weight.iloc[-1]<=cut*peak)
                cross=(future.weight<=cut*peak).to_numpy()
                state_end=np.nan
                if dead:
                    state_end=2
                elif known and len(future) and future.age.iloc[-1]>=age+H-14:
                    state_end=int(cross[-1])
                rec=dict(mouse=label,cohort=mouse.Cohort,diet=mouse.Diet,age=age,cut=cut,B=b,
                         known=known,dead=int(dead),end=state_end,visits=len(future),
                         follow=min(H,days),first=(future.age.iloc[np.flatnonzero(cross)[0]]-age
                                                   if cross.any() else np.nan))
                for stride in [1,2,4]:
                    for offset in range(stride):
                        rec[f'hit_{stride}_{offset}']=bool(b or cross[offset::stride].any())
                records.append(rec)
    return pd.DataFrame(records)


def descriptive(a,keys):
    rows=[]
    for group,g in a.groupby(keys):
        labels=dict(zip(keys,group if isinstance(group,tuple) else (group,)))
        obs=g[g.known]; d=obs[obs.dead==1]
        r=dict(**labels,n=len(g),unknown=int((~g.known).sum()),events=len(d),
               fraction_B=g.B.mean(),capture_baseline=d.B.mean(),risk=obs.dead.mean())
        for s in [0,1]:
            z=g[g.B==s]; measured=z[z.known]
            r.update({f'n{s}':len(z),f'd{s}':int(z.dead.sum()),f'risk{s}':measured.dead.mean(),
                      f'min{s}':z.dead.mean(),f'max{s}':(z.dead+(~z.known)).mean()})
        if obs.B.nunique()==2:
            assert np.isclose(r['risk'],(1-obs.B.mean())*r['risk0']+obs.B.mean()*r['risk1'])
        for k in [1,2,4]:
            col=f'hit_{k}_{k-1}'; r[f'hit_deaths_{k}']=int(d[col].sum())
            offsets=[d[f'hit_{k}_{o}'].mean() for o in range(k)]
            r[f'capture_{k}']=d[col].mean()
            r[f'capture_{k}_offset_min']=min(offsets);r[f'capture_{k}_offset_max']=max(offsets)
        outside=d[d.B==0]
        r['initially_outside_deaths']=len(outside)
        r['later_seen_B']=int(outside.hit_1_0.sum())
        r['outside_no_followup_visit']=int((outside.visits==0).sum())
        lag=outside.loc[outside.hit_1_0]
        r['median_detected_to_death']=float((lag.follow-lag['first']).median())
        rows.append(r)
    return pd.DataFrame(rows)


def km_after_entry(a):
    rows=[]
    for (age,cut),g in a[a.B.eq(0)&a['first'].notna()].groupby(['age','cut']):
        dt=g.follow-g['first']
        for t in [7,14,30]:
            survival=1.
            events=g.loc[(dt<=t)&g.dead.eq(1)]
            for day,count in (events.follow-events['first']).value_counts().items():
                survival*=1-count/int((dt>=day).sum())
            rows.append(dict(age=age,cut=cut,delay=t,entries=len(g),risk_set=int((dt>=t).sum()),
                             events=len(events),km_risk=1-survival))
    return pd.DataFrame(rows)


def rates(train,test,keys):
    cnt=train.groupby(keys).dead.agg(['sum','size'])
    pred=test[keys].merge(cnt,left_on=keys,right_index=True,how='left',validate='m:1')
    assert pred['size'].notna().all()
    return ((pred['sum']+.5)/(pred['size']+1)).to_numpy()


def bootstrap(fold, col):
    rng=np.random.default_rng(7461)
    v=fold[col].to_numpy(); n=fold.n.to_numpy()
    sets=rng.integers(len(n),size=(12000,len(n)))
    return np.quantile(v[sets].sum(axis=1)/n[sets].sum(axis=1),[.025,.975])


def predictive(a):
    scores=[]
    for cut,g in a[a.known].groupby('cut'):
        for cohort,test in g.groupby('cohort'):
            train=g[g.cohort!=cohort]
            out=dict(cut=cut,cohort=cohort,n=len(test))
            for key,by in [('age',['diet','age']),('B',['diet','B']),('both',['diet','age','B'])]:
                p=rates(train,test,by)
                out[key]=float(np.square(test.dead-p).sum())
            scores.append(out)
    f=pd.DataFrame(scores)
    f.to_csv(OUT/'mouse_fold_brier.csv',index=False)
    summary=[]
    for cut,g in f.groupby('cut'):
        for model in ['B','both','age']:
            v=g.assign(diff=g[model]-g.age)
            l,h=bootstrap(v,'diff')
            summary.append(dict(cut=cut,model=model,brier=g[model].sum()/g.n.sum(),
                                delta_vs_age=v['diff'].sum()/g.n.sum(),lower=l,upper=h))
    return pd.DataFrame(summary)


def age_effects(a):
    rows=[]
    for (cut,B),g in a[a.known].groupby(['cut','B']):
        t=g.groupby(['cohort','diet','age']).dead.agg(['sum','size']).unstack().dropna()
        n,d=t['size'],t['sum']
        weight=n[450]*n[900]/(n[450]+n[900])
        diff=d[900]/n[900]-d[450]/n[450]
        cg=pd.DataFrame({'n':weight,'num':weight*diff}).groupby(level='cohort').sum()
        l,h=bootstrap(cg,'num')
        rows.append(dict(cut=cut,B=B,cells=len(t),cohorts=len(cg),difference=cg.num.sum()/cg.n.sum(),lower=l,upper=h))
    return pd.DataFrame(rows)


def cross_age(a):
    rows=[]
    for (cut,cohort),held in a[a.known & a.age.eq(900)].groupby(['cut','cohort']):
        young=a[a.known & a.cut.eq(cut) & a.age.eq(450) & a.cohort.ne(cohort)]
        for diet,test in held.groupby('diet'):
            train=young[young.diet.eq(diet)]
            cnt=train.groupby('B').dead.agg(['sum','size']).reindex([0,1],fill_value=0)
            # Abstain if an initial state in the held-out group was never seen in training.
            cover=test.B.map(cnt['size'])>0
            test=test.loc[cover]
            p=test.B.map((cnt['sum']+.5)/(cnt['size']+1))
            rows.append(dict(cut=cut,cohort=cohort,diet=diet,n=len(test),excluded=int((~cover).sum()),
                             prediction_sum=p.sum(),deaths=test.dead.sum()))
    return pd.DataFrame(rows)


def short_intervals():
    # Descriptive sensitivity: start exactly at a weighing, so an unknown state
    # between the last measurement and an artificial landmark cannot create a jump.
    w,info=source_tables()
    w=w[w.age>=180].sort_values(['MouseID','age']).copy()
    w['peak']=w.groupby('MouseID').weight.cummax()
    w['visits']=w.groupby('MouseID').cumcount()+1
    w=w.merge(info[['MouseID','SurvDays','Died','COE','Diet']],on='MouseID',validate='m:1')
    w=w[w.age<w.SurvDays]
    rows=[]
    for age in [450,900]:
        h=w[w.age.between(age,age+7)].drop_duplicates('MouseID')
        h=h[(h.visits>=3)&(h.weight>.8*h.peak)]
        for label,g in [('All',h),*list(h.groupby('Diet'))]:
            delta=g.SurvDays-g.age
            for days in [7,14,28,60]:
                death=g.Died & g.COE.ne('Missing (MSG)') & (delta<=days)
                known=death | (delta>=days)
                rows.append(dict(age=age,diet=label,days=days,n=len(g),known=int(known.sum()),
                                 deaths=int(death.sum()),risk=death.sum()/known.sum()))
    return pd.DataFrame(rows)


def transition(r,recovery,d,b):
    q=np.array([[-r-b,r,b],[recovery,-recovery-d,d],[0.,0.,0.]])
    return expm(q)


def fit_panel(counts,allow_b,limit=40):
    # Rates are expressed per 60-day interval. Matrix orientation: from rows to columns.
    def matrix(x):
        return transition(*x) if allow_b else transition(*x,0.)
    def obj(x):
        return -np.sum((counts+.5)*np.log(np.clip(matrix(x)[:2],1e-14,1)))
    best=None
    for start in ([.25,.25,.6],[2.,1.,.2]):
        initial=start+([.08] if allow_b else [])
        res=minimize(obj,initial,bounds=[(0,limit)]*len(initial),method='L-BFGS-B',options={'ftol':1e-12})
        if res.success and (best is None or res.fun<best.fun):
            best=res
    if best is None:
        raise RuntimeError('No valid transition fit')
    return matrix(best.x),best.x


def fit_shared_b(tr,initial):
    # Age-specific entry, return, and boundary fatality; a common direct rate.
    def unpack(x):
        return [transition(*x[:3],x[6]),transition(*x[3:6],x[6])]
    def obj(x):
        return -sum(((n+.5)*np.log(np.clip(p[:2],1e-14,1))).sum() for p,n in zip(unpack(x),tr))
    best=None
    for b0 in [np.mean([v[-1] for v in initial]),.1]:
        start=np.r_[initial[0][:3],initial[1][:3],b0]
        res=minimize(obj,start,bounds=[(0,40)]*7,method='L-BFGS-B',options={'ftol':1e-11})
        if res.success and (best is None or res.fun<best.fun):
            best=res
    if best is None:
        raise RuntimeError('No valid shared-rate fit')
    return unpack(best.x)


def fit_cv(a):
    x=a[(a.cut==.8)&a.end.notna()].copy()
    scores=[]; paired={}
    for (age,diet),g in x.groupby(['age','diet']):
        for cohort,test in g.groupby('cohort'):
            train=g[g.cohort!=cohort]
            def counts(h):
                return np.bincount((3*h.B+h.end).astype(int),minlength=6).reshape(2,3)
            tr,te=counts(train),counts(test)
            rec=dict(age=age,diet=diet,cohort=cohort,n=len(test))
            for allow_b,name in [(False,'null'),(True,'free')]:
                mat,theta=fit_panel(tr,allow_b)
                rec[name]=-float((te*np.log(np.clip(mat[:2],1e-14,1))).sum())
                rec['at_upper_'+name]=bool(max(theta)>39.9)
                rec[name+'_wider_limit']=rec[name]
                if rec['at_upper_'+name]:
                    alt,_=fit_panel(tr,allow_b,80)
                    rec[name+'_wider_limit']=-float((te*np.log(np.clip(alt[:2],1e-14,1))).sum())
                if allow_b:
                    rec['model_b_per_day']=theta[-1]/H
                    paired.setdefault((diet,cohort),[]).append((age,tr,te,theta,rec))
            scores.append(rec)
    for vals in paired.values():
        vals.sort(key=lambda t:t[0])
        assert [v[0] for v in vals]==[450,900]
        mats=fit_shared_b([v[1] for v in vals],[v[3] for v in vals])
        for v,mat in zip(vals,mats):
            v[4]['shared_b']=-float((v[2]*np.log(np.clip(mat[:2],1e-14,1))).sum())
    f=pd.DataFrame(scores);f.to_csv(OUT/'mouse_ctmc_folds.csv',index=False)
    cg=f.groupby('cohort')[['null','free','shared_b','n']].sum()
    cg['diff']=cg.free-cg.null
    l,h=bootstrap(cg,'diff')
    cg['age_b_diff']=cg.free-cg.shared_b
    sl,sh=bootstrap(cg,'age_b_diff')
    return dict(n=int(cg.n.sum()),null_loss=cg.null.sum()/cg.n.sum(),free_loss=cg.free.sum()/cg.n.sum(),
                difference=cg['diff'].sum()/cg.n.sum(),lower=l,upper=h,
                upper_rate_null=int(f.at_upper_null.sum()),upper_rate_free=int(f.at_upper_free.sum()),
                wider_limit_difference=(f.free_wider_limit-f.null_wider_limit).sum()/cg.n.sum(),
                shared_b_loss=cg.shared_b.sum()/cg.n.sum(),
                free_minus_shared=cg.age_b_diff.sum()/cg.n.sum(),age_b_lower=sl,age_b_upper=sh)


if __name__=='__main__':
    r2=brentq(lambda r:transition(r,0,2,0)[0,1]-transition(1,0,2,0)[0,1],3,100)
    for r in [1,r2]:
        print('r=',r,'P=',transition(r,0,2,0)[:2].tolist())
    frame=build()
    descriptive(frame,['cut','age']).to_csv(OUT/'mouse_risks.csv',index=False)
    descriptive(frame,['cut','age','diet']).to_csv(OUT/'mouse_risks_by_diet.csv',index=False)
    predictive(frame).to_csv(OUT/'mouse_brier.csv',index=False)
    age_effects(frame).to_csv(OUT/'mouse_age.csv',index=False)
    cross_age(frame).to_csv(OUT/'mouse_cross_age.csv',index=False)
    short_intervals().to_csv(OUT/'mouse_short_intervals.csv',index=False)
    km_after_entry(frame).to_csv(OUT/'mouse_after_entry.csv',index=False)
    pd.DataFrame([fit_cv(frame)]).to_csv(OUT/'mouse_ctmc.csv',index=False)
