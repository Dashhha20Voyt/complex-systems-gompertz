"""Three-wave diagnostics of state-dependent change, with cohorts held out."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy.stats import t as student

OUT=Path(__file__).resolve().parent
OLD=OUT.parent/'phase-ceilings'
sys.path.insert(0,str(OLD))
from sensitivity import estimates


def build():
    surv=pd.read_csv(OLD/'drido.csv.gz')
    fi=pd.read_csv(OUT/'fi-input.csv.gz')
    sys.path.insert(0,str(OUT.parent/'fi-stop-test'))
    from drido_weight import source_tables
    weights,_=source_tables()
    panels=[]
    for label,tags in [('fi_early',['Y1A','Y1B','Y2A']),('fi_post',['Y1B','Y2A','Y2B'])]:
        sel={'MouseID':'MouseID'}
        for i,k in enumerate(tags):
            sel[k+'_Frailty_Frailty']='y'+str(i)
            sel[k+'_Frailty_AgeInDays']='t'+str(i)
        panels.append(fi[list(sel)].rename(columns=sel).assign(measure=label))
    # Three equally spaced planned weigh-ins, with at most 4 days' timing error.
    subs=[]
    for i,age in enumerate([300,450,600]):
        g=weights[weights.age.between(age-4,age+4)].copy()
        g['gap']=(g.age-age).abs()
        g=g.sort_values(['gap','age']).drop_duplicates('MouseID').set_index('MouseID')
        # Decline in mass is positive on the oriented damage scale.
        subs.append(pd.DataFrame({'y'+str(i):-g.weight,'t'+str(i):g.age}))
    panels.append(pd.concat(subs,axis=1).reset_index().assign(measure='weight'))
    panel=pd.concat(panels).merge(surv,on='MouseID',validate='many_to_one')
    panel.to_csv(OUT/'measurements.csv.gz',index=False)
    return panel,surv


def summary(g):
    a=(g.t1-g.t0).to_numpy();b=(g.t2-g.t1).to_numpy()
    if not ((a>0)&(b>0)).all(): raise ValueError('Non-monotone observation times')
    y0,y1,y2=[g[k].to_numpy() for k in ['y0','y1','y2']]
    u=y1-y0;w=y2-y1
    v01=u.sum()/a.sum();v12=w.sum()/b.sum();v=(u+w).sum()/(a+b).sum()
    # Remove cohort means within the diet. Preserve the actual time between visits.
    values=pd.DataFrame(dict(y0=y0,y1=y1,rate01=u/a,rate12=w/b,
                        u=u-v*a,w=w-v*b,uw=u+w-v*(a+b)),index=g.index)
    residual=values-values.groupby(g.cluster).transform('mean')
    cv=residual.T @ residual/(len(g)-g.cluster.nunique())
    def c(x,y):return cv.at[x,y]
    return pd.Series(dict(v01=v01,v12=v12,drift_change=v12-v01,
            naive=c('y1','rate12')*180,lag=c('y0','rate12')*180,
            past_to_change=c('y0','rate01')*180,
            first_stage=c('y0','y1'),sigma2=(c('uw','uw')-c('u','u'))/np.mean(b),
            sigma2_alt=(c('uw','uw')-c('w','w'))/np.mean(a),
            tau2=-c('u','w')))


def main():
    data=OUT/'measurements.csv.gz'
    if data.exists():
        panel=pd.read_csv(data)
        surv=pd.read_csv(OLD/'drido.csv.gz' if OLD.exists() else OUT/'drido.csv.gz')
    else:
        panel,surv=build()
    all_rows=[];test_rows=[];coverage=[]
    for (measure,diet),raw in panel.groupby(['measure','site']):
        g=raw.dropna(subset=['t0','t1','t2','y0','y1','y2']).copy()
        assert g.MouseID.is_unique and (g.time>=g.t2).all()
        coverage.append(dict(measure=measure,diet=diet,enrolled=len(surv[surv.site==diet]),
                    at_wave0=raw.y0.notna().sum(),complete=len(g),t0=g.t0.median(),t1=g.t1.median(),t2=g.t2.median(),
                    t2max=g.t2.max(),dt01=(g.t1-g.t0).mean(),dt12=(g.t2-g.t1).mean()))
        # Earliest FI wave straddles the age-180 diet assignment in the first lag.
        # First post-diet FI triple finishes after day 630. Start its target at day 720.
        start=540 if measure=='fi_post' else 450
        assert g.t2.max()<start+180
        params=summary(g)
        for block in ['cluster','Generation']:
            labels=g[block].unique()
            deletions=pd.DataFrame([summary(g[g[block]!=c]) for c in labels])
            k=len(labels);err=deletions.std()*(k-1)/np.sqrt(k)
            for name,val in params.items():
                rad=student.ppf(.975,k-1)*err[name]
                all_rows.append(dict(measure=measure,diet=diet,block=block,parameter=name,
                                     value=val,lo=val-rad,hi=val+rad))
        for tr,te in [('W1','W2'),('W2','W1')]:
            train=g[g.cluster.str.endswith(tr)]
            test=surv[(surv.site==diet)&surv.cluster.str.endswith(te)]
            m,n=estimates(test,start,180)
            B=1000*(n-5/3*m)
            se=np.std(B[1:],ddof=1)*(len(B)-2)/np.sqrt(len(B)-1)
            rad=student.ppf(.975,len(B)-2)*se
            q=summary(train)
            test_rows.append(dict(measure=measure,diet=diet,train=tr,test=te,n_train=len(train),
                n_target=test.time.gt(start).sum(),start=start,first_scored=start+180,
                cov3=q.lag,cov2=q.naive,B=B[0],B_lo=B[0]-rad,B_hi=B[0]+rad,
                match_lag=(q.lag>0)==(B[0]>0),match_naive=(q.naive>0)==(B[0]>0)))
    pd.DataFrame(all_rows).to_csv(OUT/'drift.csv',index=False)
    pd.DataFrame(coverage).to_csv(OUT/'coverage.csv',index=False)
    t=pd.DataFrame(test_rows)
    t.to_csv(OUT/'mouse_holdout.csv',index=False)
    print(t.groupby('measure').agg(matches=('match_lag','sum'),naive_matches=('match_naive','sum'),
        positive_cov=('cov3',lambda a:(a>0).sum()),positive_B=('B',lambda a:(a>0).sum())))


if __name__=='__main__':main()
