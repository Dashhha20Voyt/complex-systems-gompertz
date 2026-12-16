"""Cohort-level checks of timing, environment, window shifts and a candidate live marker."""
from pathlib import Path
import zipfile
import numpy as np
import pandas as pd
from test_windows import cumulative, ci, C2, C3

OUT=Path(__file__).resolve().parent


def estimates(g,a,h):
    clusters=sorted(g.cluster.unique())
    t, inc, _, _=cumulative(g,clusters)
    last=g.groupby('cluster').time.max().reindex(clusters).to_numpy()
    max_followup=np.r_[last.max(),[np.delete(last,i).max() for i in range(len(last))]]
    values=[]
    for l in (a+h,a+2*h):
        x=inc[:,(t>l)&(t<=l+h)].sum(axis=1)/h
        x[(max_followup<l+h)|(~np.isfinite(x))]=np.nan
        values.append(x)
    return tuple(values)


def record(g,a,h,**labels):
    m,n=estimates(g,a,h)
    row=dict(**labels,start=a,width=h,n=int(g.time.gt(a).sum()),clusters=g.cluster.nunique(),
             ratio=n[0]/m[0] if m[0]>0 else np.nan)
    for k,c in [(2,C2),(3,C3)]:
        v=n-c*m
        row['b'+str(k)]=v[0]
        row['lo'+str(k)],row['hi'+str(k)]=ci(v,6)
    return row


def checks():
    worms=pd.read_csv(OUT/'citp.csv.gz')
    automated=pd.read_csv(OUT/'citp_automated.csv.gz')
    result=[]
    for protocol,frame in [('manual',worms),('automated',automated)]:
        for site,g in frame.groupby('site'):
            for a,h in [(4,5),(5,5),(6,5),(2,7)]:
                result.append(record(g,a,h,protocol=protocol,site=site))
    pd.DataFrame(result).to_csv(OUT/'timing.csv',index=False)
    f=pd.read_csv(OUT/'itp.csv.gz')
    rows=[];shifts=[];orig=[]
    for (site,sex),g in f.groupby(['site','sex']):
        for label,frame in [('early',g[g.cluster<='C2011']),('late',g[g.cluster>'C2011'])]:
            rows.append(record(frame,450,180,site=site,sex=sex,birth_cohorts=label))
        def slope(a):
            m,n=estimates(g,a,180)
            return np.log(n/m)/180
        v=slope(540)-slope(360)
        lo,hi=ci(v,3)
        shifts.append(dict(site=site,sex=sex,late_minus_early=v[0],lo=lo,hi=hi))
        # A distinct stronger hypothesis: time-homogeneity from day 180 onwards.
        m,n=estimates(g,450,180)
        for k in (2,3):
            c=(810**k-630**k)/(630**k-450**k)
            v=1000*(n-c*m)
            lo,hi=ci(v,6)
            orig.append(dict(site=site,sex=sex,K=k,cap=c,B=v[0],lo=lo,hi=hi))
    pd.DataFrame(orig).to_csv(OUT/'earlier_origin.csv',index=False)
    pd.DataFrame(rows).to_csv(OUT/'mouse_replication.csv',index=False)
    pd.DataFrame(shifts).to_csv(OUT/'start_shift.csv',index=False)


def live_marker():
    d=pd.read_csv(OUT/'drido.csv.gz')
    f=pd.read_csv(OUT/'early_fi.csv.gz').merge(d[['MouseID','cluster','site']],on='MouseID',validate='one_to_one')
    f['baseline']=f.Y1B_Frailty_Frailty
    f['change']=180*(f.Y2A_Frailty_Frailty-f.baseline)/(f.Y2A_Frailty_AgeInDays-f.Y1B_Frailty_AgeInDays)
    assert f.Y2A_Frailty_AgeInDays.max()<630 and (f.Y2A_Frailty_AgeInDays>f.Y1B_Frailty_AgeInDays).all()
    def slope(g):
        x=g.baseline-g.groupby('cluster').baseline.transform('mean')
        y=g.change-g.groupby('cluster').change.transform('mean')
        return (x@y)/(x@x)
    rows=[]
    for diet,g in f.groupby('site'):
        full=d[d.site==diet]
        for tr,te in [('W1','W2'),('W2','W1')]:
            train=g[g.cluster.str.endswith(tr)]
            cl=sorted(train.cluster.unique())
            beta=np.r_[slope(train),[slope(train[train.cluster!=c]) for c in cl]]
            target=full[full.cluster.str.endswith(te)]
            m,n=estimates(target,450,180)
            b=1000*(n-C2*m)
            rows.append(dict(diet=diet,train=tr,test=te,n_train=len(train),n_test=target.time.gt(450).sum(),
                      beta=beta[0],beta_lo=ci(beta)[0],beta_hi=ci(beta)[1],
                      B=b[0],B_lo=ci(b)[0],B_hi=ci(b)[1],sign_match=(beta[0]>0)==(b[0]>0)))
    pd.DataFrame(rows).to_csv(OUT/'marker.csv',index=False)


if __name__=='__main__':
    checks()
    live_marker()
