"""Fixed-window log-KM increments. Joint delete-one-cohort uncertainty within site."""
from pathlib import Path
from itertools import product
import numpy as np
import pandas as pd
from scipy.stats import t as student

OUT = Path(__file__).resolve().parent
C2, C3 = 5/3, 19/7


def cumulative(frame, clusters):
    time = frame.time.to_numpy()
    mask = frame.event.to_numpy(dtype=bool)
    t = np.unique(time[mask])
    code = (np.array(clusters)[:,None] == frame.cluster.to_numpy()).astype(float)
    risk = code @ (time[:,None] >= t)
    events = code @ ((time[:,None] == t) & mask[:,None])
    weights = np.vstack([np.ones(len(clusters)),1 - np.eye(len(clusters))])
    n, d = weights @ risk, weights @ events
    with np.errstate(divide="ignore"):
        inc = -np.log1p(-np.divide(d,n,out=np.zeros_like(n),where=n>0))
    return t, inc, risk, events


def ci(v, mult=1):
    k = len(v)-1
    if k < 2 or not np.isfinite(v).all():
        return np.nan, np.nan
    se = np.std(v[1:],ddof=1)*(k-1)/np.sqrt(k)
    width = student.ppf(1-0.025/mult,k-1)*se
    return v[0]-width, v[0]+width


def run(group, labels, starts, widths, family, origin=None):
    clusters=sorted(group.cluster.unique())
    days, inc, risk, events = cumulative(group,clusters)
    time=group.time.to_numpy()
    out, diff, slopes = [], [], {}
    for a,h in product(starts,widths):
        bounds = a+h*np.arange(4)
        windows = [(days>l)&(days<=r) for l,r in zip(bounds[:-1],bounds[1:])]
        scale = 1000 if labels['study']!='CITP' else 1
        m = np.stack([inc[:,w].sum(axis=1)*scale/h for w in windows])
        m1,m2=m[1:]
        with np.errstate(divide="ignore",invalid="ignore"):
            ratio=m2/m1
            log_r=np.log(ratio)
        slopes[a,h] = log_r/h
        row=dict(**labels,start=a,width=h,clusters=len(clusters),n=int((time>a).sum()),
                 m0=m[0,0],m1=m1[0],m2=m2[0],ratio=ratio[0],
                 n_mid=int((time>bounds[1]).sum()),n_last=int((time>bounds[2]).sum()),
                 d_mid=int(events[:,windows[1]].sum()),d_last=int(events[:,windows[2]].sum()),
                 cens_mid=int(((time>bounds[1])&(time<=bounds[2])&(group.event==0)).sum()),
                 cens_last=int(((time>bounds[2])&(time<=bounds[3])&(group.event==0)).sum()))
        with np.errstate(over="ignore"):
            row['ratio_lo'],row['ratio_hi']=np.exp(ci(log_r))
        crit={'K2':C2,'K3':C3}
        if origin is not None:
            x=bounds-origin
            for k in (2,3):
                crit['from_origin_K'+str(k)]=(x[3]**k-x[2]**k)/(x[2]**k-x[1]**k)
        for name,c in crit.items():
            v=m2-c*m1
            row[name+'_cap']=c
            row[name]=v[0]
            row[name+'_lo'],row[name+'_hi']=ci(v)
            row[name+'_adjlo'],row[name+'_adjhi']=ci(v,family)
        out.append(row)
    # Exact Gompertz requires the same log(interval ratio)/width across all starts and widths.
    # Correlation from overlapping windows is retained in each delete-one replicate.
    primary=starts[1],widths[-1]
    for (a,h),values in slopes.items():
        if (a,h)==primary: continue
        v=values-slopes[primary]
        lo,hi=ci(v)
        diff.append(dict(**labels,start=a,width=h,ref_start=primary[0],ref_width=primary[1],
                         delta_log_slope=v[0],lo=lo,hi=hi))
    return out,diff


def main():
    rows=[];differences=[]
    def add(*args,**kw):
        a,b=run(*args,**kw);rows.extend(a);differences.extend(b)
    d=pd.read_csv(OUT/"drido.csv.gz")
    for diet,g in d.groupby("site"):
        add(g,dict(study="DRiDO",site=diet,sex="f"),[360,450,540],[90,135,180],10,origin=180)
    mice=pd.read_csv(OUT/"itp.csv.gz")
    for (site,sex),g in mice.groupby(["site","sex"]):
        add(g,dict(study="ITP",site=site,sex=sex),[360,450,540],[90,135,180],6)
    worms=pd.read_csv(OUT/"citp.csv.gz")
    for site,g in worms.groupby("site"):
        add(g,dict(study="CITP",site=site,sex="N2"),[3,5,7],[3,4,5],6)
    r=pd.DataFrame(rows)
    r.to_csv(OUT/"windows.csv",index=False)
    pd.DataFrame(differences).to_csv(OUT/"gompertz_contrasts.csv",index=False)
    sel=r[((r.start==450)&(r.width==180))|((r.start==5)&(r.width==5))]
    print(sel[["study","site","sex","clusters","n","d_mid","d_last","m1","m2","ratio","K2_adjlo","K2_adjhi","K3","K3_lo","K3_hi","K3_adjlo","K3_adjhi"]].round(4).to_string(index=False))


if __name__=="__main__":
    main()
