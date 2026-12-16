"""Secondary check: age-180 AFT scaling fitted on other cohorts' medians."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import t as student

OUT=Path(__file__).resolve().parent
AGES=np.array([450,630,810,990])


def km(g):
    deaths=g.loc[g.event].SurvDays.value_counts().sort_index()
    days=deaths.index.to_numpy()
    denom=len(g)-np.searchsorted(np.sort(g.SurvDays),days)
    surv=np.cumprod(1-deaths.to_numpy()/denom)
    return days,surv


def at(k,days):
    t,s=k
    return np.r_[1.,s][np.searchsorted(t,days,side="right")]


def curve(s):
    m=-np.diff(np.log(s))*1000/180
    return m[2]-2*m[1]+m[0]


def assess(d):
    rows=[]
    for diet in ["20","40"]:
        relevant=d[d.Diet.eq(diet)]
        actual=curve(at(km(relevant),AGES))
        forecast=[];ns=[]
        for held,g in relevant.groupby("Cohort"):
            train=d[d.Cohort.ne(held)]
            ctrl=km(train[train.Diet.eq("AL")]); treated=km(train[train.Diet.eq(diet)])
            med=lambda k:k[0][np.flatnonzero(k[1]<=.5)[0]]-180
            c=med(ctrl)/med(treated)
            s=at(ctrl,180+c*(AGES-180))
            forecast.append(s/s[0]);ns.append((g.SurvDays>450).sum())
        predicted=curve(np.average(forecast,axis=0,weights=ns))
        rows.append((actual,predicted,actual-predicted))
    out=np.asarray(rows)
    return np.vstack([out,out[0]-out[1]])


def main():
    local=OUT/"lifespan.csv"
    x=pd.read_csv(local if local.exists() else OUT.parents[1]/"work/drido-stop-test/lifespan.csv")
    x=x[x.SurvDays>180].copy()
    x["event"]=x.Died & x.COE.ne("Missing (MSG)")
    z=assess(x);reps=np.stack([assess(x[x.Cohort.ne(held)]) for held in x.Cohort.unique()])
    k=len(reps);r=student.ppf(.975,k-1)*(k-1)/np.sqrt(k)*reps.std(axis=0,ddof=1)
    out=pd.DataFrame(dict(diet=["20","40","20 minus 40"],observed=z[:,0],aft=z[:,1],
                        difference=z[:,2],lower=z[:,2]-r[:,2],upper=z[:,2]+r[:,2]))
    out.to_csv(OUT/"aft.csv",index=False)
    print(out.round(3).to_string(index=False))


if __name__=="__main__":main()
