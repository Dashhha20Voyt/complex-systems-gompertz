"""DRiDO: fixed day-450 cohorts and joint resampling over study cohorts."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import t as student

OUT = Path(__file__).resolve().parent
EDGES = [450, 630, 810, 990]


def rates(x, clusters, weights):
    exit_day = x.SurvDays.to_numpy()
    died = (x.Died & x.COE.ne("Missing (MSG)")).to_numpy()
    days = np.unique(exit_day[died & (exit_day<=990)])
    group = (np.array(clusters)[:,None] == x.Cohort.to_numpy()).astype(float)
    deaths = group@((exit_day[:,None]==days) & died[:,None])
    at_risk = group@(exit_day[:,None]>=days)
    out=[]
    for w in np.array_split(weights, max(1,len(weights)//250)):
        e, r = w@deaths,w@at_risk
        inc = -np.log1p(-np.divide(e,r,out=np.zeros_like(e),where=r>0))
        window=[]
        for a,b in zip(EDGES[:-1],EDGES[1:]):
            keep=(days>a)&(days<=b)
            H=np.cumsum(inc[:,keep],axis=1)
            S=np.column_stack([np.ones(len(w)),np.exp(-H)])
            durations=np.diff(np.r_[a,days[keep],b])
            pt=w@(group@np.clip(exit_day-a,0,b-a))
            window.append([H[:,-1]/(b-a),e[:,keep].sum(axis=1)/pt,
                           (1-S[:,-1])/(S@durations)])
        out.append(np.asarray(window).transpose(2,1,0)*1000)
    return np.concatenate(out)


def main():
    local=OUT/"lifespan.csv"
    x=pd.read_csv(local if local.exists() else OUT.parents[1]/"work/drido-stop-test/lifespan.csv")
    x=x[x.SurvDays>450]
    assert x.MouseID.is_unique
    clusters=sorted(x.Cohort.unique())
    rng=np.random.default_rng(411)
    m=len(clusters)
    weights=np.vstack([np.ones(m),1.-np.eye(m),
              rng.multinomial(len(clusters),np.ones(len(clusters))/len(clusters),20000)])
    estimates={k:rates(v,clusters,weights) for k,v in x.groupby("Diet")}
    estimates["equal_mean"]=np.mean(list(estimates.values()),axis=0)
    rows=[]
    for diet,values in estimates.items():
        for j,est in enumerate(["mean_log_KM","deaths_over_PT","KM_integral_PT"]):
            v=values[:,j,:]
            for name,col in zip(["450_630","630_810","810_990","last_minus_first","curvature"],
                                [*v.T,v[:,2]-v[:,0],v[:,2]-2*v[:,1]+v[:,0]]):
                l,h=np.quantile(col[1+m:],[.025,.975])
                js=col[1:1+m].std(ddof=1)*(m-1)/np.sqrt(m)
                radius=student.ppf(.975,m-1)*js
                rows.append(dict(diet=diet,estimator=est,contrast=name,
                                 estimate=col[0],lo=l,hi=h,boot_se=col[1+m:].std(ddof=1),
                                 jack_lo=col[0]-radius,jack_hi=col[0]+radius))
    tab=pd.DataFrame(rows)
    tab.to_csv(OUT/"curvature.csv",index=False)
    print(tab[(tab.contrast=="curvature") | ((tab.contrast=="last_minus_first") &
              (tab.estimator=="mean_log_KM"))].round(3).to_string(index=False))


if __name__=="__main__":
    main()
