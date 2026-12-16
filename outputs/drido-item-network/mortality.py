"""Out-of-cohort slope evaluation. Units for all reported slopes: per 180 days."""
from pathlib import Path
import hashlib
import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar
from scipy.stats import t as student

OUT = Path(__file__).resolve().parent
DIETS = ["AL","1D","2D","20","40"]


def endpoints():
    if (OUT/"endpoint.csv").exists():
        return pd.read_csv(OUT/"endpoint.csv",dtype={"Diet":str})
    path = OUT.parents[1]/"work/drido-stop-test/lifespan.csv"
    assert hashlib.sha256(path.read_bytes()).hexdigest()=="0f3d39413d232c907af5890ae03479fa2f8b6719eb0a8417cce459a9cbc12d1a"
    lif = pd.read_csv(path, dtype={"Diet":str})
    ids = pd.read_csv(OUT/"items.csv.gz",usecols=["MouseID","Diet","Cohort"],dtype={"Diet":str})
    e = ids.merge(lif, on=["MouseID","Diet","Cohort"], validate="one_to_one")
    assert len(e)==len(ids)==937 and e.Died.dtype==bool
    e["missing"] = e.COE.eq("Missing (MSG)")
    e = e[["MouseID","Cohort","Generation","Diet","SurvDays","Died","missing"]]
    e.to_csv(OUT/"endpoint.csv",index=False)
    return e


def observations(e, lo, hi, censor_missing):
    strata={}
    for fold,u in e.groupby("Cohort"):
        u=u[u.SurvDays>lo]
        t=(np.minimum(u.SurvDays.to_numpy(),hi)-lo)/180
        died=(u.Died & u.SurvDays.le(hi)).to_numpy()
        if censor_missing:
            died = died & ~u.missing.to_numpy()
        strata[fold]=(t,died.sum(),t[died].sum())
    return strata


def ll(data, z):
    t, n, sum_event_time = data
    if n==0:
        return 0.
    exposure = t.sum() if abs(z)<1.e-10 else np.expm1(z*t).sum()/z
    return z*sum_event_time-n*np.log(exposure)


def profile(strata, g):
    return sum(ll(s,g[f]) for f,s in strata.items())


def offset(strata, g):
    opt=minimize_scalar(lambda a:-sum(ll(s,g[f]+a) for f,s in strata.items()),bounds=(-8,8),method="bounded")
    assert opt.success and abs(opt.x)<7.95
    return opt.x


def evaluate(e, preds, lo=720, hi=1080, censor=False, jac=False):
    folds=set(preds.fold)
    sub=e[e.Cohort.isin(folds)]
    s=observations(sub,lo,hi,censor)
    assert set(s)==folds and preds.fold.is_unique
    zeros={f:0. for f in s}
    fixed=(preds.set_index("fold")["jac" if jac else "rho"]*180).to_dict()
    regime={f:max(0.,v) for f,v in fixed.items()}
    demog={f:offset({k:v for k,v in s.items() if k!=f},zeros) for f in s}
    n=sum(v[1] for v in s.values())
    flat=profile(s,zeros)
    return dict(n0=sum(len(v[0]) for v in s.values()),deaths=n,
                rho=np.mean(list(fixed.values())), rho_min=min(fixed.values()),rho_max=max(fixed.values()),
                pos=sum(r>0 for r in fixed.values()),kmin=preds.k.min(),kmax=preds.k.max(),
                slope=offset(s,zeros),residual=offset(s,fixed),
                ll_gain=(profile(s,fixed)-flat)/n,regime_gain=(profile(s,regime)-flat)/n,
                demog_gain=(profile(s,demog)-flat)/n,cap_max=preds.cap.max())


def main():
    e=endpoints()
    results=[]
    for diet in DIETS:
        e_d=e[e.Diet==diet]
        p=pd.read_csv(OUT/f"pred_{diet}.csv",keep_default_na=False)
        p=p[p.fold!="all"]
        for (label,deleted),v in p.groupby(["label","deleted"]):
            ep=e_d[~e_d.Generation.eq(deleted)]
            configs=[("720-1080",720,1080,False,False)]
            if label=="primary":
                configs += [("MSG-censor",720,1080,True,False),("720-990",720,990,False,False),
                            ("810-1080",810,1080,False,False),("jacobian",720,1080,False,True)]
            for name,lo,hi,censor,jac in configs:
                result=evaluate(ep,v,lo,hi,censor,jac)
                if label=="primary":
                    result["item_logloss"]=pd.to_numeric(v.loss).sum()/pd.to_numeric(v.n_opportunities).sum()
                    result["null_logloss"]=pd.to_numeric(v.loss_null).sum()/pd.to_numeric(v.n_opportunities).sum()
                results.append(dict(diet=diet,label=label,deleted=deleted,window=name,**result))
    out=pd.DataFrame(results)
    out.to_csv(OUT/"checks.csv",index=False)
    primary=out[(out.label=="primary") & (out.window=="720-1080")].copy()
    for idx,row in primary.iterrows():
        jack=out[(out.label=="jack")&(out.diet==row.diet)]
        if len(jack)!=6:
            continue
        for key in ["slope","rho","residual","ll_gain","regime_gain","demog_gain"]:
            vals=jack[key].to_numpy()
            width=student.ppf(.975,5)*np.sqrt(5/6*((vals-vals.mean())**2).sum())
            primary.loc[idx,key+"_lo"]=row[key]-width
            primary.loc[idx,key+"_hi"]=row[key]+width
    primary.to_csv(OUT/"summary.csv",index=False)
    print(primary[["diet","n0","deaths","rho","slope","residual","ll_gain","demog_gain","item_logloss","null_logloss"]].to_string(index=False))


if __name__=="__main__":
    main()
