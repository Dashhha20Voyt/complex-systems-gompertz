"""Independent six-month validation of relative weight, RDW and age in humans."""
import numpy as np
import pandas as pd
from scipy.special import expit
from scipy.stats import t as student

from nhanes_sources import RAW,CYCLES
from mouse import factorial, save
from markers import fit

MODELS=("weight","age","rdw","rdw_age")


def load():
    rows=[]; flow=[]
    for year,suf in CYCLES.items():
        d=None
        for component,cols in {"DEMO":["RIDAGEYR","RIAGENDR","RIDEXPRG","WTMEC2YR"],
                               "BMX":["BMXWT"],"CBC":["LBXRDW"],"WHQ":["WHD140"]}.items():
            path=RAW/f"{component}_{suf}.xpt"
            v=pd.read_sas(path,format="xport")[["SEQN",*cols]]
            assert v.SEQN.is_unique
            d=v if d is None else d.merge(v,on="SEQN",how="left",validate="one_to_one")
        mort=pd.read_fwf(RAW/f"NHANES_{year}_{year+1}_MORT_2019_PUBLIC.dat",
                    colspecs=[(0,6),(14,15),(15,16),(42,45),(45,48)],header=None,
                    names=["SEQN","eligible","died","months_int","months"],na_values=".")
        assert mort.SEQN.is_unique and mort.eligible.isin([1,2,3]).all()
        d=d.merge(mort,on="SEQN",validate="one_to_one")
        d=d[d.RIDAGEYR.between(40,79)&d.RIDEXPRG.ne(1)&d.WTMEC2YR.gt(0)].copy()
        base=len(d)
        d=d[d.eligible.eq(1)&d.died.isin([0,1])&d.months.notna()].copy()
        linked=len(d)
        assert d[d.died==0].months.ge(6).all()
        assert (d.months_int>=d.months).all()
        d=d[d.WHD140.gt(0)&~d.WHD140.isin([7777,9999])&d.BMXWT.gt(0)&d.LBXRDW.gt(0)].copy()
        d["raw_ratio"]=d.BMXWT/(.45359237*d.WHD140)
        d["ratio"]=d.raw_ratio.clip(upper=1.)
        d["rdw_log"]=np.log(d.LBXRDW)
        d["cycle"]=year
        rows.append(d)
        flow.append(dict(cycle=year,examined=base,linked=linked,complete=len(d),
                         measured_above_recall=d.raw_ratio.gt(1).sum(),
                         above_by_five_pct=d.raw_ratio.gt(1.05).sum(),
                         events=((d.died==1)&(d.months<6)).sum()))
    save("nhanes_coverage",pd.DataFrame(flow))
    out=pd.concat(rows,ignore_index=True)
    assert out.SEQN.is_unique
    return out


def rank(y,w,p):
    p1=p[y==1];p0=p[y==0];w1=w[y==1];w0=w[y==0]
    if not len(w1) or not len(w0):
        return 0.,0.
    order=np.argsort(p0)
    pp=p0[order]; cw=np.r_[0,np.cumsum(w0[order])]
    lo,hi=np.searchsorted(pp,p1-1.e-12,"left"),np.searchsorted(pp,p1+1.e-12,"right")
    return w1@((cw[lo]+cw[hi])/2),w1.sum()*w0.sum()


def evaluate(d,penalty,include_last_month,details=False,horizon=6):
    d=d.reset_index(drop=True)
    scores=[];preds=[]
    w=d.WTMEC2YR.to_numpy()
    assert d.loc[d.died.eq(0),"months"].ge(horizon).all()
    y=(d.died.eq(1)&(d.months.le(horizon) if include_last_month else d.months.lt(horizon))).astype(int).to_numpy()
    for cycle,g in d.groupby("cycle"):
        test=d.cycle.eq(cycle).to_numpy()
        tr=~test
        assert not set(d.SEQN[tr]).intersection(g.SEQN)
        test_frame=g[["SEQN","cycle","RIDAGEYR","RIAGENDR","WTMEC2YR","ratio","LBXRDW"]].copy()
        test_frame["event"]=y[test]
        for m in MODELS:
            x=[d.ratio,d.ratio**2,d.RIAGENDR.eq(1)]
            if m in ("age","rdw_age"):
                x.extend([d.RIDAGEYR,d.RIDAGEYR**2])
            if m in ("rdw","rdw_age"):
                x.append(d.rdw_log)
            X=np.column_stack(x).astype(float)
            mean=np.average(X[tr],weights=w[tr],axis=0)
            sd=np.sqrt(np.average((X[tr]-mean)**2,weights=w[tr],axis=0))
            X=(X-mean)/sd
            b=fit(X[tr],y[tr],w[tr],penalty)
            p=expit(b[0]+X[test]@b[1:])
            test_frame[m]=p
            yy,ww=y[test],w[test]
            grouped=g.reset_index(drop=True).groupby(["RIDAGEYR","RIAGENDR"]).indices
            within=np.sum([rank(yy[ix],ww[ix],p[ix]) for ix in grouped.values()],axis=0)
            total=rank(yy,ww,p)
            scores.append(dict(cycle=cycle,model=m,brier=np.average((yy-p)**2,weights=ww),
                         logloss=np.average(-yy*np.log(p)-(1-yy)*np.log1p(-p),weights=ww),
                         auc=total[0]/total[1],within=within[0]/within[1],
                         observed=np.average(yy,weights=ww),predicted=np.average(p,weights=ww)))
        if details:
            preds.append(test_frame)
    scores=pd.DataFrame(scores)
    av=scores.groupby("model").mean(numeric_only=True)
    vals={}
    for metric in ("brier","logloss"):
        for name,val in factorial(av[metric],"rdw","rdw_age").items(): vals[metric,name]=val
    for metric in ("auc","within"):
        vals[metric,"rdw_after_age"]=av.loc["rdw_age",metric]-av.loc["age",metric]
    res=pd.Series(vals,name="estimate").rename_axis(["metric","quantity"])
    return res,scores,preds


def support(d,horizon=6):
    v=d[d.RIDAGEYR.between(40,49)|d.RIDAGEYR.between(70,79)].copy()
    v["old"]=v.RIDAGEYR>=70
    v["rbin"]=np.minimum(19,np.floor(v.ratio*20)).astype(int)
    v["bloodbin"]=np.floor(v.LBXRDW).astype(int)
    v["dead"]=v.died.eq(1)&v.months.lt(horizon)
    v["deaths_w"]=v.WTMEC2YR*v.dead
    keys=["cycle","RIAGENDR","rbin"]
    fine=keys+["bloodbin"]
    count=v.groupby(fine+["old"]).WTMEC2YR.sum().unstack().dropna()
    common=count.min(axis=1).rename("target").reset_index()
    joined=v.merge(common,on=fine,validate="many_to_one")
    out=[]
    for cols in (keys,fine):
        t=common.groupby(cols).target.sum()
        means=joined.groupby(cols+["old"])[["deaths_w","WTMEC2YR"]].sum()
        risks=(means.deaths_w/means.WTMEC2YR).unstack()
        risks=risks.reindex(t.index)
        lo=np.average(risks[False],weights=t); hi=np.average(risks[True],weights=t)
        out.append(dict(model="weight" if cols==keys else "weight_rdw",young=(~joined.old).sum(),
                        old=joined.old.sum(),young_available=(~v.old).sum(),old_available=v.old.sum(),
                        cells=len(t),young_events=int(joined.loc[~joined.old,"dead"].sum()),
                        old_events=int(joined.loc[joined.old,"dead"].sum()),
                        young_risk=lo,old_risk=hi,gap=hi-lo))
    return pd.DataFrame(out)


def main():
    d=load()
    levels=[]
    for horizon in [6,24]:
        level=support(d,horizon)
        change=level.gap.iloc[0]-level.gap.iloc[1]
        reps=[]
        for year in CYCLES:
            sub=support(d[d.cycle!=year],horizon)
            reps.append(sub.gap.iloc[0]-sub.gap.iloc[1])
        radius=student.ppf(.975,5)*np.std(reps,ddof=1)*5/np.sqrt(6)
        levels.append(level.assign(months=horizon,shrink=change,shrink_lo=change-radius,shrink_hi=change+radius))
    save("nhanes_support",pd.concat(levels,ignore_index=True))
    rows=[]; folds=[]
    for desc,sample,lam,incl,h in [("primary",d,.001,False,6),("include_month6",d,.001,True,6),
            ("exclude_discordant_peak",d[d.raw_ratio<=1.05],.001,False,6),("penalty_001",d,.01,False,6),
            ("exploratory_24m",d,.001,False,24)]:
        main,sc,preds=evaluate(sample,lam,incl,details=desc=="primary",horizon=h)
        result=main.to_frame()
        if desc in ("primary","exploratory_24m"):
            reps=pd.concat([evaluate(d[d.cycle!=year],lam,incl,horizon=h)[0] for year in CYCLES],axis=1)
            radius=student.ppf(.975,5)*reps.std(axis=1,skipna=False)*5/np.sqrt(6)
            result["lo"]=main-radius;result["hi"]=main+radius
            if desc=="primary":
                save("nhanes_predictions",pd.concat(preds,ignore_index=True))
        event=sample.died.eq(1)&(sample.months.le(h) if incl else sample.months.lt(h))
        rows.append(result.reset_index().assign(analysis=desc,n=len(sample),events=event.sum(),months=h))
        folds.append(sc.assign(analysis=desc))
    save("nhanes_estimates",pd.concat(rows,ignore_index=True))
    save("nhanes_scores",pd.concat(folds,ignore_index=True))


if __name__=="__main__":
    main()
