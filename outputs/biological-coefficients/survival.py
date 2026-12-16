"""Compose one-month lineage distributions in held-out tanks, starting at month 1."""
import numpy as np
import pandas as pd

from estimate import OUT, coral, estimate, interior


def main():
    d=coral("light")
    keys=["series","block","disc","ind"]
    records=[]
    for (series,env), part in d.groupby(["series","env"]):
        for block, test in part.groupby("block"):
            donor=part[part.block.ne(block)]
            initial=test[test.period.eq(1)][keys+["n"]].copy()
            if initial.empty:
                continue
            current=initial.copy()
            current["event"]=0.0
            laws=[]
            bounded_laws=[]
            for step in sorted(test.period.unique()):
                target=test[test.period.eq(step)][keys+["death"]]
                current=current.merge(target,on=keys,how="left",validate="one_to_one")
                # Status is unresolved after a missing interval unless a later
                # observed death resolves the endpoint. Death is absorbing.
                prior=current.event
                current["event"]=np.where(prior.eq(1)|current.death.eq(1),1.0,
                                          np.where(prior.eq(0)&current.death.eq(0),0.0,np.nan))
                current=current.drop(columns="death")
                train=donor[donor.period.eq(step)]
                coef=estimate(train)
                ys=train.loc[train.n.eq(1)&train.y.gt(0)&train.death.eq(0),"y"].to_numpy()
                laws.append((coef["mean_p"],coef["anchor_u"],ys))
                bounded_laws.append((coef["bounded_p"],coef["bounded_u"],ys,coef["q1"]))
                if step != len(laws):
                    raise ValueError("Missing or nonconsecutive training interval")
                supported=all(interior(p) and len(ys)>0 for p,u,ys in laws)
                risk_at_zero=0.0
                if supported:
                    for p,u,ys in reversed(laws):
                        risk_at_zero=p+(1-p)*np.mean(risk_at_zero**ys)
                no_shock=(np.mean(1-risk_at_zero**initial.n) if supported else np.nan)
                anchored=(no_shock*np.prod([1-u for p,u,ys in laws]) if supported and
                          all(0<=u<=1 for p,u,ys in laws) else np.nan)
                bounded=np.nan
                if any(q1 == 1 for p,u,ys,q1 in bounded_laws):
                    bounded=0.0
                elif all(interior(p) and 0<=u<=1 and len(ys)>0
                         for p,u,ys,q1 in bounded_laws):
                    x=0.0
                    for p,u,ys,q1 in reversed(bounded_laws):
                        x=p+(1-p)*np.mean(x**ys)
                    survive_common = np.prod([1-u for p,u,ys,q1 in bounded_laws])
                    bounded=np.mean(1-x**initial.n)*survive_common
                # Direct same-stratum donor cumulative survival is a separate
                # empirical benchmark. Use first-death records, as in targets.
                enrolled=donor[donor.period.eq(1)][keys].copy()
                enrolled["event"]=0.0
                for donor_step in range(1,step+1):
                    last=donor[donor.period.eq(donor_step)][keys+["death"]]
                    enrolled=enrolled.merge(last,on=keys,how="left",validate="one_to_one")
                    prior=enrolled.event
                    enrolled["event"]=np.where(prior.eq(1)|enrolled.death.eq(1),1.0,
                        np.where(prior.eq(0)&enrolled.death.eq(0),0.0,np.nan))
                    enrolled=enrolled.drop(columns="death")
                baseline=1-enrolled.event.mean()
                n=len(current)
                alive=current.event.eq(0).sum()
                missing=current.event.isna().sum()
                records.append(dict(series=series,env=env,block=block,from_month=1,to_month=step+1,
                                    n=n,known_alive=alive,unknown=missing,observed_lower=alive/n,
                                    observed_upper=(alive+missing)/n,
                                    survival_no_shock=no_shock,survival_referenced=anchored,
                                    survival_bounded=bounded,survival_baseline=baseline))
    df=pd.DataFrame(records)
    df.to_csv(OUT/"survival_heldout.csv",index=False,float_format="%.10g")
    print(df.groupby("to_month").agg(cells=("block","size"),support=("survival_no_shock","count"),
                                     with_reference=("survival_referenced","count"),
                                     with_bounded=("survival_bounded","count"),unknown=("unknown","sum")))
    print(df[df.to_month.eq(3)&df.survival_no_shock.notna()].head(5).round(3).to_string(index=False))


if __name__=="__main__":
    main()
