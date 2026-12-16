"""Exploratory follow-up. All eligible held-out tanks, constant or month-specific
donor transitions, training on the positive counts of experiment 1 only."""
import numpy as np
import pandas as pd
from analysis import OUT,KEY,load,matches,fit,interval

p,_=load("light")
result=[]
for climate,g in p.groupby("climate"):
    ex2=g[g.expt.eq(2)]
    for tank in sorted(ex2[ex2.age.eq(1)].tank.unique()):
        test=ex2[ex2.tank.eq(tank)]
        train=g[g.expt.eq(1) & g.tank.ne(tank)]
        init=test[test.age.eq(1) & test.alive.eq(1) & test.n.gt(0)].set_index(KEY)
        p1=matches(train,1,2)
        p2=matches(train,2,3)
        a,b=fit(p1)
        a2,b2=fit(p2)
        def F(s):
            return a+(1-a)*(1-b)*s/(1-b*s)
        statuses=test.pivot(index=KEY,columns="age",values="alive").reindex(init.index)[[1,2,3]]
        complete=statuses.dropna()
        # A recorded death ends follow-up, including isolated contradictory later labels.
        n=init.n.to_numpy()
        pred1=(a**n).mean()
        qa=interval([pred1,(F(a)**n).mean()])
        qb=interval([pred1,(F(a2)**n).mean()])
        risk1=1-complete[2].mean()
        risk2=1-complete.loc[complete[2].eq(1),3].mean()
        train_status=train.pivot(index=KEY,columns="age",values="alive")[[1,2,3]]
        train_start=train[train.age.eq(1)&train.alive.eq(1)&train.n.gt(0)].set_index(KEY)
        detected=train_status.reindex(train_start.index).dropna()
        donor_change=(1-detected.loc[detected[2].eq(1),3].mean())-(1-detected[2].mean())
        result.append(dict(climate=climate,tank=tank,n=len(n),incomplete=len(n)-len(complete),
                           donor_pairs1=len(p1),donor_pairs2=len(p2),a1=a,b1=b,a2=a2,b2=b2,
                           change_constant=np.diff(qa).item(),change_calendar=np.diff(qb).item(),
                           donor_demographic_change=donor_change,observed_change=risk2-risk1,
                           observed_risk1=risk1,observed_risk2=risk2))
results=pd.DataFrame(result)
results.to_csv(OUT/"calendar.csv",index=False)
print(results.round(3).to_string(index=False))
for model in ["change_constant","change_calendar","donor_demographic_change"]:
    err=results[model]-results.observed_change
    print(model,"sign",(np.sign(results[model])==np.sign(results.observed_change)).sum(),
          "MAE",np.abs(err).mean())
print("constant sign growth",sum(results.observed_change>0),"zero-change MAE",
      results.observed_change.abs().mean())
