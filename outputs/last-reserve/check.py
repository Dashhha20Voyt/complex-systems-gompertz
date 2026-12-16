"""Functional counts and held-out risks. Run from any directory with numpy and pandas."""
from collections import Counter, defaultdict
import hashlib
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd


OUT = Path(__file__).resolve().parent
ROOT = OUT.parents[1]


def save(name, records):
    pd.DataFrame(records).to_csv(OUT / name, index=False, float_format="%.8g")


def plant():
    source = ROOT / "outputs/organism-history/inputs/Quarles_Size and Physiology Data.csv"
    # Header contains two Month fields. The first is elapsed months for this plant.
    p = pd.read_csv(source, sep="\t", usecols=range(11), na_values=[".", ". "])
    p = p[p.Individual.ne(90)].rename(columns={"# Rosettes":"rosettes","Competition Treatment":"env"})
    assert not p.duplicated(["Individual","Month"]).any()
    p["block"] = p.Block.str[0]
    p["k"] = p.rosettes.clip(upper=2).where(p.Mortality.eq("alive"))
    p = p.sort_values(["Individual","Month"])
    groups = p.groupby("Individual")
    assert groups.Month.apply(lambda x: x.tolist() == list(range(14))).all()
    p["next"] = groups.k.shift(-1)
    p["following_count"] = groups.rosettes.shift(-1)
    p["next_status"] = groups.Mortality.shift(-1)
    p["status2"] = groups.Mortality.shift(-2)
    p["future_positive"] = groups.k.transform(lambda x: x.shift(-1).iloc[::-1].cummax().iloc[::-1])
    p.loc[p.k.eq(0),["Individual","Age","env","block","Month","rosettes","Total Leaf #",
                      "next_status","following_count","future_positive"]].to_csv(OUT/"plant_zero.csv",index=False)
    transition_data = p[p.k.isin([1,2]) & p.Month.lt(13)].copy()
    transition_data["destination"] = transition_data.next.fillna(-1).astype(int)
    transition_data.groupby(["env","Age","k","destination"]).size().rename("visits").to_csv(OUT/"plant_transitions.csv")
    predictions = []
    for block in sorted(p.block.unique()):
        donor = transition_data[transition_data.block.ne(block)]
        counts = defaultdict(Counter)
        for row in donor.itertuples():
            counts[(row.env,row.Age,row.Month,int(row.k))][row.destination] += 1
        test = p[p.block.eq(block) & p.k.isin([1,2]) & p.Month.le(11)]
        for (env, month, age), group in test.groupby(["env","Month","Age"]):
            low, high = np.array([1.,0.,0.]), np.array([1.,0.,0.])
            scenarios = {s: low.copy() for s in ("old","young")}
            for step in (month+1,month):
                bounds = []
                for val,summarize in ((low,min),(high,max)):
                    v = [1.]
                    for k in (1,2):
                        n = counts[env,age,step,k]
                        unknown = summarize(val)
                        v.append((sum(n[j]*val[j] for j in range(3)) + n[-1]*unknown)/n.total()
                                 if n.total() else unknown)
                    bounds.append(np.array(v))
                low,high = bounds
                for failing_age, val in scenarios.items():
                    new=[1.]
                    for j in (1,2):
                        n=counts[env,age,step,j]
                        missing_value=val[0 if age==failing_age else j]
                        new.append((sum(n[i]*val[i] for i in range(3))+n[-1]*missing_value)/n.total()
                                   if n.total() else missing_value)
                    scenarios[failing_age]=np.array(new)
            k = group.k.to_numpy(dtype=int)
            died = group.status2.eq("dead").sum()
            absent = (~group.status2.isin(["dead","alive"])).sum()
            predictions.append(dict(block=block,env=env,month=month,age=age,n=len(group),
                lo=low[k].mean(),hi=high[k].mean(),obslo=died/len(group),obshi=(died+absent)/len(group),
                deaths=died,unknown_status=absent,**{s+"_fails":v[k].mean() for s,v in scenarios.items()}))
    save("plant_cells.csv",predictions)
    frame=pd.DataFrame(predictions)
    cols=["block","env","month"]
    pairs=frame[frame.age.eq("old")].merge(frame[frame.age.eq("young")],on=cols,suffixes=("_o","_y"))
    for lower,upper,lower_out,upper_out in [("lo","hi","delta_lo","delta_hi"),("obslo","obshi","obs_lo","obs_hi")]:
        pairs[lower_out]=pairs[lower+"_o"]-pairs[upper+"_y"]
        pairs[upper_out]=pairs[upper+"_o"]-pairs[lower+"_y"]
        assert pairs[lower_out].le(pairs[upper_out]+1e-12).all()
    for s in ("old_fails","young_fails"):
        pairs[s+"_delta"]=pairs[s+"_o"]-pairs[s+"_y"]
        assert pairs[s+"_delta"].between(pairs.delta_lo-1e-12,pairs.delta_hi+1e-12).all()
    pairs.to_csv(OUT/"plant_contrasts.csv",index=False,float_format="%.8g")
    print("plants",p.Individual.nunique(),"living zeros",int(p.k.eq(0).sum()))
    print(p[p.k.eq(0)][["Age","Month","env","rosettes","Total Leaf #","next_status","following_count","future_positive"]].to_string(index=False))
    summary=pairs.groupby("env")[["delta_lo","delta_hi","obs_lo","obs_hi","old_fails_delta","young_fails_delta"]].mean().join(pairs.groupby("env").size().rename("cells"))
    summary.to_csv(OUT/"plant_summary.csv",float_format="%.8g")
    print(summary)


def reversible_motion():
    with zipfile.ZipFile(ROOT/"work/function-episodes/worm.zip") as archive:
        def movement(measure):
            return pd.read_csv(archive.open(f"SourceData_Figure3/{measure}/{measure}_N2.csv"),header=None).set_index(0)
        first=movement("SpontaneousLocomotion")
        second=movement("StimulatedLocomotion")
        life=pd.read_csv(archive.open("SourceData_Figure3/Lifespan/Lifespan_N2.csv"),header=None)[0].to_numpy()
    assert first.index.equals(second.index) and first.columns.equals(second.columns) and len(life)==first.shape[1]
    rows=[]
    for threshold in (0,5):
        counts=Counter()
        for i,col in enumerate(first):
            x=first[col]
            y=second[col]
            measured=x.notna() & y.notna() & (x.index>=2)
            low=x.le(threshold)&y.le(threshold)&measured
            if not low.any():
                continue
            t=low.index[low][0]
            later=measured & (x.index>t)
            counts["ever_low"]+=1
            counts["no_later_pair"]+=int(not later.any())
            counts["returned"]+=int((later & (x.gt(threshold)|y.gt(threshold))).any())
            counts["both_returned"]+=int((later & x.gt(threshold)&y.gt(threshold)).any())
        rows.append(dict(threshold=threshold,animals=len(life),**counts))
    save("worm_reversibility.csv",rows)
    print("separate recovery cohort:",rows)


def worms():
    source=ROOT/"work/data28/all_spans.csv.gz"
    assert hashlib.sha256(source.read_bytes()).hexdigest()=="628bc048979e90d65bbde632604e10db9f8e8955ef7638054dce0cfb04ade98f"
    all_controls=pd.read_csv(source).query("control==1")
    g=all_controls[all_controls[["slow_age","movement_cessation","expansion"]].gt(0).all(axis=1)].copy()
    assert g.e_wrm.is_unique and g.Censored.eq(0).all()
    g["both"]=g[["slow_age","movement_cessation"]].max(axis=1)
    rng=np.random.default_rng(20261214)
    reps=10000
    stats={}
    for (food,temp,exp), group in g.groupby(["food","temperature","Experiment"]):
        plates=sorted(group["Plate.Name"].unique())
        weights=rng.multinomial(len(plates),np.full(len(plates),1/len(plates)),size=reps)
        for measure in ("both","movement_cessation","expansion"):
            numer=[];denom=[]
            for start in (6,18):
                t=group[measure]
                unit=group["Plate.Name"]
                denom.append(t.gt(start).groupby(unit).sum().reindex(plates).to_numpy())
                numer.append((t.gt(start)&t.le(start+4)).groupby(unit).sum().reindex(plates).to_numpy())
            n=np.array(denom).sum(axis=1)
            if min(n)==0:
                continue
            prob=np.array(numer).sum(axis=1)/n
            weighted_n=weights@np.array(denom).T
            with np.errstate(divide="ignore",invalid="ignore"):
                samples=(weights@np.array(numer).T)/weighted_n
            diff=samples[:,1]-samples[:,0]
            if len(plates)<2 or np.isfinite(diff).mean()<.99:
                diff[:]=np.nan
            stats[food,temp,exp,measure]=(n,prob,diff)
    def label(x,y):
        if not (np.isfinite(x) and np.isfinite(y)): return "unknown"
        if x>.05: return "rise"
        if y<-.05: return "decline"
        if x>=-.05 and y<=.05: return "equivalent"
        return "uncertain"
    results=[]
    for (food,temp,exp), group in g.groupby(["food","temperature","Experiment"]):
        data=stats.get((food,temp,exp,"expansion"))
        eligible=[k for k in stats if k[:2]==(food,temp) and k[2]!=exp and k[3]=="both" and min(stats[k][0])>=25]
        row=dict(food=food,temp=temp,experiment=exp,test_n=len(group),donors=len(eligible),
                 donor_names="|".join(k[2] for k in eligible),
                 same_last=int(group.both.eq(group.movement_cessation).sum()),lag_gt_1=int((group.expansion-group.both).gt(1).sum()),
                 lag_negative=int((group.expansion-group.both).lt(0).sum()))
        if data is None or min(data[0])<25 or not eligible:
            row["status"]="insufficient donor or test support"
        else:
            row["status"]="tested"
            n,obs,bs=data
            donors=[stats[k] for k in eligible]
            pred=np.mean([x[1] for x in donors],axis=0)
            single_keys=[(*k[:3],"movement_cessation") for k in eligible]
            residual=np.mean([stats[k][1] for k in single_keys],axis=0)
            row.update(n6=n[0],n18=n[1],pred6=pred[0],pred18=pred[1],obs6=obs[0],obs18=obs[1],
                       residual_only6=residual[0],residual_only18=residual[1])
            for key,delta,resamples in [("pred",pred[1]-pred[0],np.mean([x[2] for x in donors],axis=0)),
                                         ("obs",obs[1]-obs[0],bs)]:
                ok=resamples[np.isfinite(resamples)]
                lo,hi=np.quantile(ok,[.025,.975]) if len(ok)>=.99*reps else (np.nan,np.nan)
                row.update({key+"_delta":delta,key+"_lo":lo,key+"_hi":hi,key+"_label":label(lo,hi)})
        results.append(row)
    save("worm_transfer.csv",results)
    res=pd.DataFrame(results)
    print("worms",len(all_controls),len(g),"same",res.same_last.sum(),"lag >1",res.lag_gt_1.sum())
    print(res[["food","temp","experiment","test_n","donors","pred_delta","obs_delta","pred_label","obs_label"]].to_string(index=False))
    eligible=res[res.status.eq("tested")]
    print("test totals",len(eligible),eligible.test_n.sum(),eligible.lag_gt_1.sum())
    print("max baseline difference",abs(eligible.pred6-eligible.residual_only6).max(),abs(eligible.pred18-eligible.residual_only18).max())


if __name__=="__main__":
    plant()
    worms()
    reversible_motion()
