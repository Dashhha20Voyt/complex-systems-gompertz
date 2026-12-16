"""Mouse prognosis by clinical sign and history; visible tissue on Harvard Forest tags."""
from pathlib import Path
from itertools import combinations
import sys, io, zipfile
import numpy as np
import pandas as pd

OUT=Path(__file__).resolve().parent
sys.path.insert(0,str(OUT.parent/"state-audit"))
import audit
sys.path.insert(0,str(OUT.parent/"recovery-survival-rank"))
import compare as earlier


def save(name,rows):
    pd.DataFrame(rows).to_csv(OUT/name,index=False,float_format="%.9g")


def observations():
    v,items=audit.read_mice()
    import rdata
    with zipfile.ZipFile(audit.check.MICE/"mouse12b.zip") as z:
        key,=[k for k in z.namelist() if k.endswith(".RData")]
        raw=rdata.read_rda(io.BytesIO(z.read(key)))["merged_dat"].copy()
    raw["id"]=raw.data_type.astype(str)+"/"+raw["Mouse.ID"].astype(str)
    past=raw[["id","Time.label","age_assess"]+items].rename(columns={
        "Time.label":"prev","age_assess":"prev_age",**{i:"prev_"+i for i in items}})
    v=v.merge(past,on=["id","prev"],how="left",validate="many_to_one")
    v=v[v[items].notna().sum(axis=1).ge(24)].sort_values(["age_assess","id"]).reset_index(drop=True)
    v["prev_band"]=np.floor((v.age_assess-v.prev_age)/28)
    v["life"]=v.death-v.age_assess
    v["bg"]=v[items].sum(axis=1)
    v["mask"]=v[items].notna().apply(lambda r:tuple(r),axis=1)
    v["exact_profile"]=list(map(tuple,v[items].fillna(-1).to_numpy()))
    return v,items


def uncapped():
    d=pd.read_csv(OUT.parent/"recovery-survival-rank"/"observations.csv").query('population=="primary"').copy()
    assert len(d)==36 and d.id.is_unique and d.death_days.notna().all()
    rows=[]
    for sign,g in d.groupby("profile"):
        rows.append(dict(profile=sign,n=len(g),sd365=g.death_days.clip(upper=365).std(),
                         full_sd=g.death_days.std(),after_year=g.death_days.gt(365).sum(),
                         mean365=g.weight.dot(g.death_days.clip(upper=365)),full_mean=g.weight.dot(g.death_days)))
    save("full_life_36.csv",rows)
    tested=earlier.exact_survival_tests(d.assign(rmst365_lo=d.death_days,rmst365_hi=d.death_days))
    save("full_life_tests.csv",tested)


def aligned(d,keys):
    if d.empty: return d
    d=d.dropna(subset=keys).copy()
    d["cell"]=d.groupby(keys,observed=True).ngroup()
    d=d[d.groupby("cell").arm.transform("nunique").eq(2)].drop_duplicates("id")
    d=d[d.groupby("cell").arm.transform("nunique").eq(2)].copy()
    if len(d):
        sizes=d.groupby(["cell","arm"]).size().unstack()
        w=sizes.min(axis=1)
        d["weight"]=d.cell.map(w/w.sum())/d.groupby(["cell","arm"]).id.transform("size")
        assert d.id.is_unique and np.allclose(d.groupby("arm").weight.sum(),1)
    return d


def response(v,items):
    z=v[["next_"+i for i in items]].to_numpy(dtype=float)
    timely=(v.death_sched.eq(0)&v.gap.sub(v.nominal).abs().le(7)).to_numpy()
    y=np.where(np.isfinite(z)&timely[:,None],(z==0).astype(float),np.nan)
    return np.where(v.death_sched.eq(1).to_numpy()[:,None],0.,y)


def swap_test(d,orientation):
    # Positive oriented recovery with negative oriented lifespan. Least favorable
    # assignments for the recovery alternative respect each actual observed value.
    rng=np.random.default_rng(10891)
    B=19999
    null=np.zeros((B,2)); obs=np.zeros(2)
    for _,g in d.groupby("cell"):
        arm=g.arm.to_numpy()==1
        rec=g.y.fillna(pd.Series((arm if orientation<0 else ~arm).astype(float),index=g.index))
        y=np.column_stack([orientation*rec,-orientation*g.life])
        n1=arm.sum(); n0=len(g)-n1; w=g.loc[arm,"weight"].sum()
        obs+=w*(y[arm].mean(axis=0)-y[~arm].mean(axis=0))
        draws=np.argpartition(rng.random((B,len(g))),n1-1,axis=1)[:,:n1]
        sums=y[draws].sum(axis=1)
        null+=w*(sums/n1-(y.sum(axis=0)-sums)/n0)
    return max((1+(null>=obs-1e-8).sum(axis=0))/(B+1))


def summary(d):
    row=dict(strata=d.cell.nunique() if len(d) else 0)
    for arm in [0,1]:
        g=d[d.arm.eq(arm)]
        row[f"n{arm}"]=len(g)
        if len(g):
            w=g.weight
            row.update({f"rec_lo{arm}":w.dot(g.y.fillna(0)),f"rec_hi{arm}":w.dot(g.y.fillna(1)),
                        f"known{arm}":int(g.y.notna().sum()),f"days{arm}":w.dot(g.life)})
    if len(d):
        row.update(rec_low=row["rec_lo1"]-row["rec_hi0"],rec_high=row["rec_hi1"]-row["rec_lo0"],
                   days_diff=row["days1"]-row["days0"])
    return row


def memory_tests(d):
    """Conditional tests: unfavourable completion for each recovery direction."""
    rng=np.random.default_rng(10892)
    B=9999;sim=np.zeros((B,3));obs=np.zeros(3)
    for _,g in d.groupby("cell"):
        arm=g.arm.to_numpy()==1;n1=arm.sum();n0=len(g)-n1;w=g.loc[arm,"weight"].sum()
        r=g.y.to_numpy()
        y=np.column_stack([np.where(np.isnan(r),~arm,r),-np.where(np.isnan(r),arm,r),g.life])
        obs+=w*(y[arm].mean(axis=0)-y[~arm].mean(axis=0))
        idx=np.argpartition(rng.random((B,len(g))),n1-1,axis=1)[:,:n1]
        sums=y[idx].sum(axis=1)
        sim+=w*(sums/n1-(y.sum(axis=0)-sums)/n0)
    p=(1+(sim[:,:2]>=obs[:2]-1e-8).sum(axis=0))/(B+1)
    return dict(p_recovery=min(1.,2*p.min()),p_life=(1+(np.abs(sim[:,2])>=abs(obs[2])-1e-8).sum())/(B+1))


def screen(v,items):
    complete=v.groupby("data_type").life.apply(lambda x:x.notna().all())
    v=v[v.data_type.isin(complete[complete].index)].copy()
    print("Fully traced cohorts:",list(complete[complete].index))
    ys=response(v,items)
    keys=audit.MKEY+["mask","background"]
    profiles=[]; swaps=[]; histories=[]
    for j,item in enumerate(items):
        d=v[v[item].isin([0,.5])].copy()
        d["arm"]=d[item].eq(.5).astype(int);d["background"]=d.bg-d[item]
        d["y"]=pd.Series(ys[:,j],index=v.index).loc[d.index].where(d.arm.eq(1))
        a=aligned(d,keys)
        row=summary(a)
        for field in ["rec_low","rec_high","rec_lo0","rec_hi0","known0"]: row.pop(field,None)
        profiles.append(dict(item=item,eligible_mild=d.loc[d.arm.eq(1),"id"].nunique(),**row))
        h=d[d.arm.eq(1)&d["prev_"+item].notna()&d.prev_band.ge(0)].copy()
        h["arm"]=h["prev_"+item].gt(0).astype(int)
        for mode,extra in [("background",[]),("exact_profile",["exact_profile"])]:
            matched=aligned(h,keys+["prev_band"]+extra)
            row=dict(item=item,matching=mode,**summary(matched))
            if row["strata"]>=3 and min(row["n0"],row["n1"])>=10:
                row.update(memory_tests(matched))
            histories.append(row)
    for (j,a),(k,b) in combinations(enumerate(items),2):
        exposed=v[a].eq(.5)&v[b].eq(0)
        controls=v[b].eq(.5)&v[a].eq(0)
        d=v[exposed|controls].copy()
        d["arm"]=exposed.loc[d.index].astype(int)
        d["background"]=d.bg-.5
        d["y"]=pd.Series(np.where(exposed,ys[:,j],ys[:,k]),index=v.index).loc[d.index]
        d=aligned(d,keys)
        row=dict(first=a,second=b,**summary(d))
        row["supported"]=min(row["n1"],row["n0"])>=10 and row["strata"]>=3
        if row["supported"]:
            for s,name in [(1,"forward"),(-1,"reverse")]:
                opposite=(row["rec_low"]>1e-10 and row["days_diff"]<0) if s==1 else (
                    row["rec_high"]< -1e-10 and row["days_diff"]>0)
                row["p_"+name]=swap_test(d,s) if opposite else 1.
        swaps.append(row)
    tests=sorted((r["p_"+key],i,key) for i,r in enumerate(swaps) if r["supported"]
                 for key in ["forward","reverse"])
    adj=0.
    for rank,(p,i,key) in enumerate(tests):
        adj=max(adj,min(1.,p*(len(tests)-rank)));swaps[i]["holm_"+key]=adj
    ht=sorted((r[k],i,k) for i,r in enumerate(histories) for k in ["p_life","p_recovery"] if k in r)
    adj=0.
    for rank,(p,i,key) in enumerate(ht):
        adj=max(adj,min(1.,p*(len(ht)-rank)));histories[i]["holm_"+key]=adj
    save("item_screen.csv",profiles);save("item_swaps.csv",swaps);save("item_history.csv",histories)


def forest():
    data=pd.read_csv(audit.check.TREES/"hf002-02-experiment.csv",encoding="latin1",low_memory=False)
    injuries=pd.read_csv(audit.check.TREES/"hf002-03-damage-exp.csv",encoding="latin1",low_memory=False)
    data=data[data.year.between(1991,1996)].copy()
    data=data.join(audit.green(data))
    data["crown"]=data.leaf.str.contains("L",regex=False).astype(float)
    data["both"]=data.D.eq(0).astype(float).where(data.D.notna())
    baseline=data[data.year.eq(1991)&data.D.eq(1)].merge(
        injuries[injuries.year.eq(1990)][["tree","dam_90"]],on="tree",validate="one_to_one")
    baseline["injury"]=baseline.dam_90.map({"UPRT":"root","RTBR":"root","SNAP":"bole","STSN":"bole","CRSN":"bole"})
    baseline["strip"]=(baseline.y//40).clip(upper=3);baseline["arm"]=baseline.upper
    baseline["id"]=baseline.tree
    states=data.set_index(["tree","year"])
    rows=[]
    for sp,d in baseline.groupby("species"):
        d=aligned(d,["injury","strip","can_90"])
        if not len(d): continue
        for h in range(2,6):
            idx=pd.MultiIndex.from_arrays([d.tree,np.repeat(1991+h,len(d))])
            for outcome in ["signal","crown","both"]:
                f=states[outcome].reindex(idx).to_numpy()
                row=dict(species=sp,horizon=h,outcome=outcome)
                for arm in [1,0]:
                    mask=d.arm.eq(arm);z=f[mask];w=d.loc[mask,"weight"]
                    row.update({f"n{arm}":len(z),f"known{arm}":int(np.isfinite(z).sum()),
                                f"lo{arm}":w.dot(np.nan_to_num(z)),f"hi{arm}":w.dot(np.nan_to_num(z,nan=1.))})
                row["diff_lo"]=row["lo1"]-row["hi0"];row["diff_hi"]=row["hi1"]-row["lo0"]
                rows.append(row)
    save("tree_1991.csv",rows)


if __name__=="__main__":
    uncapped()
    forest()
    v,items=observations()
    screen(v,items)
