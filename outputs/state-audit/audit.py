"""Reproduce the six sensitivity analyses using the archived individual-level records."""
from pathlib import Path
from itertools import combinations
import sys
import io
import zipfile

import numpy as np
import pandas as pd
from scipy.stats import binom, norm

OUT = Path(__file__).resolve().parent
OLD = OUT.parent / "ordered-state-check"
sys.path.insert(0, str(OLD))
import check

results = []
MKEY = check.MOUSE_ENV + ["visit", "age_band"]
TKEY = ["year", "strip", "can_90", "injury"]


def save(name, value):
    pd.DataFrame(value).to_csv(OUT / name, index=False, float_format="%.8g")


def estimate(frame, keys, outcome, **label):
    """Direct risk differences. Missing-data bounds use all baseline-overlap strata."""
    df = frame.dropna(subset=keys + ["arm"]).copy()
    row = dict(**label, outcome=outcome, baseline_rows=len(df))
    for arm in (0, 1):
        row[f"eligible{arm}"] = int(df.arm.eq(arm).sum())
    df["s"] = df.groupby(keys, observed=True).ngroup()
    def common(d):
        sizes = d.groupby("s").arm.nunique()
        return d[d.s.isin(sizes.index[sizes.eq(2)])].copy()
    base = common(df)
    row["overlap_rows"] = len(base)
    if len(base):
        a = base.groupby(["s","arm"])[outcome].agg(["size","sum","count"])
        n = a["size"].unstack()
        lo = a["sum"].unstack() / n
        hi = lo + 1 - a["count"].unstack() / n
        w = n.min(axis=1)
        row["bound_low"] = np.average(lo[1]-hi[0], weights=w)
        row["bound_high"] = np.average(hi[1]-lo[0], weights=w)
    d = common(base.dropna(subset=[outcome]))
    row["ids"] = d.id.nunique()
    row["strata"] = d.s.nunique()
    if len(d):
        y = d[outcome].to_numpy(dtype=float)
        arm = d.arm.to_numpy(dtype=int)
        assert set(y) <= {0.,1.}
        s = 2*pd.factorize(d.s)[0] + arm
        ids, names = pd.factorize(d.id)
        def weighted(v):
            n = np.bincount(s, weights=v,minlength=s.max()+1).reshape(-1,2)
            events = np.bincount(s, weights=v*y,minlength=s.max()+1).reshape(-1,2)
            w = n.min(axis=1)
            if w.sum() == 0:
                return np.full(2,np.nan)
            return (np.divide(events,n,out=np.zeros_like(n),where=n>0)*w[:,None]).sum(axis=0)/w.sum()
        risk = weighted(np.ones(len(y)))
        row.update(risk1=risk[1], risk0=risk[0], diff=risk[1]-risk[0])
        for i in [0,1]:
            row[f"n{i}"] = int((arm==i).sum())
            row[f"events{i}"] = int(y[arm==i].sum())
        if min(row["n0"], row["n1"]) >= 5 and len(names)>=10:
            rng = np.random.default_rng(1083)
            boot = []
            for rep in range(999):
                counts = np.bincount(rng.integers(len(names),size=len(names)),minlength=len(names))
                r = weighted(counts[ids])
                if np.isfinite(r).all():
                    boot.append(r[1]-r[0])
            row["boot_valid"] = len(boot)
            if len(boot)>=950:
                lo,hi=np.quantile(boot,[.025,.975])
                if hi>lo:
                    row["lo95"],row["hi95"] = lo,hi
    results.append(row)


def green(frame):
    def sprout(col):
        return pd.to_numeric(frame[col].replace({"T":"1","F":"0"}),errors="raise").gt(0).astype("boolean").mask(frame[col].isna())
    leaf = frame.leaf.str.contains("L",regex=False).astype("boolean")
    basal = sprout("basp")
    upper = leaf | sprout("trsp") | sprout("brsp")
    return pd.DataFrame(dict(D=(2-basal.astype("Float64")-upper.astype("Float64")).astype(float),
                             upper=upper.astype("Float64").astype(float),
                             signal=(basal|upper).astype("Float64").astype(float)))


def forest():
    a = pd.read_csv(check.TREES/"hf002-02-experiment.csv",encoding="latin1",low_memory=False)
    a = a[a.year.between(1991,1996)].copy()
    b = pd.read_csv(check.TREES/"hf002-03-damage-exp.csv",encoding="latin1",low_memory=False)
    a = a.merge(b[b.year.eq(1990)][["tree","dam_90"]],on="tree",validate="many_to_one")
    a["injury"]=a.dam_90.map({"UPRT":"root","RTBR":"root","SNAP":"bole","STSN":"bole","CRSN":"bole"})
    a = a.dropna(subset=["injury","y","can_90"])
    a = a.join(green(a))
    a["id"] = a.tree.astype(str)
    a["strip"] = (a.y//40).clip(upper=3)
    a["cond"] = a.cond.str.upper()
    assert set(a.cond)=={"L","D"} and not a.duplicated(["id","year"]).any()
    state = a.set_index(["id","year"])
    for h in [-1,1,2,3,4]:
        for var in ["D","cond","signal"]:
            idx=pd.MultiIndex.from_arrays([a.id,a.year+h])
            a[f"{var}{h}"] = state[var].reindex(idx).to_numpy()
    save("forest_coding.csv",a.groupby(["year","cond","signal"],dropna=False).size().rename("tags").reset_index())
    for (sp,g) in a.groupby("species"):
        for h in [1,2,3,4]:
            v = g[g.year.add(h).le(1996)].copy()
            future = v[f"D{h}"]
            status = v[f"cond{h}"]
            signal = v[f"signal{h}"]
            v["recovery"] = future.eq(0).astype(float).where(future.notna())
            v["tag_death"] = status.eq("D").astype(float).where(v.cond.eq("L") & status.notna())
            live = v.cond.eq("L") | v.signal.eq(1)
            v["dead_no_signal"] = (status.eq("D") & signal.eq(0)).astype(float).where(
                live & status.notna() & (status.eq("L")|signal.notna()))
            groups=[("upper_minus_basal",v[v.D.eq(1)],"upper",TKEY),
                    ("one_minus_zero",v[v.D.isin([0,1])],"D",TKEY),
                    ("two_minus_one_live",v[v.D.isin([1,2]) & v.cond.eq("L")],"D",TKEY)]
            if h==1:
                groups.append(("past_impaired_minus_two_green",v[v.D.eq(1)&v["D-1"].notna()],"D-1",TKEY+["upper"]))
            for name,sub,col,keys in groups:
                d=sub.copy()
                d["arm"]=(d[col].eq(2) if name=="two_minus_one_live" else d[col].ge(1)).astype(int)
                for out in ["recovery","tag_death","dead_no_signal"]:
                    if name=="two_minus_one_live" and out!="tag_death": continue
                    at_risk=d[d.cond.eq("L")] if out=="tag_death" else d
                    estimate(at_risk,keys,out,sample=sp,h=h,contrast=name)
                if sp=="ACRU" and h==1 and name=="upper_minus_basal":
                    for years,sub in d.groupby(d.year.ge(1994)):
                        period="1994_95" if years else "1991_93"
                        estimate(sub,keys,"recovery",sample=sp,h=h,contrast=f"{name}_{period}")


def read_mice():
    sys.path.extend(str(f) for f in check.MICE.glob("*.whl"))
    import rdata
    with zipfile.ZipFile(check.MICE/"mouse12b.zip") as z:
        f, = [i for i in z.namelist() if i.endswith(".RData")]
        a=rdata.read_rda(io.BytesIO(z.read(f)))["merged_dat"].copy()
    items = list(a.loc[:,"Temp_score":"Piloerection"])
    a["id"] = a.data_type.astype(str)+"/"+a["Mouse.ID"].astype(str)
    a["visit"] = a["Time.label"]
    for c in MKEY[:-1]:
        a[c]=a[c].astype("string").str.strip()
    assert not a.duplicated(["id","visit"]).any()
    assert a.groupby("id").age_death.nunique().max()==1
    a["last"] = a.groupby("id").age_assess.transform("max")
    death = a.groupby("id").age_death.transform("max")
    a["death"] = death.where(death.ge(a["last"]))
    labels=a[["data_type","visit"]].drop_duplicates().copy()
    labels["seq"]=pd.to_numeric(labels.visit.str.extract(r"^(?:T|mo)([0-9]+)$",expand=False))
    labels.loc[labels.visit.eq("BL"),"seq"]=0
    assert labels.seq.notna().all()
    labels=labels.sort_values(["data_type","seq"])
    labels["prev"]=labels.groupby("data_type").visit.shift(1)
    labels["next"]=labels.groupby("data_type").visit.shift(-1)
    a=a.merge(labels,on=["data_type","visit"],validate="many_to_one")
    a["D"]=2*(a.Gait_disorders+a.Forelimb_grip_strength)
    a["gait"]=a.Gait_disorders
    a["age_band"]=(a.age_assess//28)
    a=a.merge(a[["id","visit","D"]].rename(columns={"visit":"prev","D":"past"}),on=["id","prev"],how="left",validate="many_to_one")
    future=a[["id","visit","age_assess","D"]+items].rename(columns={**{i:"next_"+i for i in items},"visit":"next","age_assess":"future_age","D":"future_D"})
    a=a.merge(future,on=["id","next"],how="left",validate="many_to_one")
    a["gap"]=a.future_age-a.age_assess
    a=a[~a.id.isin(a.loc[a.gap.le(0),"id"]) & a.next.notna()].copy()
    a["nominal"]=a.groupby(["data_type","visit"]).gap.transform("median")
    for c in check.MOUSE_ENV:
        a=a[a[c].notna() & ~a[c].str.lower().isin(["unknown","unreported","na","n/a",""])].copy()
    for clock,days in [("death90",90.),("death_sched",a.nominal)]:
        end=a.age_assess+days
        a[clock]=np.select([a.death.le(end),a.death.gt(end)|a["last"].ge(end)],[1.,0.],default=np.nan)
    a["recovery"]=a.future_D.eq(0).astype(float).where(a.future_D.notna())
    return a,items


def mouse_attrition(a):
    m=pd.read_csv(OLD/"matched.csv")
    m=m[(m["sample"]=="mouse") & m.contrast.eq("composition")].reset_index(drop=True)
    stack=[]
    for arm,lab in [(1,"gait"),(0,"grip")]:
        d=m[["visit",f"id_{arm}",f"next_{arm}"]].rename(columns={f"id_{arm}":"id",f"next_{arm}":"old_score"}).copy()
        d["pair"]=d.index+1
        d=d.merge(a,on=["visit","id"],how="left",validate="one_to_one")
        assert np.allclose(d.old_score,d.future_D,equal_nan=True) and len(d)==16 and d.age_assess.notna().all()
        d["group"]=lab
        d["status"]=np.select([d.future_D.eq(0),d.future_D.eq(1),d.future_D.gt(1),d.death_sched.eq(1),d.death_sched.eq(0)],
                              ["recovered","unchanged_score","worse_score","missing_dead_by_landmark","missing_alive_at_landmark"],default="missing_unknown")
        stack.append(d[["pair","group","id","visit","next","age_assess","future_age","nominal","death","last","future_D","status","death_sched","death90"]])
    rows=pd.concat(stack)
    save("mouse_attrition.csv",rows)
    bounds=[]
    for rule in ["unrestricted","death_precludes_recovery_at_nominal_visit"]:
        proportions={}
        for group,g in rows.groupby("group"):
            possible=g.future_D.isna()
            if rule!="unrestricted": possible &= ~g.death_sched.eq(1)
            known=int(g.future_D.eq(0).sum())
            proportions[group]=(known/len(g),(known+possible.sum())/len(g))
        lo,hi=proportions["gait"]
        blo,bhi=proportions["grip"]
        bounds.append(dict(rule=rule,gait_low=lo,gait_high=hi,grip_low=blo,grip_high=bhi,
                           diff_low=lo-bhi,diff_high=hi-blo))
    save("fixed_pair_bounds.csv",bounds)
    return rows


def compare_motor(a):
    one=a[a.D.eq(1)].copy()
    one["arm"]=one.gait.eq(.5).astype(int)
    order=a[a.D.isin([0,1])].copy()
    order["arm"]=order.D.astype(int)
    memory=one[one.past.notna()].copy()
    memory["arm"]=memory.past.gt(0).astype(int)
    for name,d,keys in [("gait_minus_grip",one,MKEY),("one_minus_zero",order,MKEY),
                        ("past_impaired_minus_zero",memory,MKEY+["gait"])]:
        for out in ["recovery","death90","death_sched"]:
            estimate(d,keys,out,sample="mouse",contrast=name,h=0)


def three_way(v,keys):
    """All three profiles and endpoints standardized to one and the same target."""
    events=["recover_alive","new_alive","die"]
    d=v.dropna(subset=events).copy()
    sizes=d.groupby(keys,observed=True).profile.nunique()
    keep=sizes[sizes.eq(3)].rename("levels").reset_index()
    d=d.merge(keep,on=keys)
    if d.empty: return
    counts=d.groupby(keys+["profile"],observed=True).size().unstack()
    weights=counts.min(axis=1)
    stats=[]
    for outcome in events:
        rates=d.groupby(keys+["profile"],observed=True)[outcome].mean().unstack()
        for c in rates:
            sub=d[d.profile.eq(c)]
            stats.append(dict(profile=c,outcome=outcome,rows=len(sub),ids=sub.id.nunique(),
                              events=int(sub[outcome].sum()),strata=len(weights),
                              standardized_risk=np.average(rates[c],weights=weights)))
    save("three_way_common.csv",stats)


def profiles(a,items):
    motor=["Gait_disorders","Forelimb_grip_strength","Coat_condition"]
    freq=[]
    for name,cols in [("full31",items),("same_measured_panel",items),("three",motor)]:
        x=a[cols].copy()
        usable=x.sum(axis=1).eq(.5) & x.eq(.5).sum(axis=1).eq(1)
        if name!="same_measured_panel":
            usable &= x.notna().all(axis=1)
        v=a[usable].copy()
        v["profile"]=x[usable].idxmax(axis=1)
        v["mask"]=x.loc[usable].notna().apply(lambda r:tuple(r[r].index),axis=1)
        for c,g in v.groupby("profile"):
            freq.append(dict(panel=name,profile=c,ids=g.id.nunique(),rows=len(g)))
        f=sorted(c for c,g in v.groupby("profile") if g.id.nunique()>=5)
        if len(f)<2: continue
        current=v[cols].to_numpy(dtype=float)
        nx=v[["next_"+c for c in cols]].to_numpy(dtype=float)
        mask=np.isfinite(current)
        full=(~mask|np.isfinite(nx)).all(axis=1)
        alive=v.death_sched.eq(0) & v.gap.sub(v.nominal).abs().le(7)
        dead=v.death_sched.eq(1)
        # A recorded living exam before nominal death need not reflect status at landmark.
        joint= (full & alive) | dead
        v["recover_alive"]=np.where(dead,0.,np.where(joint,(~mask|(nx==0)).all(axis=1),np.nan))
        v["new_alive"]=np.where(dead,0.,np.where(joint,((current==0)&(nx>0)).any(axis=1),np.nan))
        v["die"]=v.death_sched.where(joint)
        keys=MKEY+["mask"]
        if name=="three":
            three_way(v,keys)
            levels=v.dropna(subset=["die"]).groupby(keys,observed=True).profile.nunique()
            keep=levels[levels.eq(3)].rename("levels").reset_index()
            vs=[("three_common",v.merge(keep,on=keys)),("three_pairwise",v)]
        else:
            vs=[(name,v)]
        for tag,w in vs:
            for l,r in combinations(f,2):
                d=w[w.profile.isin([l,r])].copy()
                d["arm"]=d.profile.eq(l).astype(int)
                for out in ["recover_alive","new_alive","die"]:
                    estimate(d,keys,out,sample=tag,contrast=f"{l} minus {r}",h=0)
    save("profile_coverage.csv",freq)


def power():
    rows=[]
    for p in [.15,.3,.5]:
        for rho in [0.,.3]:
            n=(norm.ppf(.95)+norm.ppf(.9))**2*2*p*(1-p)*(1-rho)/.1**2
            rows.append(dict(test="TOST_normal",p1=p,p2=p,rho=rho,pairs=int(np.ceil(n))))
    for p1,p0 in [(.33,.05),(.67,.11),(.5,.2)]:
        discord=p1*(1-p0)+p0*(1-p1)
        pos=p1*(1-p0)/discord
        for n in range(1,151):
            # Exact two-sided conditional McNemar power integrated over #discordances.
            m=np.arange(n+1)
            left=binom.ppf(.025,m,.5).astype(int)
            left-=binom.cdf(left,m,.5)>.025+1e-14
            reject=binom.cdf(left,m,pos)+binom.sf(m-left-1,m,pos)
            prob=np.dot(binom.pmf(m,n,discord),reject)
            if prob>=.8:
                rows.append(dict(test="exact_McNemar",p1=p1,p2=p0,rho=0.,pairs=n,power=prob))
                break
    save("power.csv",rows)


if __name__=="__main__":
    forest()
    mice,items=read_mice()
    mouse_attrition(mice)
    compare_motor(mice)
    profiles(mice,items)
    power()
    save("contrasts.csv",results)
