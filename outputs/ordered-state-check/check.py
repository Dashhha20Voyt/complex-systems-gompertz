"""Reproduce the mortality-blind landmark analysis from the project root."""
import hashlib
import io
import sys
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import beta, binomtest, hypergeom

OUT = Path(__file__).resolve().parent
WORK = OUT.parents[1] / "work"
TREES = WORK / "replacement-test"
MICE = WORK / "g7src"
summary, pair_rows, matrices, all_data = [], [], [], []


def save(name, table):
    table.to_csv(OUT / name, index=False, float_format="%.8g")


def sprout(s):
    return pd.to_numeric(s.replace({"T":"1","F":"0"}), errors="coerce").gt(0).where(s.notna())


def get_trees():
    a = pd.read_csv(TREES/"hf002-02-experiment.csv",encoding="latin1",low_memory=False,
                    usecols=["tree","species","year","y","can_90","leaf","basp","trsp","brsp"])
    b = pd.read_csv(TREES/"hf002-03-damage-exp.csv",encoding="latin1",low_memory=False,
                    usecols=["tree","year","dam_90"])
    a = a[a.species.isin(["ACRU","QURU"]) & a.year.isin([1991,1992,1993,1994])].copy()
    a = a.merge(b[b.year.eq(1990)][["tree","dam_90"]],on="tree",validate="many_to_one")
    a["injury"]=a.dam_90.map({"UPRT":"root","RTBR":"root","SNAP":"bole","STSN":"bole","CRSN":"bole"})
    a=a.dropna(subset=["injury","y","can_90"]).copy()
    leaf=a.leaf.str.extract(r"L([1-4])",expand=False).astype(float)
    leaf=leaf.mask(a.leaf.eq("F")|a.leaf.str.fullmatch(r"W[1-4]"),0)
    s=a[["basp","trsp","brsp"]].apply(sprout)
    assert leaf.notna().all() and s.notna().all().all()
    a["basal"]=s.basp.astype(int)
    a["upper"]=(leaf.gt(0)|s.trsp|s.brsp).astype(int)
    a["D"]=2-a.basal-a.upper
    a["pattern"]=a.basal.astype(str)+a.upper.astype(str)
    a["strip"]=(a.y//40).clip(upper=3)
    a["id"]=a.tree.astype(str)
    assert not a.duplicated(["tree","year"]).any()
    follow=a[["tree","year","D"]].rename(columns={"D":"next"}).copy()
    follow.year-=1
    past=a[["tree","year","D"]].rename(columns={"D":"past"}).copy()
    past.year+=1
    a=a[a.year.isin([1992,1993]) & a.D.lt(2)].merge(follow,on=["tree","year"],how="left",validate="one_to_one")
    a=a.merge(past,on=["tree","year"],how="left",validate="one_to_one")
    assert a["next"].notna().all()
    return a


def get_mice():
    sys.path.extend(str(f) for f in MICE.glob("*.whl"))
    import rdata
    columns=["data_type","Mouse.ID","age_assess","Time.label","facility","diet","sex","strain",
             "Gait_disorders","Forelimb_grip_strength"]
    with zipfile.ZipFile(MICE/"mouse12b.zip") as z:
        f,=[i for i in z.namelist() if i.endswith(".RData")]
        a=rdata.read_rda(io.BytesIO(z.read(f)))["merged_dat"].loc[:,columns].copy()
    a=a.rename(columns={"Time.label":"visit","Gait_disorders":"gait","Forelimb_grip_strength":"grip"})
    a["id"]=a.data_type.astype(str)+"/"+a["Mouse.ID"].astype(str)
    for c in ["data_type","visit","facility","diet","sex","strain"]:
        a[c]=a[c].astype("string").str.strip()
    assert not a.duplicated(["id","visit"]).any()
    s=a[["data_type","visit"]].drop_duplicates().copy()
    s["seq"]=pd.to_numeric(s.visit.str.extract(r"^(?:T|mo)([0-9]+)$", expand=False))
    s.loc[s.visit.eq("BL"),"seq"]=0
    assert s.seq.notna().all()
    s=s.sort_values(["data_type","seq"])
    s["next_label"]=s.groupby("data_type").visit.shift(-1)
    a["D"]=2*(a.gait+a.grip)
    assert set(a.D.dropna().unique()) <= set(range(5))
    a["pattern"]=np.where(a.gait.eq(.5)&a.grip.eq(0),"gait",np.where(a.gait.eq(0)&a.grip.eq(.5),"grip","other"))
    j=a[["id","visit","D","age_assess"]].rename(columns={"visit":"next_label","D":"next","age_assess":"future_age"})
    a=a.merge(s.drop(columns="seq"),on=["data_type","visit"],validate="many_to_one")
    a=a.dropna(subset=["next_label","D","age_assess",*MOUSE_ENV]).copy()
    for c in MOUSE_ENV:
        a=a[~a[c].str.lower().isin(["unknown","unreported","na","n/a",""])].copy()
    a=a.merge(j,on=["id","next_label"],how="left",validate="one_to_one")
    a["age_band"]=(a.age_assess//28).astype(int)
    a["gap"]=a.future_age-a.age_assess
    reversed_ids=a.loc[a.gap.le(0),"id"].unique()
    a=a[~a.id.isin(reversed_ids)].copy()
    assert a.gap.dropna().gt(0).all()
    a=a.sort_values(["id","age_assess"])
    return a


def interval(k,n):
    return (beta.ppf(.0125,k,n-k+1) if k else 0,
            beta.ppf(.9875,k+1,n-k) if k<n else 1)


def all_overlap(a,keys,name,k):
    """Conditional hypergeometric test using every complete common-stratum record."""
    m1=m0=weight=0
    est=expect=0.
    observed=start=0
    dist=np.array([1.])
    for _,g in a.dropna(subset=["next"]).groupby(keys,observed=True):
        x=g.loc[g.arm.eq(1),"next"].ge(k);y=g.loc[g.arm.eq(0),"next"].ge(k)
        if not len(x) or not len(y):
            continue
        w=min(len(x),len(y));weight+=w; m1+=len(x);m0+=len(y)
        est+=w*(x.mean()-y.mean())
        n=len(x)+len(y);h=int(x.sum()+y.sum());draw=len(x)
        lo=max(0,draw-(n-h)); hi=min(draw,h)
        dist=np.convolve(dist,hypergeom.pmf(np.arange(lo,hi+1),n,h,draw))
        observed+=int(x.sum()); start+=lo; expect+=draw*h/n
    if weight:
        assert abs(dist.sum()-1)<1e-8
        p=dist[abs(start+np.arange(len(dist))-expect)>=abs(observed-expect)-1e-9].sum()
        all_data.append(dict(**name,k=k,n1=m1,n0=m0,overlap=weight,diff=est/weight,p=min(1.,p)))


def compare(frame,keys,sample,year,test,positive,thresholds):
    a=frame.dropna(subset=keys).copy()
    a["arm"]=positive(a).astype(int)
    assert a.id.is_unique
    a["keyhash"]=a.id.map(lambda x:hashlib.sha256(x.encode()).hexdigest())
    a=a.sort_values("keyhash")
    a["copy"]=a.groupby(keys+["arm"],observed=True).cumcount()
    index=keys+["copy"]
    cols=index+["id","next"]+(["gap"] if "gap" in a and "gap" not in index else [])
    p=a[a.arm.eq(1)][cols].merge(a[a.arm.eq(0)][cols],on=index,suffixes=("_1","_0"),validate="1:1")
    name=dict(sample=sample,landmark=year,contrast=test)
    pair_rows.extend(dict(**name,**r) for r in p.to_dict("records"))
    sizes=a.groupby("arm").size()
    complete=p.dropna(subset=["next_1","next_0"])
    n=len(complete)
    for arm in [1,0]:
        for state,count in complete[f"next_{arm}"].value_counts().items():
            matrices.append(dict(**name,arm=arm,next_state=int(state),count=count,total_complete=n))
    for k in thresholds:
        all_overlap(a,keys,name,k)
        d=e=diff=lo=hi=pval=np.nan
        x=complete.next_1.ge(k)
        y=complete.next_0.ge(k)
        if n:
            d=int((x&~y).sum());e=int((~x&y).sum())
            l1,h1=interval(d,n);l2,h2=interval(e,n)
            lo,hi=l1-h2,h1-l2
            diff=(d-e)/n
            pval=binomtest(d,d+e).pvalue if d+e else 1
        # Range among all equally large exact matchings, using binary extremes
        # for unknown follow-up scores only as an algebraic sensitivity.
        nall=0;al=ah=0
        for _,g in a.groupby(keys,observed=True):
            sides=[g.loc[g.arm.eq(t),"next"] for t in (1,0)]
            m=min(map(len,sides))
            if not m: continue
            mins=[max(0,m-int(z.lt(k).sum()+z.isna().sum())) for z in sides]
            maxes=[min(m,int(z.ge(k).sum()+z.isna().sum())) for z in sides]
            al+=mins[0]-maxes[1];ah+=maxes[0]-mins[1];nall+=m
        assert nall==len(p)
        summary.append(dict(**name,k=k,eligible1=sizes.get(1,0),eligible0=sizes.get(0,0),
                    pairs=len(p),complete=n,events1=int(x.sum()),events0=int(y.sum()),
                    discord1=d,discord0=e,diff=diff,lo95=lo,hi95=hi,p=pval,
                    any_pair_min=al/nall if nall else np.nan,any_pair_max=ah/nall if nall else np.nan))


MOUSE_ENV=["data_type","facility","diet","sex","strain"]
if __name__=="__main__":
    trees=get_trees()
    for (sp,yr),v in trees.groupby(["species","year"]):
        env=["can_90","strip"]
        keys=env+["injury"]
        compare(v[v.D.eq(1)],keys,sp,yr,"composition",lambda a:a.upper.eq(1),[1,2])
        compare(v,keys,sp,yr,"order_1_vs_0",lambda a:a.D.eq(1),[1,2])
        one=v[v.D.eq(1)].dropna(subset=["past"])
        compare(one,keys+["past"],sp,yr,"composition_same_history",lambda a:a.upper.eq(1),[1,2])
        compare(one,keys+["pattern"],sp,yr,"history_at_1",lambda a:a.past.ge(1),[1,2])
        for d in (0,1):
            compare(v[v.D.eq(d)],env+["pattern"],sp,yr,f"injury_at_{d}",lambda a:a.injury.eq("root"),[1,2])
    mice=get_mice()
    for test,mask,positive in [("composition",mice.D.eq(1),lambda a:a.pattern.eq("gait")),
                               ("order_1_vs_0",mice.D.isin([0,1]),lambda a:a.D.eq(1))]:
        d=mice[mask].drop_duplicates("id")
        compare(d,MOUSE_ENV+["visit","age_band"],"mouse",0,test,positive,range(1,5))
        exact=d.dropna(subset=["gap"]).copy()
        compare(exact,MOUSE_ENV+["visit","age_assess","gap"],"mouse",0,test+"_exact_days",positive,range(1,5))
    res=pd.DataFrame(summary)
    primary=res[res.contrast.eq("composition")&res.k.eq(1)&res.landmark.isin([0,1992])].sort_values("p")
    assert len(primary)==3
    adjusted=0.
    for i,(idx,row) in enumerate(primary.iterrows()):
        adjusted=min(1.,max(adjusted,(3-i)*row.p))
        res.loc[idx,"holm_primary"]=adjusted
    save("contrasts.csv",res)
    pairs=pd.DataFrame(pair_rows)
    save("matched.csv",pairs)
    visible=[]
    for (sp,yr,c),g in pairs[pairs["sample"].ne("mouse")].groupby(["sample","landmark","contrast"]):
        healthy=g[g.next_1.lt(2)&g.next_0.lt(2)]
        x=healthy.next_1.eq(1);y=healthy.next_0.eq(1)
        visible.append(dict(sample=sp,landmark=yr,contrast=c,pairs=len(g),
                            both_still_green=len(healthy),one_zone_1=int(x.sum()),one_zone_0=int(y.sum())))
    save("still_green.csv",pd.DataFrame(visible))
    save("state_counts.csv",pd.DataFrame(matrices))
    save("all_common_strata.csv",pd.DataFrame(all_data))
