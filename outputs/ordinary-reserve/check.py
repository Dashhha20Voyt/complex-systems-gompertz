"""Sensitivity checks of stock transfer, sampling uncertainty and record linkage."""
import numpy as np
import pandas as pd
from analyze import OUT, RAW, SPECIES


def woody_bridge():
    # Additive transfer in kilograms, anchored just once in June. No target updates thereafter.
    # Donor seasonal budgets are expressed as fractions of their June concentration.
    w=pd.read_csv(RAW/"stems.csv")
    chemicals=["starch","sucrose","glucose","fructose","raffinose","stachyose"]
    w["z"]=w[chemicals].sum(axis=1,min_count=len(chemicals))
    w=w[w.site=="Harvard"].groupby(["species","year","month","tree"],as_index=False).z.mean()
    w=w.groupby(["species","year","month"]).z.median().unstack()
    w["march_after"]=w.groupby(level=0)[3].shift(-1)
    w=w.dropna(subset=[6,9,11,"march_after"])
    w["aug"]=(w[6]+2*(w[9]-w[6])/3)/w[6]
    w["oct"]=(w[9]+(w[11]-w[9])/2)/w[6]
    w["dec"]=(w[11]+(w.march_after-w[11])/4)/w[6]
    r=pd.read_csv(OUT/"tree_forecasts.csv")
    rows=[]
    for (sp,i),g in r.groupby(["species","tree"]):
        x=g.loc[g.start==6,"initial"].item()
        donors=w[w.index.get_level_values("species")!=SPECIES[sp]]
        for month,key in [(8,"aug"),(10,"oct"),(12,"dec")]:
            draws=x*donors[key].to_numpy()
            measured=g.loc[g.end==month,"actual"].item()
            rows.append(dict(species=sp,tree=i,month=month,june=x,actual=measured,
                            pred=np.median(draws),min_prediction=draws.min(),
                            pct_error=100*abs(np.median(draws)-measured)/x,
                            pct_baseline=100*abs(x-measured)/x))
    q=pd.DataFrame(rows);q.to_csv(OUT/"trees_from_june.csv",index=False)
    return q.groupby("species")[["pct_error","pct_baseline"]].mean()


def within_compartment():
    # Same physiological variable across independent species and across calendar years.
    a=pd.read_csv(RAW/"stems.csv")
    chemicals=["starch","sucrose","glucose","fructose","raffinose","stachyose"]
    a["x"]=a[chemicals].sum(axis=1,min_count=len(chemicals))
    a=a.groupby(["site","species","tree","year","month"],as_index=False).x.mean()
    step={3:(6,0),6:(9,0),9:(11,0),11:(3,1)}
    all_pairs=[]
    for month,(nextmonth,years) in step.items():
        s=a[a.month==month].copy();s["lookup"]=s.year+years
        h=s.merge(a[a.month==nextmonth],left_on=["site","species","tree","lookup"],
                  right_on=["site","species","tree","year"],suffixes=("","_next"),validate="one_to_one")
        h=h.dropna(subset=["x","x_next"]).copy()
        h["endkey"]=h.year_next*12+h.month_next;h["startkey"]=h.year*12+h.month
        h["fraction"]=h.x_next/h.x-1
        all_pairs.append(h)
    pairs=pd.concat(all_pairs,ignore_index=True);rows=[]
    for i in pairs.itertuples():
        donors=pairs[(pairs.species!=i.species)&(pairs.site==i.site)&(pairs.month==i.month)&(pairs.endkey<i.startkey)]
        if donors.species.nunique()<2 or len(donors)<5:continue
        delta=donors.groupby("species").fraction.median().median()
        rows.append(dict(site=i.site,species=i.species,tree=i.tree,year=i.year,month=i.month,
                         measured=i.fraction,pred=delta,error=100*abs(i.fraction-delta),
                         persistence=100*abs(i.fraction)))
    q=pd.DataFrame(rows);q.to_csv(OUT/"matched_stem_forecasts.csv",index=False)
    return q.groupby(["site","species"])[["error","persistence"]].mean().groupby("site").mean()


def bootstrap():
    rng=np.random.default_rng(20261216)
    a=pd.read_csv(OUT/"animal_reserve_forecasts.csv")
    rows=[]
    for key,g in a.groupby(["target","site","donor","phase"]):
        diff=(g.error-g.persistence).groupby(g.subject).mean().to_numpy()
        bs=rng.choice(diff,(2000,len(diff)),replace=True).mean(axis=1)
        rows.append(dict(zip(["target","site","donor","phase"],key))|
                    dict(effect=diff.mean(),low=np.quantile(bs,.025),high=np.quantile(bs,.975)))
    pd.DataFrame(rows).to_csv(OUT/"uncertainty.csv",index=False)


if __name__=="__main__":
    print(woody_bridge().round(2)); print(within_compartment().round(2)); bootstrap()
    r=pd.read_csv(RAW/"forest.csv")
    for fn,col in [("census.csv","StemTag"),("inventory.csv","tag")]:
        h=pd.read_csv(RAW/fn,usecols=[col],encoding="latin1")
        print(fn,len(set(r.tag)&set(pd.to_numeric(h[col],errors="coerce").dropna())))
