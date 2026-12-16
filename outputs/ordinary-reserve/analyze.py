"""Chronologically external transfer of seasonal reserve changes and winter survival."""
from pathlib import Path
import calendar
import numpy as np
import pandas as pd

OUT = Path(__file__).resolve().parent
RAW = OUT.parents[1] / "work" / "ordinary-reserve-20261216"
SPECIES = {"Red maple":"acru","Red oak":"quru","Paper birch":"bepa",
           "White ash":"fram","White pine":"pist"}


def forest():
    a = pd.read_csv(RAW/"stems.csv")
    chemicals = ["starch","sucrose","glucose","fructose","raffinose","stachyose"]
    a["total"] = a[chemicals].sum(axis=1,min_count=len(chemicals))
    a = a[(a.site=="Harvard") & a.month.isin([3,6,9,11])].copy()
    a = a.groupby(["year","month","species","tree"],as_index=False).total.mean()
    a = a.groupby(["year","month","species"],as_index=False).total.median()
    a["key"] = a.year*12+a.month
    step = {3:3, 6:3, 9:2, 11:4}
    a["next"] = a.key+a.month.map(step)
    m=a.merge(a[["key","species","total"]],left_on=["next","species"],right_on=["key","species"],
              suffixes=("", "_next"),validate="many_to_one")
    m["rate"] = np.log(m.total_next/m.total)/m.month.map(step)
    rates=m.groupby(["species","month"]).rate.median().reset_index()
    raw=pd.read_csv(RAW/"forest.csv")
    raw["value"]=raw[["sugar","starch"]].sum(axis=1,min_count=2)
    raw["month"]=raw.month.map({name:i for i,name in enumerate(calendar.month_name) if name})
    assert not raw.duplicated(["species","tag","month","organ"]).any()
    budget=raw.pivot(index=["species","tag","month"],columns="organ",values="value").dropna().sum(axis=1)
    rows=[]
    phase={1:11,2:11,3:3,4:3,5:3,6:6,7:6,8:6,9:9,10:9,11:11,12:11}
    for (sp,tag),obs in budget.groupby(level=["species","tag"]):
        x=obs.droplevel(["species","tag"]).sort_index()
        other=rates[rates.species!=SPECIES[sp]].groupby("month").rate.median()
        assert set(other.index)==set(step) and set(x.index)=={1,4,6,8,10,12}
        for i,j in zip(x.index[:-1],x.index[1:]):
            factor=np.exp(sum(other[phase[k]] for k in range(i,j)))
            rows.append(dict(species=sp,tree=tag,site="Harvard Forest",start=i,end=j,
                             initial=x[i],actual=x[j],pred=x[i]*factor))
    r=pd.DataFrame(rows)
    r["pct_error"]=100*abs(r.pred-r.actual)/r.initial
    r["pct_persistence"]=100*abs(r.initial-r.actual)/r.initial
    r["kg_error"]=abs(r.pred-r.actual);r["kg_persistence"]=abs(r.initial-r.actual)
    r["sign_correct"]=(np.sign(r.pred-r.initial)==np.sign(r.actual-r.initial))
    r["direction"]=np.sign(r.actual-r.initial)
    r.to_csv(OUT/"tree_forecasts.csv",index=False)
    fields=["pct_error","pct_persistence","kg_error","kg_persistence","sign_correct"]
    out=r.groupby("species")[fields].mean()
    out["n_trees"]=r.groupby("species").tree.nunique()
    out.to_csv(OUT/"tree_species.csv")
    return out


def read_transitions():
    m=pd.read_csv(RAW/"8357409_nutritiondata.csv").sort_values(["id","year"])
    m["fall"]=m.SpringFat+m.change
    def frame(species,site,subject,phase,startyear,endyear,x,y):
        return pd.DataFrame(dict(species=species,site=site,subject=subject,phase=phase,
                                 startyear=startyear,endyear=endyear,x=x,y=y))
    early=m.groupby("id").shift()
    consecutive=(m.year-early.year==1)&np.isclose(m.Age-early.Age,1,atol=.02)
    summer=frame("deer","Western Wyoming",m.id,"summer",m.year,m.year,m.SpringFat,m.fall)
    winter=frame("deer","Western Wyoming",m.id,"winter",early.year,m.year,early.fall,m.SpringFat)
    b=pd.read_csv(RAW/"11480729_energeticcostsdata_20240514.csv")
    # Collapse identical physiological records; exclude ambiguous pairs without arbitrarily choosing a value.
    b=b.drop_duplicates(["AID","Year","Month","Herd","prevIFBF","IFBF"])
    b=b.loc[~b.duplicated(["AID","Year","Month"],keep=False)]
    iswinter=b.Month.eq("March")
    sheep=frame("sheep",b.Herd,b.AID,np.where(iswinter,"winter","summer"),
                b.Year-iswinter.astype(int),b.Year,b.prevIFBF,b.IFBF)
    allrows=pd.concat([summer,winter[consecutive],sheep],ignore_index=True)
    allrows=allrows.dropna(subset=["x","y"]).copy()
    allrows["delta"]=allrows.y-allrows.x
    # Codes 3=March and 12=December; strict calendar ordering even within a year.
    allrows["startkey"]=12*allrows.startyear+np.where(allrows.phase=="summer",3,12)
    allrows["endkey"]=12*allrows.endyear+np.where(allrows.phase=="winter",3,12)
    return allrows


def increments(donors,x,startkey):
    a=donors[donors.endkey<startkey]
    if len(a)<10:return None
    dist=abs(a.x.to_numpy()-x)
    width=np.partition(dist,min(20,len(a))-1)[min(20,len(a))-1]
    return a.delta.to_numpy()[dist<=width+1e-10]


def track_reserves(allrows):
    records=[]
    for g in allrows.itertuples():
        donors=allrows[(allrows.species!=g.species)&(allrows.phase==g.phase)]
        for site,d in donors.groupby("site"):
            delta=increments(d,g.x,g.startkey)
            if delta is None:continue
            pred=np.median(delta)
            season_only=d.loc[d.endkey<g.startkey,"delta"].median()
            records.append(dict(target=g.species,site=g.site,donor=site,phase=g.phase,
                                year=g.startyear,subject=g.subject,x=g.x,actual=g.delta,pred=pred,
                                season_only=season_only))
    r=pd.DataFrame(records)
    r["error"]=abs(r.pred-r.actual); r["persistence"]=abs(r.actual)
    r["correct"]=(np.sign(r.actual)==np.sign(r.pred))
    r["season_error"]=abs(r.season_only-r.actual)
    r.to_csv(OUT/"animal_reserve_forecasts.csv",index=False)
    key=["target","site","donor","phase"]
    scores=r.groupby(key+["subject"])[["error","persistence","correct","season_error"]].mean().groupby(key).mean()
    scores["pairs"]=r.groupby(key).size(); scores["subjects"]=r.groupby(key).subject.nunique()
    scores.to_csv(OUT/"animal_reserve_scores.csv")
    return scores


def outcomes():
    s=pd.read_csv(RAW/"11480729_survivaldata.csv").drop_duplicates()
    assert not s.duplicated(["Date","randomID"]).any()
    sheep=pd.DataFrame(dict(target="sheep",site=s.Herd,year=s.Year,id=s.randomID,
                            x=s.IFBF,age=s.Age,duration=s["diff"],event=s.Event))
    d=pd.read_csv(RAW/"7986791_nutritiondata_lasharr2023.csv")
    gps=pd.read_csv(RAW/"7986791_gps.csv",usecols=["rid","date"])
    parts=gps.date.str.split(" ").str[0].str.split("/",expand=True).astype(int)
    gps["year"]=parts[2]-(parts[0]<7).astype(int)
    dates=gps[["rid","year"]].drop_duplicates()
    assert dates.rid.is_unique and d.rid.is_unique and (d['start.num']==1).all()
    d=d.merge(dates,how="left",on="rid",validate="one_to_one")
    d[["rid","year","decfat","age","death"]].to_csv(OUT/"deer_coverage.csv",index=False)
    d=d.dropna(subset=["year","decfat","age"])
    deer=pd.DataFrame(dict(target="deer",site="Western Wyoming",year=d.year,id=d.rid,
                           x=d.decfat,age=d.age,duration=d['end.num']*14,event=d.death))
    return pd.concat([sheep,deer],ignore_index=True)


def km(g,t):
    value=1.
    for u,h in g[g.duration<=t].groupby("duration"):
        value*=1-h.event.sum()/(g.duration>=u).sum()
    if not (g.duration>=t).any() and value>0:return np.nan
    return value


def year_scores(frame,horizons):
    rows=[]
    for (sp,site,donor,year),g in frame.groupby(["target","site","donor","year"]):
        for t in horizons:
            rows.append(dict(target=sp,site=site,donor=donor,year=year,days=t,n=len(g),
                             events=int(g.loc[g.duration<=t,"event"].sum()),
                             observed=km(g,t),pred=g[f"p{t}"].mean()))
    return rows


def winter_fate(trans):
    f=outcomes()
    samples=[]; by_year=[]; all_rows=[]
    for (sp,site),target in f.groupby(["target","site"]):
        horizons=[30,60,90] if sp=="sheep" else [28,56,84]
        for donor,d in trans[(trans.species!=sp)&(trans.phase=="winter")].groupby("site"):
            rows=[]
            for g in target.sort_values(["year","id"]).itertuples():
                delta=increments(d,g.x,12*g.year+12)
                if delta is None:continue
                p=[(g.x+delta*t/90>0).mean() for t in horizons]
                rows.append(dict(id=g.id,year=g.year,age=g.age,duration=g.duration,event=g.event,
                                 **{f"p{t}":v for t,v in zip(horizons,p)}))
            if not rows:continue
            r=pd.DataFrame(rows).drop_duplicates("id",keep="first")
            r=r.assign(target=sp,site=site,donor=donor)
            all_rows.append(r)
            by_year.extend(year_scores(r,horizons))
            r["band"]=np.select([r.age<4,r.age<8],["<4","4–<8"],default="8+")
            for group in ["all","4+","<4","4–<8","8+"]:
                h=r if group=="all" else r[r.age>=4] if group=="4+" else r[r.band==group]
                if h.empty:continue
                for t in horizons:
                    samples.append(dict(target=sp,site=site,donor=donor,age_band=group,days=t,
                              n=len(h),nrisk=int((h.duration>=t).sum()),
                              deaths=int(h.loc[h.duration<=t,"event"].sum()),
                              pred=h[f"p{t}"].mean(),observed=km(h,t)))
    scores=pd.DataFrame(samples)
    scores.to_csv(OUT/"winter_survival.csv",index=False)
    pd.DataFrame(by_year).to_csv(OUT/"winter_site_year.csv",index=False)
    pd.concat(all_rows,ignore_index=True).to_csv(OUT/"winter_predictions.csv",index=False)
    return scores


if __name__=="__main__":
    print(forest().round(3))
    trans=read_transitions();trans.to_csv(OUT/"seasonal_pairs.csv",index=False)
    print(track_reserves(trans).round(3).to_string())
    s=winter_fate(trans)
    print(s[(s.age_band=="all") & s.days.isin([84,90])].round(4).to_string(index=False))
