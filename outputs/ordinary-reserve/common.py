"""Identical six-and-a-half-year-old deer for two transfer environments, plus snow strata."""
import numpy as np
import pandas as pd
from multiyear import OUT, RAW, HORIZONS, YEAR, load_deer, pyreadr, km, interval

p=pd.read_csv(OUT/"deer_annual_predictions.csv")
p=p[(p.age==6.5)&p.site.isin(["Jackson","Whiskey - Dubois"])].copy()
p=p[p.groupby(["id","year","offset"]).site.transform("nunique")==2]
e=load_deer()[["id","year","duration","event","all_deaths"]]
p=p.merge(e,on=["id","year"],validate="many_to_one")
s=pyreadr.read_r(str(RAW/"14218251_data_Survival_Monthly.rds"))[None]
s=s.loc[s["start.num"].eq(1)&s["end.num"].eq(2),["new_aid","year","sd.cum"]].copy()
s["year"]=s.year.str.replace("winter","").astype(int)
s=s.rename(columns={"new_aid":"id","sd.cum":"snow"})
assert not s.duplicated(["year","id"]).any()
threshold={year:s.loc[s.year<year,"snow"].median() for year in p.year.unique()}
p=p.merge(s,on=["id","year"],validate="many_to_one")
p["snow_group"]=np.where(p.snow>p.year.map(threshold),"above_prior_median","at_or_below_prior_median")
p=p.sort_values("year").drop_duplicates(["site","offset","id"])
rows=[]
for (site,offset),group in p.groupby(["site","offset"]):
    for level,g in [("all",group),*group.groupby("snow_group")]:
        for j,t in enumerate(HORIZONS):
            low,high=interval(g,t*YEAR)
            rows.append(dict(site=site,offset=offset,snow_group=level,years=t,n=len(g),
                       at_risk=(g.duration>=t*YEAR).sum(),pred=g[f"p{j}"].mean(),
                       obs=km(g,t*YEAR),ci_low=low,ci_high=high))
q=pd.DataFrame(rows)
q.to_csv(OUT/"common_age_6_5.csv",index=False)
print(q[(q.offset==17)&q.years.isin([1,2,3])].round(3).to_string(index=False))
