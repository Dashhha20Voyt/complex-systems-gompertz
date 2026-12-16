"""Exploratory equal-window curvature contrast, ad libitum DRiDO mice.

Use the fixed group under observation at day 450, regardless of weight.
Report interval-average hazards per 1,000 mouse-days under independent censoring.
"""
from pathlib import Path

import numpy as np
import pandas as pd


def main():
    root = Path(__file__).resolve().parents[2]
    data = pd.read_csv(root / "work/drido-stop-test/lifespan.csv")
    mice = data.loc[data.Diet.eq("AL") & data.SurvDays.gt(450)].copy()
    assert mice.MouseID.is_unique
    event = mice.Died & mice.COE.ne("Missing (MSG)")
    days = np.sort(mice.loc[event & mice.SurvDays.le(990),"SurvDays"].unique())
    clusters = sorted(mice.Cohort.unique())
    deaths = np.array([[(mice.Cohort.eq(c) & event & mice.SurvDays.eq(t)).sum()
                        for t in days] for c in clusters])
    at_risk = np.array([[(mice.Cohort.eq(c) & mice.SurvDays.ge(t)).sum()
                         for t in days] for c in clusters])
    bands = [(days>a) & (days<=a+180) for a in (450,630,810)]

    def measures(weights):
        events = weights@deaths
        sizes = weights@at_risk
        cum_haz = -np.log1p(-np.divide(events,sizes,where=sizes>0,out=np.zeros_like(events,dtype=float)))
        rates = np.stack([cum_haz[:,mask].sum(axis=1)*1000/180 for mask in bands],axis=1)
        return np.column_stack((rates,rates[:,2]-rates[:,0],rates[:,2]-2*rates[:,1]+rates[:,0]))

    rng = np.random.default_rng(411)
    m = len(clusters)
    w = rng.multinomial(m,np.ones(m)/m,size=20000)
    draws = np.vstack([measures(z) for z in np.array_split(w,20)])
    names = ["450-630","630-810","810-990","last minus first","second difference"]
    table = pd.DataFrame(dict(measure=names,estimate=measures(np.ones((1,m)))[0],
                              lower=np.quantile(draws,.025,axis=0),upper=np.quantile(draws,.975,axis=0)))
    print("Mice:",len(mice),"cohorts:",m,"deaths:",[int(deaths[:,b].sum()) for b in bands])
    print(table.round(3).to_string(index=False))


if __name__=="__main__":
    main()
