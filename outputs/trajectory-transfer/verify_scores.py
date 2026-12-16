"""Verify every score from held-out predictions, and check days 3-7 conditional on survival at day 2."""
from pathlib import Path
import numpy as np
import pandas as pd

root = Path(__file__).resolve().parent
p = pd.read_csv(root/"predictions.csv")
scores = pd.read_csv(root/"scores.csv").set_index(["window","mode","group","model"])
results = []
for (window,mode,group,model), x in p.groupby(["window","mode","genotype","model"]):
    s = x[[f"S{i}" for i in range(1,8)]].to_numpy()
    t = x.residual.to_numpy()[:,None]
    assert x.column_id.is_unique and (t>0).all()
    assert (s>=0).all() and (s<=1).all() and (np.diff(s,axis=1)<=0).all()
    for gap in (0,2):
        survivors = (t[:,0]>gap)
        pred = s[survivors,gap:]
        if gap:
            pred = pred/s[survivors, gap-1:gap]
        obs = t[survivors] > np.arange(gap+1,8)
        brier = ((obs-pred)**2).mean()
        mae = np.abs(obs.mean(axis=0)-pred.mean(axis=0)).mean()
        if gap==0:
            old = scores.loc[window,mode,group,model]
            assert np.allclose([brier,mae,len(obs)], [old.brier,old.curve_mae,old.n])
        results.append(dict(window=window,mode=mode,group=group,model=model,gap=gap,
                            n=len(obs),brier=brier,mae=mae))
out = pd.DataFrame(results)
out.to_csv(root/"gap_check.csv",index=False)
for (w,m,g), sub in out.groupby(["window","mode","gap"]):
    if w!=2:
        continue
    wide=sub.pivot(index="group",columns="model",values="brier")
    delta=wide.response_adjusted-wide.response_control
    mae=sub.pivot(index="group",columns="model",values="mae")
    removed_one=(delta.sum()-delta)/(len(delta)-1)
    print(w,m,g,"improved",sum(delta<0),"/",len(delta),"mean delta",delta.mean().round(5),
          "mean delta MAE", (mae.response_adjusted-mae.response_control).mean().round(5),
          "group delta range",delta.min().round(5),delta.max().round(5),
          "omit-one mean",(removed_one.min().round(5),removed_one.max().round(5)))
