"""Verify the stored forecasts against donor-only counts and the bounds against LP."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy.optimize import linprog

root=Path(__file__).resolve().parent
source=Path(sys.argv[1]) if len(sys.argv)>1 else root.parent/"reserve-selection-balance"
if not (source/"mouse_panel.csv.gz").exists(): source=root
p=pd.read_csv(root/"forecasts.csv")
s=pd.read_csv(root/"scores.csv")
b=pd.read_csv(root/"sharp_bounds.csv")
ratio=pd.read_csv(root/"source_odds.csv").set_index("species").odds_ratio
c=pd.read_csv(root/"age_contrasts.csv")
intervals=[]
for sp in ["plant","mouse"]:
    raw=pd.read_csv(source/f"{sp}_panel.csv.gz",float_precision="round_trip").dropna(subset=["current","age"])
    raw["agegroup"]=np.where(raw.age<=2,"young",np.where(raw.age>=4,"old","mid")) if sp=="plant" else raw.age.map({450:"young",600:"mid1",750:"mid2",900:"old"})
    raw["setting"]=raw.t.astype(str) if sp=="plant" else raw.env
    theta=ratio.loc["plant" if sp=="mouse" else "mouse"]
    for (hold,e,age),g in p[p.species==sp].groupby(["cluster","setting","age"]):
        outside=raw[raw.cluster.astype(str)!=str(hold)]
        threshold=outside[outside.t==2014].current.median() if sp=="plant" else .80
        hdata=outside[(outside.current>threshold)&(outside.setting==str(e))]
        for col,ref_age in [("cross_frozen","young"),("cross_age_specific",age)]:
            h=hdata[hdata.agegroup==ref_age].y.dropna()
            level=(h.sum()+.5)/(len(h)+1)
            level_low=1/(1+(1/level-1)/theta)
            np.testing.assert_allclose(np.where(g.D,level_low,level),g[col])
    groups=c[c.species==sp]
    ids=sorted(groups.cluster.unique())
    counts=np.random.default_rng(411).multinomial(len(ids),np.ones(len(ids))/len(ids),size=10000)
    for col in ["observed","cross_frozen","cross_age_specific","donor_all","missing_lo","missing_hi"]:
        part=groups.groupby("cluster")[col].agg(["sum","count"]).reindex(ids)
        boot=(counts@part["sum"])/(counts@part["count"])
        intervals.append([sp,col,groups[col].mean(),*np.quantile(boot,[.025,.975])])
    for row in b[(b.species==sp)&(b.environment!="equal_settings")].itertuples():
        envdata=raw[(raw.setting==str(row.environment))&(raw.agegroup=="young")]
        qlo=envdata.y.sum()/len(envdata)
        qhi=(envdata.y.sum()+envdata.y.isna().sum())/len(envdata)
        wy=np.array([1-row.D_young,row.D_young]); wo=np.array([1-row.D_old,row.D_old])
        lp=[]
        for sign in [1,-1]:
            sol=linprog(sign*wo,A_ub=[wy,-wy],b_ub=[qhi,-qlo],bounds=[(0,1)]*2,method="highs")
            assert sol.success
            lp.append(sign*sol.fun)
        np.testing.assert_allclose(lp,[row.old_min_fixed,row.old_max_fixed],atol=1e-10)
    for r in s[s.species==sp].itertuples():
        np.testing.assert_allclose(np.mean(abs(groups[r.model]-groups.observed)),r.mae)
pd.DataFrame(intervals,columns=["species","variable","mean","lo","hi"]).to_csv(root/"group_uncertainty.csv",index=False)
print("Verified held-out and frozen anchors for each group, every environment's sharp bound by linear programming, and primary scores.")
