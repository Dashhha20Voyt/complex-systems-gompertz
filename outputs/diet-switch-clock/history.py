"""First rich interval, exact age matching and exploratory line-out excess hazard."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd

out=Path(__file__).resolve().parent
source=Path(sys.argv[1]) if len(sys.argv)>1 else out.parents[1]/"work/dataset-choices/20.04.17.panel.longswitch.csv"
x=pd.read_csv(source)
v=x.groupby(["Genotype","Cage","Treatment","Age","Diet"]).Dead.agg(["sum","size"]).reset_index()
v["entry"]=v.groupby(["Genotype","Cage"]).Age.transform("min")
v["previous"]=v.groupby(["Genotype","Cage"]).Age.shift()
rich_ids=v.groupby(["Genotype","Cage"]).Diet.min().loc[lambda s:s==8].index
rich=v[v.set_index(["Genotype","Cage"]).index.isin(rich_ids)].copy()
assert rich.Treatment.eq("CONTINUOUS").all()
rich=rich[rich.Age-rich.previous==2]
sw=v[v.Treatment.eq("2-8")].copy()
sw["last_dr"]=sw.Age.where(sw.Diet==2).groupby([sw.Genotype,sw.Cage]).transform("max")
sw=sw[(sw.Age==sw.last_dr+2)&(sw.Diet==8)]
assert len(sw)==66 and (sw.Age-sw.previous==2).all()
match=["Genotype","entry","Age"]
def mort(g):
    return g["sum"].sum()/g["size"].sum()
ref=rich.groupby(match)[["sum","size"]].sum()
rows=sw.merge(ref,on=match,how="left",suffixes=("","_ref"),validate="many_to_one")
assert rows["size_ref"].notna().all()
rows["q"]=rows["sum"]/rows["size"]
rows["q_ref"]=rows.sum_ref/rows.size_ref
rows["gap"]=rows.q-rows.q_ref
rows["extra_H"]=np.log((1-(rows.sum_ref+.5)/(rows.size_ref+1))/(1-(rows["sum"]+.5)/(rows["size"]+1)))
avg=rows.groupby("Genotype").extra_H.mean()
rows["H_external"]=rows.Genotype.map(lambda j:max(0.,avg.drop(j).mean()))
rows["with_history"]=1-(1-rows.q_ref)*np.exp(-rows.H_external)
rows.to_csv(out/"history_cages.csv",index=False)
g=rows.groupby("Genotype")[["q","q_ref","gap","with_history","extra_H","H_external"]].mean()
g["baseline_abs_error"]=abs(g.q-g.q_ref)
g["history_abs_error"]=abs(g.q-g.with_history)
g.to_csv(out/"history_lines.csv")
print("Matched means and errors by held-out genotype:",g.mean().round(5).to_dict())
print("Positive gap, improved lines:",sum(g.gap>0),sum(g.history_abs_error<g.baseline_abs_error))
print("Range of remaining error and identity of largest error",
    g.history_abs_error.min(),g.history_abs_error.max(),g.history_abs_error.idxmax())
# Matched gap uncertainty, paired by entry stratum. Resample whole physical cages.
# Controls can contribute at multiple times; a draw preserves that dependence.
rng=np.random.default_rng(41310);boots=[]
for gt,part in rows.groupby("Genotype"):
    pieces=[]
    for entry,ss in part.groupby("entry"):
        rr=rich[(rich.Genotype==gt)&(rich.entry==entry)]
        gr=sorted(rr.Cage.unique())
        weights=rng.multinomial(len(gr),np.full(len(gr),1/len(gr)),size=2000)
        risks=[]
        for age in ss.Age:
            cell=rr[rr.Age==age].set_index("Cage").reindex(gr).fillna(0)
            n=weights@cell["size"].to_numpy()
            risks.append(np.divide(weights@cell["sum"].to_numpy(),n,out=np.full(len(n),np.nan),where=n>0))
        diff=ss.q.to_numpy()[None,:]-np.array(risks).T
        w=rng.multinomial(len(ss),np.full(len(ss),1/len(ss)),size=2000)
        pieces.append(np.sum(np.where(w>0,diff*w,0),axis=1))
    boots.append(np.sum(pieces,axis=0)/len(part))
d=np.mean(boots,axis=0); d=d[np.isfinite(d)]
print("Matched gap approximate cage bootstrap",np.quantile(d,[.025,.975]),len(d))
