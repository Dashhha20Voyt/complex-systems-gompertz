"""Calendar and plot matched all-cause mortality. Input: Burgess et al. Figshare v1 ZIP."""
import hashlib
import sys,zipfile
from pathlib import Path
import numpy as np
import pandas as pd

OUT=Path(__file__).resolve().parent
SITE=["Block_plot","Herbivory_trt","Enrichment_trt"]

def summarize(d,label, cells_out):
    cells=[]
    for key,g in d.groupby(SITE):
        x=g[g.cohort=="T3"].status; y=g[g.cohort=="T6"].status
        if x.empty or y.empty: continue
        w=len(x)*len(y)/(len(x)+len(y))
        row=dict(zip(SITE,key),analysis=label,weight=w)
        for tag,z in (("old",x),("young",y)):
            row.update({tag+"_n":len(z),tag+"_dead":int(z.eq(0).sum()),tag+"_unknown":int(z.isna().sum()),
                        tag+"_risk":z.eq(0).sum()/z.count() if z.count() else np.nan,
                        tag+"_lo":z.eq(0).mean(),tag+"_hi":(z.eq(0)|z.isna()).mean()})
        cells.append(row)
    s=pd.DataFrame(cells)
    assert s[["old_risk","young_risk"]].notna().all().all()
    def avg(col):
        return np.average(s[col],weights=s.weight)
    delta=avg("old_risk")-avg("young_risk")
    idx=s.Block_plot.unique()
    num=np.array([(g.weight*(g.old_risk-g.young_risk)).sum() for site in idx for g in [s[s.Block_plot.eq(site)]]])
    den=s.groupby("Block_plot",sort=False).weight.sum().reindex(idx).to_numpy()
    assert np.isclose(num.sum()/den.sum(),delta)
    rng=np.random.default_rng(180311)
    weight=rng.multinomial(len(idx),np.ones(len(idx))/len(idx),size=20000)
    boot=(weight@num)/(weight@den)
    omitted=(num.sum()-num)/(den.sum()-den)
    prefixes=np.array([v[0] for v in idx])
    groups=np.unique(prefixes)
    block_num=np.array([num[prefixes==b].sum() for b in groups])
    block_den=np.array([den[prefixes==b].sum() for b in groups])
    weights4=rng.multinomial(len(groups),np.ones(len(groups))/len(groups),size=20000)
    boot4=(weights4@block_num)/(weights4@block_den)
    cells_out.extend(cells)
    return dict(analysis=label,total_eligible=len(d),cells=len(s),plots=len(idx),
                old_n=s.old_n.sum(),new_n=s.young_n.sum(),old_dead=s.old_dead.sum(),new_dead=s.young_dead.sum(),
                unobserved=s.old_unknown.sum()+s.young_unknown.sum(),old_standardized=avg("old_risk"),
                new_standardized=avg("young_risk"),difference=delta,bootstrap_lo=np.quantile(boot,.025),
                bootstrap_hi=np.quantile(boot,.975),omit_plot_min=omitted.min(),omit_plot_max=omitted.max(),
                four_blocks_lo=np.quantile(boot4,.025),four_blocks_hi=np.quantile(boot4,.975),
                missing_diff_lo=avg("old_lo")-avg("young_hi"),missing_diff_hi=avg("old_hi")-avg("young_lo"))

def main(path):
    assert hashlib.md5(path.read_bytes()).hexdigest()=="dc3ac1bbf1faa1abe487534b1fd7a0bf"
    with zipfile.ZipFile(path) as z:
        def table(name):
            return pd.read_csv(z.open(next(i for i in z.namelist() if i.endswith("/"+name))),encoding="utf-8-sig")
        d=table("Recruit mortality.csv")
        behaviour=table("Predation and Polyp data.csv")
        ids=table("Species IDs.csv")
        sizes=table("Colony size over time.csv")
    key=["Un_ID","Timepoint"]
    assert d.groupby("Un_ID")[SITE+["Rec_timepoint"]].nunique().le(1).all().all()
    contrad=d.groupby(key).Alive.nunique()
    bad=set(contrad[contrad.gt(1)].index.get_level_values(0))
    notes=set(d.loc[~d.Notes1.fillna("").astype(str).str.strip().isin(["","0"]),"Un_ID"])
    clean=d[~d.Un_ID.isin(bad)].drop_duplicates(key)
    start=clean[clean.Timepoint.eq("T6") & clean.Alive.eq(1) & clean.Rec_timepoint.isin(["T3","T6"])]
    end=clean[clean.Timepoint.eq("T9")][["Un_ID","Alive"]].rename(columns={"Alive":"status"})
    eligible=start.merge(end,on="Un_ID",how="left",validate="one_to_one").rename(columns={"Rec_timepoint":"cohort"})
    cells=[]
    res=[summarize(eligible,"primary",cells),summarize(eligible[~eligible.Un_ID.isin(notes)],"no_notes",cells)]
    result=pd.DataFrame(res)
    pd.DataFrame(cells).to_csv(OUT/"matched_cells.csv",index=False)
    result.to_csv(OUT/"matched_results.csv",index=False)
    eligible[["Un_ID",*SITE,"cohort","status"]].to_csv(OUT/"eligible.csv",index=False)
    size6=sizes[sizes.Timepoint.eq("T6")][["Un_ID","Size"]].drop_duplicates()
    cov=eligible.merge(size6,on="Un_ID",how="left",validate="one_to_one")
    cov.groupby("status",dropna=False).Size.agg(["count","size"]).to_csv(OUT/"size_coverage.csv")
    print(result.round(4).to_string(index=False))
    print("Conflicting IDs",len(bad),"any nontrivial note",len(notes),"source rows",len(d),
          "mortality waves",sorted(d.Timepoint.unique()),"behavior columns",behaviour.columns.to_list(),
          "partial flag",ids.flag_partial_mortality.value_counts().to_dict())

if __name__=="__main__":
    main(Path(sys.argv[1]))
