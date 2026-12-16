"""Rebuild dated baseline states from the authors' phenotyping archive and weights."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd

OUT=Path(__file__).resolve().parent
sys.path.insert(0,str(OUT.parent/"drido-markers"))
import markers as mk


def main():
    w,animals=mk.source_tables()
    wide=mk.source().set_index("MouseID")
    w=w[w.age.ge(180)].sort_values(["MouseID","age"]).copy()
    w["peak"]=w.groupby("MouseID").weight.cummax()
    histories={i:(z.age.to_numpy(),z.weight.to_numpy(),z.peak.to_numpy()) for i,z in w.groupby("MouseID")}
    info=animals.set_index("MouseID")
    frames=[]
    counts=[]
    for wave,fi_tag,cbc_tag in [("F10","Y1B","Y1"),("F16","Y2A",None),
                                ("F22","Y2B","Y2"),("F28","Y3A",None),("F34","Y3B","Y3")]:
        fi=wide[[fi_tag+"_Frailty_"+k for k in ["AgeInDays","Frailty","Temperature"]]].copy()
        fi.columns=["fi_day","fi","temp"]
        assays={"FI":(fi,["fi_day"])}
        if cbc_tag:
            cbc=wide[[cbc_tag+"_CBC_"+k for k in ["AgeInDays","RDWcv","Hgb","NLR","NumPlt"]]].copy()
            cbc.columns=["cbc_day","rdw","hb","nlr","plt"]
            both=fi.join(cbc).dropna()
            counts.append(dict(wave=wave,paired=len(both),within14=int(((both.fi_day-both.cbc_day).abs()<=14).sum()),
                               separation=(both.fi_day-both.cbc_day).abs().median()))
            assays["CBC"]=(cbc,["cbc_day"])
            assays["both"]=(both[(both.fi_day-both.cbc_day).abs()<=14],["fi_day","cbc_day"])
        for protocol,(raw,dates) in assays.items():
            obs=raw.dropna().copy()
            obs["day"]=obs[dates].max(axis=1)
            obs=obs.join(info[["SurvDays","Died","COE","Diet","Cohort"]],how="inner")
            obs=obs[obs.SurvDays>obs.day].copy()
            weight=[]
            for i,t in obs.day.items():
                if i not in histories: weight.append((np.nan,np.nan));continue
                a,b,c=histories[i]
                l=np.searchsorted(a,t-42,side="left")
                r=np.searchsorted(a,t,side="right")
                dates_w=a[l:r]
                if r-l<3 or dates_w[-1]<t-14 or dates_w[-1]-dates_w[0]<28:
                    weight.append((np.nan,np.nan));continue
                tc=dates_w-dates_w.mean()
                weight.append((b[r-1]/c[r-1],30*(tc@b[l:r])/(tc@tc)))
            obs["ratio"]=[v[0] for v in weight];obs["rate"]=[v[1] for v in weight]
            obs["days"]=obs.SurvDays-obs.day
            obs["event"]=obs.Died & obs.COE.ne("Missing (MSG)")
            frames.append(obs.dropna(subset=["ratio","rate"]).drop(columns=["SurvDays","Died","COE"]).reset_index()
                          .assign(protocol=protocol,wave=wave))
    panel=pd.concat(frames,ignore_index=True)
    assert not panel.duplicated(["MouseID","protocol","wave"]).any()
    panel.to_csv(OUT/"visits.csv.gz",index=False)
    fi_days=wide.filter(regex="_Frailty_AgeInDays$").to_numpy(float)
    cbc_days=wide.filter(regex="_CBC_AgeInDays$").to_numpy(float)
    gaps=np.abs(fi_days[:,:,None]-cbc_days[:,None,:])
    pd.DataFrame([dict(minimum=float(np.nanmin(gaps)),
                       mice_within_14=int((gaps<=14).any(axis=(1,2)).sum()))]).to_csv(
                           OUT/"all_visit_dates.csv",index=False)
    pd.DataFrame(counts).to_csv(OUT/"assay_overlap.csv",index=False)
    print(pd.DataFrame(counts).to_string(index=False))
    print(panel.groupby(["protocol","wave"]).day.agg(["size","median"]).to_string())


if __name__=="__main__": main()
