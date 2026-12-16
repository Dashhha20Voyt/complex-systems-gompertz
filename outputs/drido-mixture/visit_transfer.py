"""Transfer actual-visit 60-day risks and compare fixed-age calibration groups."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy.stats import t as student

OUT=Path(__file__).resolve().parent
OLD=OUT.parent/"drido-shape-transfer"
sys.path.insert(0,str(OLD))
from transfer import ipcw, fit_predict, common

BASE=["flag","ratio","rate"]
STUDIES={
    "FI":(["fi"],[("F16","F22"),("F22","F28"),("F10","F28")]),
    "CBC":(["rdw","hb","nlr","plt"],[("F10","F22"),("F22","F34"),("F10","F34")]),
    "fixed":(["fi","temp","rdw","hb","nlr","plt"],[("600","600"),("600","750")])
}


def panels():
    v=pd.read_csv(OUT/"visits.csv.gz")
    local=OUT/"panel.csv.gz"
    f=pd.read_csv(local if local.exists() else OLD/"panel.csv.gz").assign(protocol="fixed")
    f["wave"]=f.landmark.astype(str)
    all_data=pd.concat([v,f],ignore_index=True)
    all_data["flag"]=all_data.ratio.le(.8).astype(float)
    return all_data


def prepare(d):
    arrays={}
    for kind,(extra,pairs) in STUDIES.items():
        features=BASE+extra
        sub=d[d.protocol.eq(kind)].dropna(subset=features)
        for (diet,wave),g in sub.groupby(["Diet","wave"]):
            arrays[kind,diet,wave]=(g[features].to_numpy(dtype=float),g.Cohort.to_numpy(),
                   g.days.to_numpy(),g.event.to_numpy(dtype=bool),g.MouseID.to_numpy())
    return arrays


def analysis(arrays,clusters,drop=None):
    raw=[]
    for kind,(extra,pairs) in STUDIES.items():
        for diet in ["AL","20","40","1D","2D"]:
            for a in dict.fromkeys(a for a,b in pairs):
                X,c,days,event,ids=arrays[kind,diet,a]
                for held in clusters:
                    if held==drop: continue
                    train=(c!=held)&(c!=drop)
                    F=X[train]; mu=F.mean(axis=0);sd=F.std(axis=0);sd[sd<1e-10]=1.
                    A=(F-mu)/sd
                    y,w=ipcw(days[train],event[train])
                    for _,b in ((aa,bb) for aa,bb in pairs if aa==a):
                        test,co,time,e,idb=arrays[kind,diet,b]
                        sel=co==held
                        if not sel.any(): continue
                        assert not np.intersect1d(ids[train],idb[sel]).size
                        B=(test[sel]-mu)/sd
                        preds=[]
                        for k in [3,len(extra)+3]:
                            v,fit=fit_predict(A[:,:k],B[:,:k],y,w,1.)
                            preds.append(v)
                        group=v>=np.quantile(fit,2/3)
                        support=common(A,B)
                        raw.append(pd.DataFrame(dict(protocol=kind,source=a,target=b,diet=diet,
                           cohort=held,id=idb[sel],days=time[sel],event=e[sel],high=group,
                           support=support,X2=preds[0],extended=preds[1])))
    pred=pd.concat(raw,ignore_index=True)
    rows=[]
    for (kind,a,b),g in pred.groupby(["protocol","source","target"]):
        for sample,z in [("all",g),("support",g[g.support])]:
            for label,sub in [("all",z),("low",z[~z.high]),("high",z[z.high])]:
                per=[]
                for diet,h in sub.groupby("diet"):
                    y,w=ipcw(h.days.to_numpy(),h.event.to_numpy(dtype=bool))
                    if w.sum()>0: per.append([w@y/w.sum(),h.X2.mean(),h.extended.mean()])
                obs,base,ext=np.mean(per,axis=0) if len(per)==5 else (np.nan,)*3
                rows.append(dict(protocol=kind,source=a,target=b,sample=sample,group=label,
                       n=len(sub),diets=len(per),events=(sub.event&(sub.days<=60)).sum(),obs=obs,
                       residual=obs-ext,baseline=obs-base,paired=base-ext))
    result=pd.DataFrame(rows).set_index(["protocol","source","target","sample","group"])
    return result,pred


def main():
    d=panels(); arrays=prepare(d);clusters=sorted(d.Cohort.unique());k=len(clusters)
    target,pred=analysis(arrays,clusters)
    pred.to_csv(OUT/"held_predictions.csv.gz",index=False)
    def gaps(tab):
        z=tab.loc["fixed","600",:,"all",:].residual.unstack()
        slope=z.high-z.low
        return np.array([slope.loc["600"],slope.loc["750"],slope.loc["750"]-slope.loc["600"]])
    fields=["residual","baseline","paired"];rep=[];dif=[]
    for held in clusters:
        part,_=analysis(arrays,clusters,held)
        rep.append(part.reindex(target.index)[fields].to_numpy())
        dif.append(gaps(part))
    factor=student.ppf(.975,k-1)*(k-1)/np.sqrt(k)
    radius=np.std(rep,axis=0,ddof=1)*factor
    for j,col in enumerate(fields):
        target[col+"_lo"]=target[col]-radius[:,j]
        target[col+"_hi"]=target[col]+radius[:,j]
    target.to_csv(OUT/"visit_results.csv")
    delta=gaps(target);r=np.std(dif,axis=0,ddof=1)*factor
    pd.DataFrame(dict(comparison=["600 to 600","600 to 750","change in gap"],gap=delta,
                      lower=delta-r,upper=delta+r)).to_csv(OUT/"calibration_gap.csv",index=False)
    print(target.reset_index().query("sample=='all' and (group=='all' or protocol=='fixed')")[
          ["protocol","source","target","group","n","events","baseline","residual","residual_lo","residual_hi","paired_lo","paired_hi"]].round(4).to_string(index=False))


if __name__=="__main__":main()
