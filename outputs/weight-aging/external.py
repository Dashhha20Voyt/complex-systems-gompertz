"""Frozen DRiDO models on Cansell et al., using actual calendar dates."""
import hashlib
from urllib.request import urlopen

import numpy as np
import pandas as pd
from scipy.special import expit
from scipy.stats import beta

from analyze import AGES, OUT, auc, features, fit, landmarks, save, source_tables, targets

COMMIT = "4a53d3e3c462420d7a7299a54a0b7315e982e796"
HASHES = {"AKRJ_F":"c13b1c943bc9301b7ecf13dac7020f77e28c5267ca65e62762fe22c3300ae1d1",
          "C57_F":"7ebdd4e40234dc439aab0195f7b9e00c18d9f7e90cf9e5b4a4485920aa01c855"}


def external_tables(strain):
    root = OUT.parent.parent/"work/weight-aging"
    root.mkdir(exist_ok=True,parents=True)
    name = strain+"_data.csv"
    path = root/name
    if not path.exists():
        url=f"https://raw.githubusercontent.com/MichaelRera/BMCBiol_SmurfMice/{COMMIT}/mouse_smurf_graphs/{name}"
        with urlopen(url,timeout=60) as response:
            data=response.read()
        assert hashlib.sha256(data).hexdigest()==HASHES[strain]
        path.write_bytes(data)
    assert hashlib.sha256(path.read_bytes()).hexdigest()==HASHES[strain]
    d=pd.read_csv(path,parse_dates=["DOB","DOD","date_expe"])
    d["SurvDays"]=(d.DOD-d.DOB).dt.days
    d["age"]=(d.date_expe-d.DOB).dt.days
    assert d.age.eq(d.AGE).all() and d.SurvDays.notna().all()
    d["MouseID"]=strain+"_"+d.mice.astype(str)
    info=d[["MouseID","SurvDays"]].drop_duplicates().assign(Generation=strain,Diet="AL",
                                                             Died=True,COE="recorded")
    info=info.join(d.groupby("MouseID").age.min().rename("entry"),on="MouseID")
    assert info.MouseID.is_unique
    weights=d[["MouseID","age","BW"]].rename(columns={"BW":"weight"}).dropna()
    assert weights.weight.gt(0).all() and not weights.duplicated(["MouseID","age"]).any()
    return weights,info


def external_study(strain):
    weights,info=external_tables(strain)
    pts=landmarks(weights,info)
    # A previous peak starting only in old age is not comparable to the source measurement.
    pts=pts[pts.history_starts<=210].copy()
    flow=[dict(strain=strain,landmark=a,under_observation=((info.entry<=a)&(info.SurvDays>a)).sum(),
               comparable=(pts.landmark==a).sum(),raw_mice=len(info)) for a in AGES]
    return pts,flow


def main():
    weights,info=source_tables()
    development=landmarks(weights,info)
    frames=[]; rows=[]
    for strain in HASHES:
        ext,flow=external_study(strain)
        if len(ext):
            frames.append(ext)
        rows.extend(flow)
    save("external_coverage",pd.DataFrame(rows))
    ext=pd.concat(frames,ignore_index=True)
    merged=pd.concat([development,ext],ignore_index=True)
    train=np.arange(len(merged))<len(development)
    vals=[]; scores=[]
    for h in (30,60,180):
        y,w=targets(development,h)
        test=ext[["MouseID","landmark","days","ratio","rate","Generation"]].copy()
        test["observed"]=test.days.le(h).astype(float)
        test["horizon"]=h
        for model in ["controls","absolute_diet","ratio","dynamic","dynamic_age"]:
            X=features(merged,train,model)
            b=fit(X[train],y,w,.1)
            p=expit(b[0]+X[~train]@b[1:])
            test["p_"+model]=p
        vals.append(test)
        for (strain,age),g in test.groupby(["Generation","landmark"]):
            n=len(g); k=int(g.observed.sum())
            for model in ["controls","absolute_diet","ratio","dynamic","dynamic_age"]:
                p=g["p_"+model].to_numpy()
                yy=g.observed.to_numpy()
                scores.append(dict(strain=strain, age=age,horizon=h,model=model,n=n,events=k,
                    observed=k/n, observed_lo=beta.ppf(.025,k,n-k+1) if k else 0,
                    observed_hi=beta.ppf(.975,k+1,n-k) if k<n else 1, pred=p.mean(),
                    auc=auc(yy,np.ones(n),p),brier=np.mean((yy-p)**2)))
    save("external_predictions",pd.concat(vals,ignore_index=True))
    save("external_scores",pd.DataFrame(scores))


if __name__=="__main__":
    main()
