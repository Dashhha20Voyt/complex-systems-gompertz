"""Exploratory transport of the single thermal mechanism; no lifespan calibration."""
from pathlib import Path
import requests
import numpy as np
import pandas as pd
from PIL import Image
from scipy.special import ndtr
from scipy.stats import spearmanr

OUT=Path(__file__).resolve().parent
ROOT="https://media.springernature.com/full/springer-static/image/art%3A10.1038%2Fs41437-025-00797-3/MediaObjects/"
FIG=ROOT+"41437_2025_797_Fig3_HTML.png"
SUP="https://static-content.springer.com/esm/art%3A10.1038%2Fs41437-025-00797-3/MediaObjects/41437_2025_797_MOESM2_ESM.xlsx"

def source(name,url):
    p=OUT/"raw"/name
    if not p.exists():
        r=requests.get(url,timeout=40)
        r.raise_for_status()
        p.write_bytes(r.content)
    return p

def read_curve(im,diet,day):
    # Fig 3 publisher PNG. Tick centres x 138/915.5 for 0/60 days;
    # y 326.5/13 for survival 0/1. Sample plateau just right of the day.
    x=round(138+day*(915.5-138)/60)+2
    color=(255,127,14) if diet=="control" else (255,191,80)
    for column in range(x,x+6):
        y=np.flatnonzero((im[:337,column]==color).all(axis=1))
        if 0<len(y)<=4:
            return float(np.clip((326.5-np.median(y))/(326.5-13),0,1))
    # Exact colours can be antialiased. Select pixels on the same ink-to-white
    # colour ray near this plateau; both oranges have different colour rays.
    ink=255-np.array(color)
    sample=255-im[:337,x:x+6].astype(float)
    weight=sample@ink/(ink@ink)
    err=np.linalg.norm(sample-weight[:,:,None]*ink,axis=2)
    rows=np.nonzero((weight>.45)&(err<4))[0]
    return np.clip((326.5-np.median(rows))/(326.5-13),0,1) if len(rows) else np.nan

def main():
    p=source("bak_F3b.png",FIG)
    im=np.asarray(Image.open(p).convert("RGB"))
    assert im.shape[:2]==(599,948)
    sigma,b=pd.read_csv(OUT/"coefficients.csv").set_index("sex").loc["M",["sigma","b"]]
    ratio=np.exp(b*(23-39))
    # Table 2 in the published article: raw-scale means of HKDT (minutes).
    means={"control":{7:37.11,16:22.38},"restricted":{7:29.91,16:25.40}}
    rows=[]
    for diet,ages in means.items():
        for day,m in ages.items():
            med=m*np.exp(-.5*sigma**2)*ratio
            start=read_curve(im,diet,day)
            for h in range(1,10):
                end=read_curve(im,diet,day+h)
                pred=ndtr(-np.log(h*1440/med)/sigma)
                rows.append(dict(diet=diet,landmark=day,horizon=h,median_projected_days=med/1440,
                    predicted_conditional_S=pred,observed_conditional_S=end/start,
                    read_start_S=start,read_end_S=end))
    out=pd.DataFrame(rows)
    last=out[out.horizon==9]
    assert last.observed_conditional_S.notna().all()
    out.to_csv(OUT/"second_species_curves.csv",index=False)
    print(last.round(4).to_string(index=False))
    # Independent secondary diagnostic without any extrapolation to 23 C:
    # do published line means order lifespan within each diet at day seven?
    sup=source("bak_suppl.xlsx",SUP)
    hkdt=pd.read_excel(sup,sheet_name="Table S14",header=3)
    life=pd.read_excel(sup,sheet_name="Table S12",header=3)
    results=[]
    for key in means:
        col="d07."+key
        agecol="d."+key
        x=hkdt[["line",col]].merge(life[["line",agecol]],on="line").copy()
        vals=x[[col,agecol]].apply(pd.to_numeric,errors="coerce").dropna().to_numpy()
        rng=np.random.default_rng(108)
        def rank(v):
            return spearmanr(v[:,0],v[:,1]).statistic
        samples=[rank(vals[rng.integers(len(vals),size=len(vals))]) for _ in range(1500)]
        results.append(dict(diet=key,n_lines=len(vals),spearman=rank(vals),
                            lo=np.quantile(samples,.025),hi=np.quantile(samples,.975)))
    ranks=pd.DataFrame(results)
    ranks.to_csv(OUT/"second_species_ranks.csv",index=False)
    print(ranks.round(4).to_string(index=False))

if __name__=="__main__":
    main()
