from pathlib import Path
import sys
import numpy as np
import pandas as pd
from fetch import RAW

OUT=Path(__file__).resolve().parent
sys.path.insert(0,str(OUT.parent/"rdw-mechanisms"))
from common import hazard,clustered
from mouse import mk

HUMAN=dict(RDW=(14,15.4,1),Hb=(14,12,0),MCV=(90,100,0),albumin=(4.3,3.8,0),CRP=(1,3,1),
           creatinine=(.9,1.3,1),HbA1c=(5.5,6.5,0),SBP=(120,140,0),NLR=(2,3,1),weight=(.9,.8,0))
MOUSE=dict(RDW=(14,15.4,1),Hb=(16,14,0),NLR=(.2,.4,1),platelets=(1600,1200,1),weight=(.9,.8,0),temperature=(37,36,0))
SYSTEM=dict(RDW="erythroid",Hb="erythroid",MCV="erythroid",NLR="inflammation",CRP="inflammation",
            albumin="protein",creatinine="renal",HbA1c="glycemia",SBP="vascular",weight="mass",
            platelets="platelet",temperature="temperature")


def save(name,d):pd.DataFrame(d).to_csv(OUT/(name+".csv"),index=False,float_format="%.10g")


def human():
    pp=hazard.people();parts=[]
    for year,suf in zip([2005,2007,2009],"DEF"):
        d=pp[pp.cycle==year].copy()
        def src(name,old=False):
            return pd.read_sas((hazard.RAW if old else RAW)/f"{name}_{suf}.xpt",format="xport").set_index("SEQN")
        for name,cols in [("CBC",["LBXHGB","LBXMCVSI","LBDNENO","LBDLYMNO"]),("BIOPRO",["LBXSAL","LBXSCR"]),
            ("GHB",["LBXGH"]),("CRP",["LBXCRP"]),("DIQ",["DIQ010"]),
            ("MCQ",["MCQ160B","MCQ160C","MCQ160D","MCQ160E","MCQ160F","MCQ160G","MCQ220"])]:
            d=d.join(src(name,name=="CBC")[cols],on="SEQN",validate="one_to_one")
        bp=src("BPX").filter(regex="^BPXSY[1-4]$")
        d=d.join(bp.where((bp>=50)&(bp<=300)).mean(axis=1).rename("SBP"),on="SEQN")
        def diag(cols):
            return d[cols].isin([1]).any(axis=1).astype(float).where(d[cols].isin([1]).any(axis=1)|d[cols].isin([2]).all(axis=1))
        groups=[diag(["MCQ160B"]),diag(["MCQ160C","MCQ160D","MCQ160E"]),diag(["MCQ160F"]),diag(["MCQ160G"]),
                diag(["MCQ220"]),d.DIQ010.map({1:1,2:0,3:0})]
        d["dx"]=pd.concat(groups,axis=1).sum(axis=1,min_count=6)
        d=d.assign(id=d.SEQN,entry=d.RIDAGEYR,sex=d.RIAGENDR,fold=year,wt=d.WTMEC2YR,
              RDW=d.LBXRDW,Hb=d.LBXHGB,MCV=d.LBXMCVSI,albumin=d.LBXSAL,CRP=10*d.LBXCRP,
              creatinine=(.978*d.LBXSCR-.016 if year==2005 else d.LBXSCR),
              HbA1c=d.LBXGH,NLR=d.LBDNENO/d.LBDLYMNO,weight=d.ratio)
        parts.append(d)
    return pd.concat(parts,ignore_index=True)


def mouse():
    d=pd.read_csv(hazard.OLD/"mouse_predictions_post_cbc.csv");wide=mk.source()
    panels={"Hb":"Hgb","NLR":"NLR","platelets":"NumPlt","RDW":"RDWcv","temperature":"Temperature"}
    for marker,trait in panels.items():
        v=mk.visits(wide,"Frailty" if marker=="temperature" else "CBC",trait)
        parts=[]
        for age,g in d.groupby("landmark"):
            vv=v[v.measured<=age].drop_duplicates("MouseID",keep="last").set_index("MouseID")
            value=g.MouseID.map(vv.value)
            parts.append(pd.DataFrame({marker:np.exp(value) if marker in ("NLR","platelets","RDW") else value,
                          marker+"_day":g.MouseID.map(vv.measured)}))
        d=d.join(pd.concat(parts))
    d=d.assign(id=d.MouseID,entry=d.landmark,fold=d.Generation,wt=1.,weight=d.ratio)
    assert np.allclose(np.log(d.RDW),d.rdw) and d[list(MOUSE)].notna().all().all()
    return d


def transform(d,spec):
    out=d.copy()
    for k,(lo,hi,lg) in (HUMAN if spec=="human" else MOUSE).items():
        val=d[k].where(d[k]>0)
        out[k]=np.log(val/lo)/np.log(hi/lo) if lg else (val-lo)/(hi-lo)
    return out.replace([np.inf,-np.inf],np.nan)


if __name__=="__main__":
    for spec,fun,keys in [("mouse",mouse,MOUSE),("human",human,HUMAN)]:
        d=transform(fun(),spec)
        cols=list(keys)+(["dx"] if spec=="human" else [])
        q=d.dropna(subset=cols).copy()
        if spec=="human":
            save("human_flow",d.groupby("fold").apply(lambda g:pd.Series(dict(eligible=len(g),complete=len(g.dropna(subset=cols)),
                 crp=g.CRP.count(),diagnoses=g.dx.count()))).reset_index())
        save(spec+"_panel",q)
