from pathlib import Path
import numpy as np
import pandas as pd
from scipy.special import ndtr
from get_data import FILES,fetch

OUT=Path(__file__).resolve().parent

def train(donor):
    models={}
    coefficients=[]
    for sex,g in donor.groupby("sex"):
        temp=g.exp_temp_C.to_numpy()
        minutes=g.t_coma_h.to_numpy()*60
        x=np.column_stack([np.ones(len(g)),temp-36])
        a,b=np.linalg.lstsq(x,np.log(minutes),rcond=None)[0]
        residual=np.log(minutes)-a-b*(temp-36)
        sigma=np.sqrt((residual@residual)/(len(g)-2))
        models[sex]=(a,b,sigma,np.sort(residual),np.sort(minutes))
        coefficients.append(dict(sex=sex,n=len(g),a=a,b=b,sigma=sigma))
    return models, pd.DataFrame(coefficients)

def predict(models,f):
    out=[]
    for v in f.itertuples():
        a,b,sigma,res,pooled=models[v.sex]
        med=np.exp(a+b*(v.temp-36))
        dose=v.time/med
        z=np.log(dose)
        out.append((med,dose,ndtr(z/sigma),np.searchsorted(res,z,side="right")/len(res),
                    np.searchsorted(pooled,v.time,side="right")/len(pooled)))
    return pd.concat([f.reset_index(drop=True),pd.DataFrame(out,columns=[
        "median_coma_minutes","dose","p","empirical_p","no_temperature_p"])],axis=1)

def score(f):
    rows=[]
    for temp,g in [("all",f)]+list(f.groupby("temp")):
        for endpoint in ["coma","mortality"]:
            for model in ["p","empirical_p","no_temperature_p"]:
                err=g[model]-g[endpoint]
                rows.append(dict(temp=temp,endpoint=endpoint,model=model,ngroups=len(g),
                        predicted=g[model].mean(),observed=g[endpoint].mean(),mae=err.abs().mean(),
                        bias=err.mean(),rmse=np.sqrt((err**2).mean())))
    return pd.DataFrame(rows)

def compare_orders(g,individual):
    rows=[]
    for sex,sub in g[g.dose.between(.75,2) & g.temp.isin([34,38])].groupby("sex"):
        candidates=[(a,b) for a in sub.itertuples() for b in sub.itertuples()
                    if a.temp!=b.temp and a.dose<=b.dose]
        if not candidates:
            continue
        a,b=max(candidates,key=lambda pair:pair[0].mortality-pair[1].mortality)
        for order,v in enumerate([a,b],1):
            flies=individual[(individual.sex==sex)&(individual.temp==v.temp)&(individual.lvl==v.lvl)]
            rows.append(dict(sex=sex,pair_order=order,temp=v.temp,minutes=v.time,dose=v.dose,
                    death_proportion=v.mortality,coma_proportion=v.coma,individual_n=len(flies),
                    individual_dead=int(flies.dead.sum()),minimax_error=max(0,(a.mortality-b.mortality)/2)))
    return pd.DataFrame(rows)

def main():
    for entry in FILES:
        fetch(entry)
    raw=OUT/"raw"
    donor=pd.read_excel(raw/"Thermal_repair_ALLDATA.xlsx",sheet_name="Exp1-TDTs")
    models,coef=train(donor)
    assert len(donor)==120 and set(donor.exp_temp_C)=={34,35,37,38}
    coef.to_csv(OUT/"coefficients.csv",index=False)
    full=pd.read_csv(raw/"alltraits_summary_R3.csv")
    f=predict(models,full[full.time>0].copy())
    assert not f.duplicated(["temp","sex","time"]).any() and len(f)==98
    f["coma"]=1-f.awake
    f["mortality"]=1-f.surv
    assert f[["coma","mortality"]].apply(lambda x:x.between(0,1).all()).all()
    f.to_csv(OUT/"predictions.csv",index=False)
    result=score(f)
    result.to_csv(OUT/"scores.csv",index=False)
    indiv=pd.read_csv(raw/"all_data_long_R3.csv")
    assert indiv.id.is_unique and indiv.dead.isin([0,1]).all()
    comprows=compare_orders(f,indiv)
    comprows.to_csv(OUT/"ordered_doses.csv",index=False)
    mask=indiv.t_coma.notna() & (indiv.t_coma<=indiv.time)
    direct=[]
    for label,z in [("within_exposure",indiv[mask]),("all_recorded",indiv.dropna(subset=["t_coma"]))]:
        for temp,s in [("all",z)]+list(z.groupby("temp")):
            direct.append(dict(selection=label,temp=temp,n=len(s),alive=(s.dead==0).sum(),dead=s.dead.sum()))
    direct=pd.DataFrame(direct)
    direct.to_csv(OUT/"individual_outcomes.csv",index=False)
    # Positive-exposure published cell means are primary. Also check different
    # endpoints/coverage in the author-supplied individual-level data.
    bycell=indiv.groupby(["sex","temp","lvl"],as_index=False).agg(raw_n=("id","size"),raw_dead=("dead","mean"))
    audit=f.merge(bycell,on=["sex","temp","lvl"],how="left",validate="one_to_one")
    audit.to_csv(OUT/"cell_audit.csv",index=False)
    raw_cells=audit.dropna(subset=["raw_n"]).assign(mortality=lambda s:s.raw_dead)
    print(result[result.model.eq("p")].round(4).to_string(index=False))
    print(coef.to_string(index=False),comprows.to_string(index=False),direct.head(1).to_string(index=False),sep="\n")
    print("different exposure cells",len(f),"individual matching cells",len(raw_cells),
          "individual death MAE equal cells",(raw_cells.raw_dead-raw_cells.p).abs().mean(),
          "n missing times",indiv.t_coma.isna().sum())
    print("controls",full[full.time==0][["sex","surv"]].drop_duplicates().to_dict("records"))

if __name__=="__main__":
    main()
