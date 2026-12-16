"""Transfer a paired depletion time without using endpoints from the target species."""
from pathlib import Path
import numpy as np
import pandas as pd

OUT = Path(__file__).resolve().parent
RAW = OUT.parents[1] / "work" / "paired-depletion-20261216"
PSI50 = {"Abies nordmanniana":-3.65, "Arbutus unedo":-8.23,
         "Buxus sempervirens":-8.00, "Cedrus atlantica":-5.14,
         "Cupressus macrocarpa":-6.73, "Ilex aquifolium":-6.60,
         "Juniperus thurifera":-9.29, "Pinus halepensis":-5.03,
         "Pinus pinaster":-3.70, "Pinus sylvestris":-3.19,
         "Quercus ilex":-7.13, "Tetraclinis articulata":-13.13}


def remaining(reserve, speed):
    reserve,speed=np.broadcast_arrays(np.asarray(reserve,float),np.asarray(speed,float))
    result=np.full(reserve.shape,np.inf)
    np.divide(reserve,speed,where=(speed>0)&(reserve>0),out=result)
    result[reserve<=0]=0
    return result


def curve(times, horizons):
    return (np.asarray(times)[:,None] > np.asarray(horizons)).mean(axis=0)


def quantiles(x):
    return np.quantile(x,[.25,.5,.75],method="inverted_cdf")


def bees():
    frames=[]
    for sp in ["pallida","caesalpiniae"]:
        df=pd.read_excel(next(RAW.glob(f"2022_C_{sp}*xlsx")))
        g=df[df.iloc[:,1].eq("f")].copy()
        m0=g.iloc[:,4]
        m1=(g["1030_bee_mass (g)"] if sp=="pallida" else g["1130_mass (g)"]-g["empty_tube (g)"])
        frames.append(pd.DataFrame(dict(sp=sp,id=g.ID,initial=m0,hour1=m1,
                      final=g["bee_final_wet (g)"],death=g["time_to_death (h)"])))
    raw=pd.concat(frames,ignore_index=True)
    assert not raw.isna().any().any() and not raw.duplicated(["sp","id"]).any()
    assert (raw.death>1).all() and (raw.initial>=raw.final).all()
    hs=[2,4,6,8]
    def forecast(g,other):
        frac=np.median(other.final/other.initial)
        speed=g.initial-g.hour1
        R=g.hour1-frac*g.initial
        return frac,R,speed,remaining(R,speed)
    rng=np.random.default_rng(20261216)
    rows=[]; individuals=[]; summaries=[]
    for sp,g in raw.groupby("sp"):
        other=raw.loc[raw.sp!=sp]
        frac,R,v,t=forecast(g,other)
        # Endpoints removed from target inputs: no forecast may change.
        np.testing.assert_array_equal(t,forecast(g.drop(columns=["death","final"]),other)[3])
        a=curve(g.death-1,hs); b=curve(other.death-1,hs); p=curve(t,hs)
        pooled=curve(remaining(R,np.median(v)),hs)
        se=[]
        for _ in range(2000):
            cg=g.iloc[rng.integers(len(g),size=len(g))]
            co=other.iloc[rng.integers(len(other),size=len(other))]
            t_boot=forecast(cg,co)[3]
            true=curve(cg.death-1,hs)
            se.append(np.abs(curve(t_boot,hs)-true).mean()-np.abs(curve(co.death-1,hs)-true).mean())
        low,high=np.quantile(se,[.025,.975])
        summaries.append(dict(sp=sp,n=len(g),donor_n=len(other),critical_mass_fraction=frac,
              mae=np.abs(a-p).mean(),mae_reference=np.abs(a-b).mean(),
              mae_median_speed=np.abs(a-pooled).mean(),difference_boot_low=low,difference_boot_high=high,
              positive_speed=(v>0).sum(),**{f"{typ}_q{k}":val for typ,x in
              [("pred",t),("obs",g.death-1)] for k,val in zip([25,50,75],quantiles(x))}))
        rows.extend(dict(sp=sp,hours=h,pred=pi,observed=ai,reference=bi)
                    for h,pi,ai,bi in zip(hs,p,a,b))
        individuals.append(g.assign(reserve=R,rate=v,pred_remaining=t,obs_remaining=g.death-1))
    pd.concat(individuals).to_csv(OUT/"bee_individuals.csv",index=False)
    pd.DataFrame(summaries).to_csv(OUT/"bee_summary.csv",index=False)
    pd.DataFrame(rows).to_csv(OUT/"bee_curves.csv",index=False)
    print(pd.DataFrame(summaries).round(3).to_string(index=False))


def read_plants(name):
    return pd.read_csv(RAW/f"trueba_{name}.csv",sep=";",encoding="utf-8-sig")


def plants():
    death,psi,nsc=[read_plants(x) for x in ["mort","psi","nsc"]]
    print("Starch:",nsc["Code.Pot"].nunique(),"pots; max sampling dates",
          nsc.groupby("Code.Pot").Date.nunique().max())
    assert death["Code.Pot"].is_unique and death.Status.eq(1).all()
    death=death.rename(columns={"Time to Death":"death","Code.Pot":"id"})
    assert set(death.Species)==set(PSI50)
    # Each retained plant supplied a known living state at the landmark.
    alive=death[death.death>42]
    p=psi.rename(columns={"Code.Pot":"id","Midday_WP_Mpa":"psi"}).copy()
    p["day"]=(pd.to_datetime(p.Date,dayfirst=True)-pd.Timestamp("2016-04-28")).dt.days
    p=p[p.day.between(0,42)&p.psi.notna()].merge(
        alive[["Species","Treatment","id"]],on=["Species","Treatment","id"],validate="many_to_one")
    assert not p.duplicated(["id","day"]).any()
    pairs=[]
    for (sp,e,i),group in p.groupby(["Species","Treatment","id"]):
        g=group.sort_values("day")
        first,last=g.iloc[0],g.iloc[-1]
        gap=last.day-first.day
        if gap<7: continue
        v=(first.psi-last.psi)/gap
        R=last.psi-(42-last.day)*v-PSI50[sp]
        pairs.append(dict(Species=sp,Treatment=e,id=i,early_day=first.day,last_day=last.day,
                          early_psi=first.psi,last_psi=last.psi,p50=PSI50[sp],reserve=R,rate=v,
                          pred_remaining=float(remaining(R,v))))
    pairs=pd.DataFrame(pairs); pairs.to_csv(OUT/"plant_pairs.csv",index=False)
    counts=alive.groupby(["Species","Treatment"]).size().rename("alive").to_frame()
    counts["pairs"]=pairs.groupby(["Species","Treatment"]).size()
    counts=counts.fillna(0).astype(int);counts["independent"]=counts.alive-counts.pairs
    counts.to_csv(OUT/"plant_coverage.csv")
    hs=[30,60,90]
    rows=[]; sums=[]
    for (sp,e),n in counts.iterrows():
        if n.pairs<3 or n.independent<5:continue
        ref=[curve(g.death-42,hs) for _,g in alive[(alive.Treatment==e)&(alive.Species!=sp)].groupby("Species")]
        g=pairs[(pairs.Species==sp)&(pairs.Treatment==e)]
        h=alive[(alive.Species==sp)&(alive.Treatment==e)&~alive.id.isin(g.id)]
        t=g.pred_remaining
        a=curve(h.death-42,hs); b=np.mean(ref,axis=0); pred=curve(t,hs)
        rows.extend(dict(sp=sp,environment=e,days=k,pred=x,observed=y,reference=z)
                    for k,x,y,z in zip(hs,pred,a,b))
        sums.append(dict(sp=sp,environment=e,npair=len(g),ntest=len(h),
                nonpositive_rate=int((g.rate<=0).sum()),mae=abs(pred-a).mean(),
                mae_reference=abs(b-a).mean(),**{f"{typ}_q{k}":val for typ,x in
                [("pred",t),("obs",h.death-42)] for k,val in zip([25,50,75],quantiles(x))}))
    pd.DataFrame(rows).to_csv(OUT/"plant_curves.csv",index=False)
    pd.DataFrame(sums).to_csv(OUT/"plant_summary.csv",index=False)
    print("Individual pairs:",len(pairs),"; tested cells:",len(sums))
    print(pd.DataFrame(sums).round(3).to_string(index=False))


if __name__=="__main__":
    bees()
    plants()
