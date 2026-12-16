from itertools import product
from common import np,pd,hazard,save,jack,student,clustered


def absolute(d):
    b,inf,names,_,df=hazard.estimate(d,np.ones(len(d),bool),"mouse","interaction",True)
    rates={}; grads={}
    for age,r in product([450,900],[0,1]):
        v=pd.DataFrame([dict(attained=age,env=diet,fold=gen,nuisance=0.,loss=1.,blood=r)
                     for diet,gen in product(sorted(d.env.unique()),sorted(d.fold.unique()))])
        X,ns,_=hazard.design(v,np.ones(len(v),bool),"mouse","interaction");assert ns==names
        h=1000*np.exp(X@b)
        rates[age,r]=h.mean();grads[age,r]=h@X/len(v)
    out=[]
    def add(key,val,grad,log=False):
        half=student.ppf(.975,df)*np.linalg.norm(inf@grad)
        scale=np.exp if log else lambda x:x
        out.append(dict(contrast=key,estimate=scale(val),lo=scale(val-half),hi=scale(val+half)))
    changes=[]; deriv=[]
    for a in (450,900):
        for r in (0,1):
            add(f"rate_{a}_{r}",np.log(rates[a,r]),grads[a,r]/rates[a,r],True)
        delta=rates[a,1]-rates[a,0];g=grads[a,1]-grads[a,0]
        changes.append(delta);deriv.append(g);add(f"delta_{a}",delta,g)
    add("delta_old_minus_young",changes[1]-changes[0],deriv[1]-deriv[0])
    add("reference_rate_ratio",np.log(rates[900,0]/rates[450,0]),grads[900,0]/rates[900,0]-grads[450,0]/rates[450,0],True)
    lh={a:np.log(rates[a,1]/rates[a,0]) for a in (450,900)}
    dl={a:grads[a,1]/rates[a,1]-grads[a,0]/rates[a,0] for a in (450,900)}
    add("weibull_shift_2logold_minus_logyoung",2*lh[900]-lh[450],2*dl[900]-dl[450])
    logratio=np.log(lh[450]/lh[900]);dlr=dl[450]/lh[450]-dl[900]/lh[900]
    add("implied_SD_ratio_log_linear",logratio,dlr,True)
    add("implied_SD_ratio_noise_approx",logratio/2,dlr/2,True)
    return out


def scales(d):
    visits=d.drop_duplicates(["id","entry"]).copy()
    visits["raw"]=14*np.exp(np.log(1.1)*visits.blood)
    result={}
    for k in ("raw","blood"):
        for residualize in (False,True):
            x=visits[k].copy()
            if residualize:x-=visits.groupby(["entry","env"])[k].transform("mean")
            sd=x.groupby(visits.entry).std()
            unit=k+("_within_diet" if residualize else "")
            for a in (450,600,750,900):result[unit,str(a)]=sd[a]
            result[unit,"900_over_450"]=sd[900]/sd[450]
    return pd.Series(result).rename_axis(["scale","quantity"])


def normalized(d):
    visits=d.drop_duplicates(["id","entry"])
    sizes=visits.groupby("entry").blood.std()
    avg=visits.groupby("entry").blood.mean()
    out={}
    for typ,center,power in (("original",False,0),("anchored_SD",False,1),("anchored_variance",False,2),("z_score",True,1)):
        g=d.copy()
        g["blood"]=(d.blood-(d.entry.map(avg) if center else 0))/(d.entry.map(sizes)/sizes[450])**power
        b,_,names,_,_=hazard.estimate(g,np.ones(len(g),bool),"mouse","interaction",True)
        # A unit is the original log(1.1) increment at 450; for centered z use a full young SD.
        unit=sizes[450] if center else 1.
        out[typ]=b[names.index("mod_blood")]*unit
    return pd.Series(out).rename_axis("model")


def histories():
    from mouse import mk
    d=pd.read_csv(hazard.OLD/"mouse_predictions_post_cbc.csv")
    old=d[d.landmark==900].merge(d[d.landmark==450][["MouseID","rdw"]].rename(columns={"rdw":"first"}),on="MouseID")
    points=mk.visits(mk.source(),"CBC","RDWcv").sort_values("measured")
    for day,label in [(450,"first"),(900,"rdw")]:
        visit=points[points.measured<=day].drop_duplicates("MouseID",keep="last").set_index("MouseID")
        old[label+"_day"]=old.MouseID.map(visit.measured)
        assert np.allclose(old[label],old.MouseID.map(visit.value))
    old=old[old.rdw_day>old.first_day].copy()
    old["history"]=np.select([(np.exp(old["first"])>=15.4)&(np.exp(old.rdw)>=15.4),np.exp(old.rdw)>=15.4,
                     np.exp(old["first"])>=15.4],["persistent","new","resolved"],default="neither")
    d=hazard.exposure("mouse",mouse_data=old,mouse_cap=150,fixed_mid=True)
    d=d.merge(old[["MouseID","history"]].rename(columns={"MouseID":"id"}),on="id",validate="many_to_one")
    out=[];summary=d.groupby("history").agg(mice=("id","nunique"),events=("event","sum"),exposure_days=("duration","sum")).reset_index()
    for adjust in (False,True):
        X=np.column_stack([np.ones(len(d)),pd.get_dummies(d.env,drop_first=True),d.loss,d.nuisance,
                           (d.attained-900)/150,*[d.history==s for s in ("resolved","new","persistent")]])
        if adjust:X=np.column_stack([X,d.blood])
        b,inv,mu=hazard.poisson(X,np.ones(len(d)),d.event.to_numpy(),d.duration.to_numpy())
        inf,df=clustered(d,(X*(d.event.to_numpy()-mu)[:,None])@inv)
        for k,c in [("new_vs_neither",[0,1,0]),("persistent_vs_neither",[0,0,1]),("persistent_vs_new",[0,-1,1])]:
            r=np.zeros(len(b));start=len(b)-3-int(adjust);r[start:start+3]=c
            half=student.ppf(.975,df)*np.linalg.norm(inf@r)
            out.append(dict(current_RDW_adjusted=adjust,contrast=k,HR=np.exp(r@b),lo=np.exp(r@b-half),hi=np.exp(r@b+half)))
    return summary,out


def main():
    d=hazard.exposure("mouse")
    save("absolute_contrasts",absolute(d))
    folds=sorted(d.fold.unique())
    save("scale_summary",jack(scales(d),[scales(d[d.fold!=f]) for f in folds]).reset_index())
    save("scaled_HR_ratios",np.exp(jack(normalized(d),[normalized(d[d.fold!=f].reset_index(drop=True)) for f in folds])).reset_index())
    s,h=histories();save("history_counts",s);save("history_HR",h)


if __name__=="__main__":main()
