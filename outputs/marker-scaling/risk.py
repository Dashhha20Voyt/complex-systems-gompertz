from itertools import product
from data import np,pd,OUT,HUMAN,MOUSE,hazard,clustered,save

SYSTEMIC=["albumin","CRP","creatinine","HbA1c","Hb","dx"]
DRAWS=3500


def exposure(spec):
    p=pd.read_csv(OUT/(spec+"_panel.csv"))
    if spec=="human":
        p=p.merge(pd.read_csv(OUT/"residual.csv"),on="id",validate="one_to_one")
        base=hazard.exposure("human",120,fixed_mid=True)
        keep=[*HUMAN,"dx","residual","cause"]
    else:
        base=hazard.exposure("mouse",fixed_mid=True)
        keep=list(MOUSE)
    d=base.merge(p[["id","entry",*keep]],on=["id","entry"],validate="many_to_one")
    d["band"]=np.select([d.attained-d.entry<2,d.attained-d.entry<5],[0,1],default=2) if spec=="human" else 0
    return d.reset_index(drop=True)


def grid(d,spec,age,x,k):
    rows=[]
    for env in sorted(d.env.unique()):
        group=sorted(d.fold.unique()) if spec=="mouse" else [env]
        for fold,sex in product(group,[0,1] if spec=="human" else [0]):
            rows.append(dict(env=env,fold=fold,attained=age,nuisance=sex,band=0))
    g=pd.DataFrame(rows)
    for key in SYSTEMIC:g[key]=0.
    g[k]=x
    return g


def matrix(d,spec,k,adjust=False,lag=False,bend=False,quadratic=False):
    a=(d.attained.to_numpy()-(450 if spec=="mouse" else 50))/(450 if spec=="mouse" else 25)
    x=d[k].to_numpy().clip(-5,5)
    env=pd.get_dummies(d.env,drop_first=True).to_numpy(float)
    C=[np.ones(len(d)),a,a*a,env,env*a[:,None]]
    if spec=="human":
        male=d.nuisance.to_numpy()
        C.extend([male,male*a,(d.band==1).to_numpy(),(d.band==2).to_numpy()])
    else:C.append(pd.get_dummies(d.fold,drop_first=True).to_numpy(float))
    if quadratic:C.extend([x,x*x,a*x])
    else:C.extend([x,np.minimum(x,0),np.maximum(x-1,0),a*x])
    if lag:C.extend([(d.band==1)*x,(d.band==2)*x])
    if bend:C.extend([np.maximum(a-.5,0),np.maximum(a-.5,0)*x])
    if adjust:
        s=d[SYSTEMIC].to_numpy().clip(-5,5)
        C.extend([s,s*s,a[:,None]*s])
    return np.column_stack(C)


def residual_stage_influence(d,X,b,inv,w,y,mean):
    from properties import nuisance
    p=pd.read_csv(OUT/"human_panel.csv")
    keys=d.drop_duplicates("id").set_index("id")
    p=p[p.id.isin(keys.index)].copy().reset_index(drop=True)
    p["stratum"]=p.id.map(keys.stratum);p["cluster"]=p.id.map(keys.cluster)
    s=p[SYSTEMIC].to_numpy().clip(-5,5)
    A=np.column_stack([nuisance(p,"human"),s,s*s])
    index=pd.Series(np.arange(len(p)),index=p.id)
    i=d.id.map(index).to_numpy()
    # Differentiate the hazard score with respect to the out-of-cycle residual.
    h=1.e-5
    xp=matrix(d.assign(residual=d.residual+h),"human","residual")
    xm=matrix(d.assign(residual=d.residual-h),"human","residual")
    derivative=(xp-xm)/(2*h)
    u=w[:,None]*(derivative*(y-mean)[:,None]-X*(mean*(derivative@b))[:,None])
    influence=np.zeros((len(p),len(b)))
    for fold in p.fold.unique():
        tr=p.fold.ne(fold).to_numpy(); te=~tr[i]
        a=A[tr];weight=p.wt.to_numpy()[tr]
        gram=a.T@(weight[:,None]*a)
        c=np.linalg.lstsq(a*np.sqrt(weight[:,None]),p.RDW.to_numpy()[tr]*np.sqrt(weight),rcond=None)[0]
        err=p.RDW.to_numpy()[tr]-a@c
        ic=(weight*err)[:,None]*a@np.linalg.pinv(gram)
        influence[tr]-=ic@(A[i[te]].T@u[te])@inv
    return clustered(p,influence)[0]


def fit(d,X,y=None,residual_stage=False):
    w=d.wt.to_numpy()/d.wt.mean();y=d.event.to_numpy() if y is None else y
    b,inv,mean=hazard.poisson(X,w,y,d.duration.to_numpy())
    inf,df=clustered(d,(X*(w*(y-mean))[:,None])@inv)
    if residual_stage:inf+=residual_stage_influence(d,X,b,inv,w,y,mean)
    # Common perturbations align PSU/cage contributions across fits on the same people.
    rng=np.random.default_rng(69231)
    noise=rng.standard_normal((DRAWS,len(inf)))*np.sqrt(df/rng.chisquare(df,size=(DRAWS,1)))
    return np.vstack([b,b+noise@inf])


def rate(B,X):return np.exp(B@X.T).mean(axis=1)


def contrast(r):
    base=r[:,0,:];change=r[:,1,:]-base
    hy=r[0,1,:]/r[0,0,:];ho=r[-1,1,:]/r[-1,0,:]
    ratio=base[-1]/base[0]
    with np.errstate(divide="ignore",invalid="ignore"):
        alpha=np.where((change[0]>0)&(change[-1]>0)&(ratio>1),np.log(change[-1]/change[0])/np.log(ratio),np.nan)
        interp=change[0]*(base[1]/base[0])**alpha
    return dict(alpha=alpha,HR_young=hy,HR_old=ho,HR_ratio=ho/hy,base_ratio=ratio,base_young=base[0],
           base_old=base[-1],delta_young=change[0],delta_old=change[-1],delta_mid=change[1],mid_minus_power=change[1]-interp)


def summarize(v):
    usable=np.isfinite(v[1:]);valid=usable.mean()
    lo,hi=np.quantile(v[1:][usable],[.025,.975]) if valid>=.975 else (np.nan,np.nan)
    return dict(estimate=v[0],lo=lo,hi=hi,valid=valid)


def add_rows(rows,results,spec,k,model):
    for name,val in results.items():
        rows.append(dict(species=spec,marker=k,model=model,quantity=name,**summarize(val)))


def legacy(spec):
    d=hazard.exposure(spec,120,fixed_mid=(spec=="human"));one=np.ones(len(d),bool)
    X,names,_=hazard.design(d,one,spec,"interaction")
    B=fit(d,X);ages=[450,675,900] if spec=="mouse" else [50,62.5,75]
    rr=[]
    for a in ages:
        by=[]
        for r in (0,1):
            g=grid(d,spec,a,r,"RDW");g["loss"]=1.;g["blood"]=r
            xx,labels,_=hazard.design(g,np.ones(len(g),bool),spec,"interaction");assert labels==names
            by.append(rate(B,xx)*1000)
        rr.append(by)
    return contrast(np.asarray(rr))


def main():
    rows=[];pr=[];causes=[];breadth=[];flows=[];draws={}
    for spec,keys in [("mouse",MOUSE),("human",HUMAN)]:
        d=exposure(spec); ages=[450,675,900] if spec=="mouse" else [50,62.5,75]
        flows.append(dict(species=spec,individuals=d.id.nunique(),records=len(d),events=d.event.sum(),time=d.duration.sum()))
        add_rows(rows,legacy(spec),spec,"RDW","original")
        for k in keys:
            configs=[("panel",k,False,False),("quadratic_marker",k,False,False)]
            if k=="RDW":
                configs.append(("flexible_age",k,False,True))
                if spec=="human":configs.extend([("adjusted",k,True,False),("residual","residual",False,False)])
            for label,m,adjust,bend in configs:
                quad=label=="quadratic_marker"
                X=matrix(d,spec,m,adjust,bend=bend,quadratic=quad)
                B=fit(d,X,residual_stage=(label=="residual"))
                rates=np.array([[rate(B,matrix(grid(d,spec,a,x,m),spec,m,adjust,bend=bend,quadratic=quad))*1000 for x in (0,1)] for a in ages])
                rr=contrast(rates);add_rows(rows,rr,spec,k,label)
                if label=="panel":
                    draws[spec+"_"+k]=rr["alpha"]
                    base=rr
                if label in ("adjusted","residual"):
                    add_rows(rows,{z:rr[z]-base[z] for z in ("alpha","HR_ratio")},spec,k,label+"_minus_panel")
            if spec=="mouse":continue
            X=matrix(d,spec,k,lag=True);B=fit(d,X)
            hrs=[]
            for j in (0,2):
                grids=[grid(d,spec,65,x,k).assign(band=j) for x in (0,1)]
                v=matrix(grids[1],spec,k,lag=True)-matrix(grids[0],spec,k,lag=True)
                hrs.append(B@v[0])
            with np.errstate(divide="ignore",invalid="ignore"):
                remain=np.where(hrs[0]>0,hrs[1]/hrs[0],np.nan)
            for name,val in dict(HR_0_2=np.exp(hrs[0]),HR_5_10=np.exp(hrs[1]),late_over_early_logHR=remain).items():
                pr.append(dict(marker=k,quantity=name,**summarize(val)))
            draws["persistence_"+k]=remain
            # Evaluate cause-specific contrast at age 65. All events stop exposure.
            X=matrix(d,spec,k)
            v=matrix(grid(d,spec,65,1,k),spec,k)-matrix(grid(d,spec,65,0,k),spec,k)
            log_hr={}
            for group,codes in [("heart",[1]),("cancer",[2]),("respiratory",[3,8]),("renal",[9]),("other",[4,5,6,7,10])]:
                y=(d.event.eq(1)&d.cause.isin(codes)).to_numpy(float)
                if y.sum()<30:
                    causes.append(dict(marker=k,cause=group,events=y.sum()));continue
                bc=fit(d,X,y)
                log_hr[group]=bc@v[0]
                causes.append(dict(marker=k,cause=group,events=y.sum(),**summarize(np.exp(log_hr[group]))))
            sd=np.std(list(log_hr.values()),axis=0,ddof=1)
            draws["cause_similarity_"+k]=-sd
            for name,est in dict(SD_log_HR=sd,heart_over_cancer=np.exp(log_hr["heart"]-log_hr["cancer"])).items():
                breadth.append(dict(marker=k,quantity=name,**summarize(est)))
    save("map",rows);save("human_signal",pr);save("cause_spread",causes);save("cause_breadth",breadth);save("flow",flows)
    np.savez_compressed(OUT/"joint_draws.npz",**draws)


if __name__=="__main__":main()
