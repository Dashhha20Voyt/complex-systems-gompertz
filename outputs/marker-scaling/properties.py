from data import np,pd,OUT,HUMAN,MOUSE,SYSTEM,save,clustered


def nuisance(d,spec):
    a=(d.entry.to_numpy()-(60 if spec=="human" else 675))/(15 if spec=="human" else 225)
    if spec=="human":groups=d.sex.eq(1).to_numpy()[:,None]
    else:groups=pd.get_dummies(d.Diet,drop_first=True).to_numpy(float)
    return np.column_stack([np.ones(len(d)),a,a*a,groups,a[:,None]*groups])


def fit_oof(d,spec,k,others,derivatives=False):
    base=nuisance(d,spec);x=d[others].to_numpy().clip(-5,5)
    large=np.column_stack([base,x,x*x]);w=d.wt.to_numpy()
    y=d[k].to_numpy(); pred=np.zeros(len(d));p0=pred.copy()
    influence=np.zeros((len(d),2))
    for f in d.fold.unique():
        tr=d.fold.ne(f).to_numpy()
        for j,(X,v) in enumerate([(base,p0),(large,pred)]):
            coef=np.linalg.lstsq(X[tr]*np.sqrt(w[tr,None]),y[tr]*np.sqrt(w[tr]),rcond=None)[0]
            v[~tr]=X[~tr]@coef
            if derivatives:
                err=y-X@coef
                gram=X[tr].T@(w[tr,None]*X[tr])
                slope=X[~tr].T@(w[~tr]*err[~tr])
                influence[tr,j]-=2*w[tr]*err[tr]*(X[tr]@(np.linalg.pinv(gram)@slope))
                influence[~tr,j]+=w[~tr]*err[~tr]**2
    before=np.sum(w*(y-p0)**2);r2=1-np.sum(w*(y-pred)**2)/before
    if derivatives:
        return r2,((1-r2)*influence[:,0]-influence[:,1])/before
    return r2,y-pred


def persistence(d,k):
    a=d[d.entry.eq(450)].set_index("id");b=d[d.entry.eq(900)].set_index("id")
    i=a.index.intersection(b.index)
    days=pd.Series(450.,index=i) if k=="weight" else b.loc[i,k+"_day"]-a.loc[i,k+"_day"]
    i=i[days>0]
    controls=pd.get_dummies(a.loc[i,["Diet","Generation"]],drop_first=True).to_numpy(float)
    X=np.column_stack([np.ones(len(i)),controls]);Y=np.column_stack([a.loc[i,k],b.loc[i,k]])
    res=Y-X@np.linalg.lstsq(X,Y,rcond=None)[0]
    u,v=(res/res.std(axis=0)).T;rho=np.mean(u*v)
    ifn=pd.Series((u*v-rho*(u*u+v*v)/2)/len(i),index=i)
    score=d.id.map(ifn).fillna(0.).to_numpy()*d.entry.eq(900).to_numpy()
    return rho,len(i),days.loc[i].median(),score


def main():
    rows=[];draws={}
    for spec,markers in [("human",HUMAN),("mouse",MOUSE)]:
        d=pd.read_csv(OUT/(spec+"_panel.csv"))
        if spec=="human":
            d["stratum"]=d.cycle.astype(str)+"/"+d.SDMVSTRA.astype(str);d["cluster"]=d.SDMVPSU
        else:
            c=pd.read_csv(OUT.parents[1]/"work/drido-stop-test/lifespan.csv").set_index("MouseID").HID
            d["stratum"]=d.Generation;d["cluster"]=d.id.map(c)
        for k in markers:
            others=[j for j in markers if SYSTEM[j]!=SYSTEM[k]]
            wide=["RDW","Hb","MCV","NLR","platelets","HbA1c"]
            alt=[j for j in others if not(k in wide and j in wide)]
            val,iv=fit_oof(d,spec,k,others,True)
            sens,iv2=fit_oof(d,spec,k,alt,True)
            rho,n,lag,iv3=persistence(d,k) if spec=="mouse" else (np.nan,0,np.nan,np.zeros(len(d)))
            inf,df=clustered(d,np.column_stack([iv,iv2,iv3]))
            rng=np.random.default_rng(69231)
            noise=rng.standard_normal((3500,len(inf)))*np.sqrt(df/rng.chisquare(df,size=(3500,1)))
            pt=np.array([val,sens,rho])
            sim=np.vstack([pt,pt+noise@inf])
            for j,name in enumerate(["cross_R2","strict_R2","repeat_r"]):draws[f"{spec}_{k}_{name}"]=sim[:,j]
            rows.append(dict(species=spec,marker=k,cross_R2=val,strict_R2=sens,repeat_r=rho,pairs=n,median_days=lag))
        if spec=="human":
            _,res=fit_oof(d,spec,"RDW",["albumin","CRP","creatinine","HbA1c","Hb","dx"])
            save("residual",pd.DataFrame(dict(id=d.id,residual=res)))
    save("properties",rows)
    np.savez_compressed(OUT/"property_draws.npz",**draws)


if __name__=="__main__":main()
