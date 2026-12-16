from scipy.stats import rankdata
from data import np,pd,OUT,save


def corr(a,b):
    a=rankdata(a,axis=1);b=rankdata(b,axis=1)
    a-=a.mean(axis=1,keepdims=True);b-=b.mean(axis=1,keepdims=True)
    return (a*b).sum(axis=1)/np.sqrt((a*a).sum(axis=1)*(b*b).sum(axis=1))


def run():
    props=pd.read_csv(OUT/"properties.csv")
    maps=pd.read_csv(OUT/"map.csv");maps=maps[(maps.model=="panel")&(maps.quantity=="alpha")]
    panel=props.merge(maps[["species","marker","estimate","lo","hi"]],on=["species","marker"])
    arrays=np.load(OUT/"joint_draws.npz")
    proxies=np.load(OUT/"property_draws.npz")
    rows=[];predict=[]
    for spec,group in panel.groupby("species"):
        for prop in (["cross_R2","strict_R2","repeat_r"] if spec=="mouse" else ["cross_R2","strict_R2","prognostic_persistence","cause_similarity"]):
            names=group.marker.to_list()
            A=np.column_stack([arrays[spec+"_"+m] for m in names])
            if prop=="prognostic_persistence":X=np.column_stack([arrays["persistence_"+m] for m in names])
            elif prop=="cause_similarity":X=np.column_stack([arrays["cause_similarity_"+m] for m in names])
            else:X=np.column_stack([proxies[f"{spec}_{m}_{prop}"] for m in names])
            for subset in ("positive","supported"):
                use=np.isfinite(A[0])&np.isfinite(X[0])
                if subset=="supported":
                    use&=np.isfinite(group.lo.to_numpy())
                    if prop=="prognostic_persistence":use&=np.isfinite(X).mean(axis=0)>=.975
                x=X[:,use];a=A[:,use];n=use.sum()
                if n<3:
                    rows.append(dict(species=spec,property=prop,subset=subset,markers=n));continue
                good=np.isfinite(a).all(axis=1)&np.isfinite(x).all(axis=1)
                rho=corr(x[good],a[good]);valid=good[1:].mean()
                interval=np.quantile(rho[1:],[.025,.975]) if valid>=.8 else (np.nan,np.nan)
                residuals=[];null=[];omit=[]
                for i,m in enumerate(np.array(names)[use]):
                    tr=np.arange(n)!=i
                    xx=x[0,tr];yy=a[0,tr]
                    b=np.polyfit(xx,yy,1)
                    pred=np.polyval(b,x[0,i]);naive=yy.mean()
                    residuals.append(abs(pred-a[0,i]));null.append(abs(naive-a[0,i]))
                    omit.append(corr(xx[None,:],yy[None,:])[0])
                    predict.append(dict(species=spec,property=prop,subset=subset,marker=m,alpha=a[0,i],pred=pred,baseline=naive))
                rows.append(dict(species=spec,property=prop,subset=subset,markers=n,rho=rho[0],lo=interval[0],hi=interval[1],
                      valid=valid,omit_low=min(omit),omit_high=max(omit),MAE=np.mean(residuals),baseline_MAE=np.mean(null)))
        # Two-predictor model, evaluated only on a marker omitted from the regression.
        joint=group.copy()
        if spec=="human":
            joint["persistent"]=[arrays["persistence_"+m][0] for m in joint.marker]
        else:joint["persistent"]=joint.repeat_r
        joint=joint.dropna(subset=["estimate","persistent"])
        design=np.column_stack([np.ones(len(joint)),joint.cross_R2,joint.persistent])
        errors=[];null=[]
        for i,r in enumerate(joint.itertuples()):
            other=np.arange(len(joint))!=i
            c=np.linalg.lstsq(design[other],joint.estimate.to_numpy()[other],rcond=None)[0]
            v=design[i]@c;zero=joint.estimate.to_numpy()[other].mean()
            errors.append(abs(v-r.estimate));null.append(abs(zero-r.estimate))
            predict.append(dict(species=spec,property="joint",subset="positive",marker=r.marker,alpha=r.estimate,pred=v,baseline=zero))
        rows.append(dict(species=spec,property="joint",subset="positive",markers=len(joint),MAE=np.mean(errors),baseline_MAE=np.mean(null)))
    save("associations",rows);save("held_marker",predict)


if __name__=="__main__":run()
