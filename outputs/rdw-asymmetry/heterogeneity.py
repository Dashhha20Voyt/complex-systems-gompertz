from scipy.stats import chi2,ncx2,spearmanr,f as fdist
from scipy.optimize import brentq,minimize_scalar
from shared import np,pd,OLD,risk,fit,avg,save
from data import HUMAN,MOUSE


def extract(d,spec,k,quadratic):
    def design(g):return risk.matrix(g,spec,k,quadratic=quadratic)
    b,U,design_df=fit(d,design(d));ages=(50,75) if spec=="human" else (450,900)
    rates=[];ders=[]
    for age in ages:
        for x in (0,1):
            v,j=avg(b,U,design(risk.grid(d,spec,age,x,k)))
            rates.append(v*1000);ders.append(j*1000)
    y,y1,o,o1=rates;g,gy,g2,go=ders
    z=np.log(o/y);dz=g2/o-g/y
    a=y1-y;c=o1-o;da=gy-g;dc=go-g2
    alpha=np.log(c/a)/z if min(c,a)>0 else np.nan
    deriv=((dc/c-da/a)-alpha*dz)/z if np.isfinite(alpha) else np.full_like(dz,np.nan)
    return dict(marker=k,a=a,c=c,z=z,da=da,dc=dc,dz=dz,alpha=alpha,influence=deriv,design_df=design_df)


def qtest(items):
    v=np.array([i["alpha"] for i in items]);u=np.column_stack([i["influence"] for i in items])
    S=u.T@u
    W=np.linalg.inv(S);one=np.ones(len(v));vbar=one@W@v/(one@W@one)
    df=len(v)-1;Q=(v-vbar)@W@(v-vbar)
    def bound(p):
        if ncx2.cdf(Q,df,0)<=p:return 0.
        l=brentq(lambda x:ncx2.cdf(Q,df,x)-p,0,5000)
        return l/(l+df)
    # L maps per-marker estimates to leave-one-marker-out deviations.
    L=(len(v)*np.eye(len(v))-np.ones((len(v),len(v))))/df
    mae=np.abs(L@v).mean()
    expected=np.sqrt(2/np.pi)*np.sqrt(np.diag(L@S@L.T)).mean()
    rng=np.random.default_rng(26)
    sim=np.abs(rng.multivariate_normal(np.zeros(len(v)),S,size=30000)@L.T).mean(axis=1)
    nu=items[0]["design_df"];pdsgn=fdist.sf(Q*(nu-df+1)/(nu*df),df,nu-df+1)
    return dict(k=len(v),df=df,Q=Q,p=chi2.sf(Q,df),design_df=nu,p_adjWald=pdsgn,I2=max(0,1-df/Q),I2_lo=bound(.975),I2_hi=bound(.025),
          common=vbar,MAE=mae,null_mean=expected,null_lo=np.quantile(sim,.025),null_hi=np.quantile(sim,.975),
          null_p=(1+(sim>=mae).sum())/(1+len(sim)),condition=np.linalg.cond(S))


def excess_test(items):
    def moments(t):
        val=[];jac=[]
        for i in items:
            h=np.exp(t*i["z"]/2)
            val.append(i["c"]/h-h*i["a"])
            jac.append(i["dc"]/h-h*i["da"]-(t/2)*(i["c"]/h+h*i["a"])*i["dz"])
        return np.array(val),np.array(jac)
    first=1.
    for stage in range(2):
        _,J=moments(first);W=np.linalg.inv(J@J.T)
        def objective(t):
            v,_=moments(t);return v@W@v
        res=minimize_scalar(objective,bounds=(-3,4),method="bounded")
        first=res.x
    return dict(k=len(items),df=len(items)-1,common=first,Q=res.fun,p=chi2.sf(res.fun,len(items)-1))


def drift(spec,keys):
    d=pd.read_csv(OLD/(spec+"_panel.csv"))
    ages=(50,75) if spec=="human" else (450,900)
    a=(d.entry-ages[0]).to_numpy()/(ages[1]-ages[0])
    group=d.sex.astype(str) if spec=="human" else d.Diet
    B=pd.get_dummies(pd.DataFrame(dict(group=group,fold=d.fold.astype(str))),drop_first=True).to_numpy(float)
    base=np.column_stack([np.ones(len(d)),B]);X=np.column_stack([base,a,a*a]);w=np.sqrt(d.wt.to_numpy())
    Y=d[keys].to_numpy()
    bet=np.linalg.lstsq(X*w[:,None],Y*w[:,None],rcond=None)[0]
    e=Y-X@bet
    e0=Y-base@np.linalg.lstsq(base*w[:,None],Y*w[:,None],rcond=None)[0]
    var=np.average(e*e,axis=0,weights=w*w);v0=np.average(e0*e0,axis=0,weights=w*w)
    return (bet[-1]+bet[-2])/np.sqrt(var),1-var/v0


def main():
    map0=pd.read_csv(OLD/"map.csv");tests=[];mom=[];leave=[];drifts=[];predict=[]
    for spec,keys0 in [("human",HUMAN),("mouse",MOUSE)]:
        keys=list(keys0);d=risk.exposure(spec)
        driftv,r2=drift(spec,keys)
        for quad,name in [(False,"panel"),(True,"quadratic_marker")]:
            items=[extract(d,spec,k,quad) for k in keys]
            old=map0.query("species==@spec and model==@name and quantity=='alpha'").set_index("marker").loc[keys]
            alpha=np.array([v["alpha"] for v in items])
            assert np.allclose(alpha,old.estimate,atol=1.e-6,equal_nan=True)
            for label,valid in [("finite",np.isfinite(alpha)),("stable",old.lo.notna().to_numpy())]:
                subset=[i for i,yes in zip(items,valid) if yes]
                if len(subset)<2:continue
                tests.append(dict(species=spec,model=name,sample=label,**qtest(subset)))
                if name=="panel" and len(subset)>2:
                    for j,i in enumerate(subset):
                        leave.append(dict(species=spec,sample=label,omitted=i["marker"],**qtest(subset[:j]+subset[j+1:])))
                if name!="panel" or len(subset)<3:continue
                for prop,xx in [("signed_drift",driftv),("abs_drift",abs(driftv)),("age_R2",r2)]:
                    x=xx[valid];y=alpha[valid];errors=[]
                    for j in range(len(x)):
                        train=np.arange(len(x))!=j
                        slope=np.polyfit(x[train],y[train],1);errors.append(abs(np.polyval(slope,x[j])-y[j]))
                    predict.append(dict(species=spec,sample=label,property=prop,n=len(x),rho=spearmanr(x,y).statistic,
                          MAE=np.mean(errors),null_MAE=np.mean(abs(y-y.mean())*len(y)/(len(y)-1))))
            mom.append(dict(species=spec,model=name,sample="all_signed_excesses",**excess_test(items)))
            if not quad:
                drifts.extend(dict(species=spec,marker=k,age_drift=v,age_R2=r,alpha=a) for k,v,r,a in zip(keys,driftv,r2,alpha))
    for k,data in dict(heterogeneity=tests,weak_scale=mom,omit_marker=leave,drifts=drifts,drift_prediction=predict).items():save(k,data)


if __name__=="__main__":main()
