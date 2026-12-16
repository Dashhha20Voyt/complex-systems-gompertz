"""Transfer a young-age RDW slope to an older cohort under four frozen rules."""
from common import np,pd,hazard,save,jack
from scipy.optimize import minimize

RULES=("constant","additive","scale_sd","scale_var")


def frame(spec,h):
    if spec=="mouse":
        v=pd.read_csv(hazard.OLD/"mouse_predictions_post_cbc.csv")
        d=v[v.landmark.isin([450,900])].copy()
        g=pd.DataFrame(dict(id=d.MouseID,old=d.landmark.eq(900),fold=d.Generation,rd=np.exp(d.rdw),
              wt=1.,time=d.days,death=d.event,env=d.Diet,loss=(1-d.ratio)/.1,aux=d.rate))
    else:
        d=hazard.people()
        cycles=d[d.died.eq(0)].groupby("cycle").months.min()
        d=d[d.cycle.isin(cycles[cycles>=h].index)&(d.RIDAGEYR.between(50,59)|d.RIDAGEYR.between(70,79))]
        old=d.RIDAGEYR.ge(70)
        g=pd.DataFrame(dict(id=d.SEQN,old=old,fold=d.cycle,rd=d.LBXRDW,wt=d.WTMEC2YR,
              time=d.months+.5,death=d.died.eq(1),env=d.RIAGENDR,loss=(1-d.ratio)/.1,
              aux=(d.RIDAGEYR-np.where(old,74.5,54.5))/5))
    g=g.reset_index(drop=True)
    g["r"]=np.log(g.rd/14)/np.log(1.1);g["dt"]=np.minimum(g.time,h)/h
    g["y"]=(g.death&(g.time<=h)).astype(int)
    return g


def zdesign(d):
    return np.column_stack([np.ones(len(d)),pd.get_dummies(d.env,drop_first=True).to_numpy(float),d.loss,d.aux])


def sd(g):
    w=g.wt; x=g.r
    return np.sqrt(np.average((x-np.average(x,weights=w))**2,weights=w))


def early_fit(d):
    X=np.column_stack([zdesign(d),d.r])
    w=np.asarray(d.wt/d.wt.mean());y=d.y.to_numpy();dt=d.dt.to_numpy()
    # A weak common penalty on nuisance effects handles event-free diets in some small training folds.
    # Both the intercept and the age-450 RDW effect remain unpenalized for all forecast rules.
    penalty=np.full(X.shape[1],.5);penalty[[0,-1]]=0
    def obj(b):
        z=X@b;m=dt*np.exp(np.minimum(z,500))
        return w@(m-y*z)+.5*(penalty*b)@b,X.T@(w*(m-y))+penalty*b
    init=np.zeros(X.shape[1]);init[0]=np.log((w@y)/(w@dt))
    result=minimize(obj,init,jac=True,method="BFGS",options={"gtol":1.e-6})
    assert np.max(abs(result.jac))<5.e-4,result.message
    return result.x


def scoring_weights(g):
    # Reverse Kaplan-Meier within the held group. At ties, deaths use G(t-).
    weights=g.wt.to_numpy().copy(); t=g.dt.to_numpy(); y=g.y.to_numpy(bool)
    censor=(t<1)&~y
    if not censor.any():return weights
    times=np.unique(t[censor])
    factors=[1-weights[censor&(t==day)].sum()/weights[t>=day].sum() for day in times]
    survival=np.r_[1.,np.cumprod(factors)]
    assert survival[-1]>0
    out=weights/survival[np.searchsorted(times,t,side="left")]
    out[censor]=0
    return out


def test(d,width,mouse_beta=None,align_mean=False):
    rows=[];estimates=[]
    for fold in sorted(d.fold.unique()):
        young=d[~d.old&(d.fold!=fold)]
        old=d[d.old&(d.fold!=fold)]
        g=d[d.old&(d.fold==fold)]
        assert not set(g.id)&set(pd.concat([young,old]).id)
        coef=early_fit(young)
        z=zdesign(g)@coef[:-1]
        ref=old[abs(old.rd-14)<=width]
        origin=np.exp(zdesign(ref)@coef[:-1])
        # Local constant estimate at the centre of the +/-width RDW band.
        K=(ref.wt@ref.y)/(ref.wt@(ref.dt*origin))
        ratio=sd(old)/sd(young)
        w=scoring_weights(g);y=g.y.to_numpy();norm=g.wt.sum()
        for source,b in ([("within_species",coef[-1])] if mouse_beta is None else
                         [("within_species",coef[-1]),("mouse_RDW_locked",mouse_beta)]):
            for rule in RULES:
                eta=b*g.r.to_numpy()
                if rule=="additive":
                    factor=1+np.expm1(eta)/K
                    hr=1+np.expm1(b)/K
                else:
                    power={"constant":0,"scale_sd":1,"scale_var":2}[rule]
                    factor=np.exp(eta/(ratio**power))
                    hr=np.exp(b/(ratio**power))
                assert np.all(factor>0)
                rate=K*np.exp(z)*factor
                if align_mean:
                    old_eta=b*old.r.to_numpy()
                    old_factor=(1+np.expm1(old_eta)/K if rule=="additive" else
                                np.exp(old_eta/(ratio**{"constant":0,"scale_sd":1,"scale_var":2}[rule])))
                    tr_rate=K*np.exp(zdesign(old)@coef[:-1])*old_factor
                    rate*= (old.wt@old.y)/(old.wt@(old.dt*tr_rate))
                p=-np.expm1(-rate)
                logloss=w@np.where(y==1,-np.log(-np.expm1(-rate)),rate)/norm
                rows.append(dict(fold=fold,rule=rule,source=source,n=len(g),events=y.sum(),ref_n=len(ref),
                       K=K,sd_ratio=ratio,HR_young=np.exp(b),HR_old=hr,brier=w@((p-y)**2)/norm,
                       logloss=logloss,observed=w@y/norm,predicted=np.average(p,weights=g.wt)))
        # Late slope is evaluated only after predictions are fixed; held-out score uses
        # reference rates learned in training. Refit a diagnostic intercept and slope on this fold.
        X=np.column_stack([np.ones(len(g)),g.r])
        b=hazard.poisson(X,np.asarray(g.wt/g.wt.mean()),y,g.dt.to_numpy()*np.exp(z))[0]
        estimates.append(dict(fold=fold,log_HR=b[1],HR=np.exp(b[1])))
    res=pd.DataFrame(rows)
    est={}
    for src,sub in res.groupby("source"):
        av=sub.groupby("rule").mean(numeric_only=True)
        for rule in RULES:
            for name in ("brier","logloss","HR_old","HR_young","K","sd_ratio","observed","predicted"):
                est[src,rule,name]=av.loc[rule,name]
            for metric in ("brier","logloss"):
                est[src,rule,"gain_"+metric]=av.loc["constant",metric]-av.loc[rule,metric]
    obs=np.exp(pd.DataFrame(estimates).log_HR.mean())
    est["diagnostic","late","HR_old"]=obs
    for (src,rule),gg in res.groupby(["source","rule"]):
        est[src,rule,"HR_prediction_minus_observed"]=gg.HR_old.mean()-obs
    return pd.Series(est).rename_axis(["source","rule","metric"]),res,pd.DataFrame(estimates)


def main():
    outputs=[];folds=[];late=[]
    d=frame("mouse",150);frozen=early_fit(d[~d.old])[-1]
    for spec,h,width,tag in (("mouse",150,.5,"main"),("mouse",90,.5,"90d"),
                             ("mouse",150,1.,"wide_reference"),("human",60,.5,"complete_5y"),
                             ("mouse",150,.5,"align_mean"),("human",60,.5,"align_mean")):
        g=frame(spec,h)
        common=frozen if spec=="human" else None
        align=tag=="align_mean"
        result,details,older=test(g,width,common,align)
        reps=[test(g[g.fold!=fold],width,common,align)[0] for fold in sorted(g.fold.unique())]
        outputs.append(jack(result,reps).reset_index().assign(species=spec,analysis=tag,horizon=h))
        folds.append(details.assign(species=spec,analysis=tag));late.append(older.assign(species=spec,analysis=tag))
    save("forecast_results",pd.concat(outputs));save("forecast_folds",pd.concat(folds));save("late_observed",pd.concat(late))


if __name__=="__main__":main()
