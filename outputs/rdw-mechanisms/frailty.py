"""Right-censored, conditional-on-day-180 gamma-Gompertz by diet; profile shared theta."""
from functools import lru_cache
from scipy.optimize import minimize,minimize_scalar,brentq
from scipy.stats import chi2
from common import np,pd,hazard,save


def model(d,limit):
    diets,code=np.unique(d.Diet,return_inverse=True)
    m=len(diets)
    t=(np.minimum(d.SurvDays,limit).to_numpy()-180)/100.
    y=(d.event&(d.SurvDays<=limit)).to_numpy(float)
    @lru_cache(maxsize=None)
    def profile(theta):
        def loss(par):
            alpha=par[:m][code];beta=par[m:][code]
            e=np.expm1(beta*t)
            H=np.exp(alpha)*e/beta
            logden=np.log1p(theta*H)
            cum=H if theta==0 else logden/theta
            ell=y*(alpha+beta*t-logden)-cum
            scale=(1+theta*y)*H/(1+theta*H)
            dlog=t/(-np.expm1(-beta*t))-1/beta
            g1=np.bincount(code,weights=y-scale,minlength=m)
            g2=np.bincount(code,weights=y*t-scale*dlog,minlength=m)
            return -ell.sum(),-np.r_[g1,g2]
        fit=minimize(loss,np.r_[np.repeat(-4.,m),np.repeat(.4,m)],jac=True,method="L-BFGS-B",
                   bounds=[(-20,1)]*m+[(.0001,2.5)]*m,options={"ftol":1.e-13,"gtol":1.e-7,"maxiter":500})
        assert fit.success,fit.message
        return fit.fun,fit.x
    r=minimize_scalar(lambda v:profile(v)[0],bounds=(0.,4.),method="bounded",options={"xatol":1.e-7})
    theta=min([0.,r.x,4.],key=lambda v:profile(v)[0])
    nll,pars=profile(theta)
    return theta,nll,pars,profile,diets,int(y.sum())


def main():
    d=pd.read_csv(hazard.OUT.parent.parent/"work/drido-stop-test/lifespan.csv")
    d=d[d.SurvDays>180].copy();d["event"]=d.Died&d.COE.ne("Missing (MSG)")
    summary=[];grid=[];transfer=[]
    for limit in [10000,1080]:
        theta,nll,pars,prof,diets,events=model(d,limit)
        crit=chi2.ppf(.95,1)/2
        delta=lambda v:prof(v)[0]-nll-crit
        low=brentq(delta,0,theta) if theta>0 and delta(0)>0 else 0
        hi=brentq(delta,theta,4) if delta(4)>0 else np.nan
        reps=[model(d[d.Generation!=g],limit)[0] for g in sorted(d.Generation.unique())]
        label="full" if limit==10000 else "through_1080"
        summary.append(dict(window=label,mice=len(d),events=events,theta=theta,profile_lo=low,profile_hi=hi,
                    omit_gen_min=min(reps),omit_gen_max=max(reps),LR_vs_zero=2*(prof(0)[0]-nll)))
        for v in sorted({0.,theta,.25,.5,1.,1.9,2.2,2.7}):
            grid.append(dict(window=label,theta=v,twice_loglik_loss=2*(prof(v)[0]-nll)))
        for j,diet in enumerate(diets):
            a,b=pars[j],pars[j+len(diets)]
            hy,ho=[np.exp(a)*np.expm1(b*(age-180)/100)/b for age in (450,900)]
            hr_y=1.5849375533
            R=hr_y/(1-theta*hy*(hr_y-1))
            hr=R*(1+theta*ho)/(1+theta*ho*R) if R>0 else np.nan
            transfer.append(dict(window=label,diet=diet,H_450=hy,H_900=ho,individual_R=R,
                         hypothetical_fixed_marker_HR900=hr))
    save("frailty_fit",summary);save("frailty_profile",grid);save("frailty_fixed_marker",transfer)


if __name__=="__main__":main()
