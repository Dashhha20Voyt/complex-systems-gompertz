"""Use all observed follow-up including later cycles with administrative censoring.
Compare held-cycle cause-specific log likelihood per person-year. Competing deaths end observation.
"""
from functools import lru_cache
from common import np,pd,hazard,save,jack
from scipy.optimize import minimize


def evaluate(d,h):
    stop=np.minimum(d.months.to_numpy()+.5,h)
    edges=np.array([0,24,60]+([120] if h==120 else []))
    T=np.clip(stop[:,None]-edges[:-1],0,np.diff(edges))/12
    j=np.minimum(np.searchsorted(edges[1:],stop,side="left"),T.shape[1]-1)
    assert np.allclose(T.sum(axis=1),stop/12)
    event=d.died.eq(1)&d.months.lt(h)
    ys={"heart":(event&d.cause.eq(1)).to_numpy(),"cancer":(event&d.cause.eq(2)).to_numpy()}
    a=(d.RIDAGEYR.to_numpy()-60)/10;r=(d.ratio.to_numpy()-.9)/.1
    X=np.column_stack([d.RIAGENDR.eq(1),a,a*a,r,r*r,np.log(d.LBXRDW/14)/np.log(1.1)])
    w=d.WTMEC2YR.to_numpy();years=d.cycle.to_numpy();folds=tuple(sorted(np.unique(years)))
    masks=dict(sex=[0],age=[0,1,2],state=[0,3,4,5],both=[0,1,2,3,4,5])

    @lru_cache(maxsize=None)
    def fit_test(excluded):
        test=np.isin(years,excluded);tr=~test
        ww=w[tr]/w[tr].mean();tw=T[tr]*ww[:,None]
        result={}
        for cause,y in ys.items():
            cnt=np.bincount(j[tr],weights=ww*y[tr],minlength=T.shape[1])
            assert min(cnt)>0
            for model,idx in masks.items():
                x=X[tr][:,idx];events=(ww*y[tr])@x
                def prof(b):
                    e=np.exp(x@b)
                    E=e@tw; baseline=cnt/E
                    return cnt@np.log(E)-events@b,x.T@(e*(tw@baseline))-events
                fit=minimize(prof,np.zeros(len(idx)),jac=True,method="BFGS",options={"gtol":1.e-6})
                assert np.max(abs(fit.jac))<.003
                b=fit.x;alpha=cnt/(np.exp(x@b)@tw)
                for f in excluded:
                    te=years==f
                    z=X[te][:,idx]@b
                    ll=y[te]*(np.log(alpha[j[te]])+z)-np.exp(z)*(T[te]@alpha)
                    result[f,cause,model]=w[te]@ll/(w[te]@T[te].sum(axis=1))
        return result
    def pooling(omitted=()):
        acc={};out={}
        for f in folds:
            if f in omitted:continue
            block=fit_test(tuple(sorted((*omitted,f))))
            for cause in ys:
                for model in masks:acc.setdefault((cause,model),[]).append(block[f,cause,model])
        for c in ys:
            score={m:np.mean(acc[c,m]) for m in masks}
            before=score["age"]-score["sex"];after=score["both"]-score["state"]
            out[c,"gain"]=before;out[c,"residual"]=after
            out[c,"fraction_removed"]=1-after/before if before>0 else np.nan
        out["heart_minus_cancer","fraction_removed"]=out["heart","fraction_removed"]-out["cancer","fraction_removed"]
        return pd.Series(out).rename_axis(["cause","metric"])
    result=jack(pooling(),[pooling((f,)) for f in folds]).reset_index()
    result["events"]=result.cause.map({c:y.sum() for c,y in ys.items()})
    return result.assign(months=h,n=len(d),cycles=len(folds))


if __name__=="__main__":
    d=hazard.people()
    save("cause_full_person_time",pd.concat([evaluate(d,h) for h in (60,120)]))
