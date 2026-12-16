"""Leave out whole mouse cohorts or laboratories when learning both clinical axes."""
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.special import log_ndtr
from screen import observations, save


def data():
    v,items=observations()
    cohorts=v.groupby("data_type").life.count()
    v=v[v.data_type.isin(cohorts[cohorts.gt(0)].index)].drop_duplicates("id").reset_index(drop=True)
    assert v.id.is_unique
    x=v[items].to_numpy(dtype=float)
    nx=v[["next_"+i for i in items]].to_numpy(dtype=float)
    common=np.isfinite(x)&np.isfinite(nx)
    n=common.sum(axis=1)
    next_score=np.where(common,nx,0).sum(axis=1)/np.maximum(1,n)
    v["function"]=np.where((n>=24)&v.gap.sub(v.nominal).abs().le(7),next_score,np.nan)
    v["time"]=v.life.fillna(v["last"]-v.age_assess)
    v["event"]=v.life.notna().astype(int)
    assert v.time.ge(0).all()
    return v,items


def standard(x,tr):
    mean=np.mean(x[tr],axis=0);sd=np.std(x[tr],axis=0)
    return np.where(sd>1.e-8,(x-mean)/np.where(sd>1.e-8,sd,1),0)


def design(v,items,tr):
    x=v[items].to_numpy(dtype=float)
    measured=np.isfinite(x)
    mean=np.nansum(x[tr],axis=0)/np.maximum(1,measured[tr].sum(axis=0))
    clinical=standard(np.where(measured,x,mean),tr)
    age=v.age_assess.to_numpy()/365.25
    base=[standard(np.column_stack([age,age*age,measured.mean(axis=1)]),tr), (~measured).astype(float)]
    for col in ["facility","diet","sex","strain"]:
        values=v[col].astype(str).to_numpy()
        levels=np.unique(values[tr])
        base.append((values[:,None]==levels).astype(float))
    context=np.column_stack(base)
    context=context[:,context[tr].std(axis=0)>1.e-8]
    return clinical,context


def ridge(x,y,lam):
    mean=x.mean(axis=0);center=x-mean
    w=np.linalg.solve(center.T@center/len(x)+lam*np.eye(x.shape[1]),center.T@(y-y.mean())/len(x))
    return y.mean()-mean@w,w


def aft_loss(y,event,mu,ls):
    scale=np.exp(ls);z=(y-mu)/scale
    # Log time is in years; density has been converted to per-day units.
    return np.where(event,ls+.5*z**2+.5*np.log(2*np.pi)+y+np.log(365.),-log_ndtr(-z))


def aft(x,t,event,lam):
    # A censoring at the anchor provides no likelihood contribution.
    keep=(event==1)|(t>0); x=x[keep]; e=event[keep].astype(bool)
    y=np.log(np.maximum(.5,t[keep])/365.)
    def fun(theta):
        w=theta[1:-1]; ls=theta[-1];scale=np.exp(ls); mu=theta[0]+x@w
        z=(y-mu)/scale
        loss=aft_loss(y,e,mu,ls)
        ratio=np.exp(-.5*z*z-.5*np.log(2*np.pi)-log_ndtr(-z))
        deriv=np.where(e,-z,-ratio)/scale
        dscale=np.where(e,1-z*z,-ratio*z)
        grad=np.r_[deriv.mean(),(x.T@deriv)/len(x)+lam*w,dscale.mean()]
        return loss.mean()+.5*np.sum(lam*w*w),grad
    initial=np.r_[np.mean(y[e]),np.zeros(x.shape[1]),np.log(max(.1,np.std(y[e])))]
    fit=minimize(fun,initial,jac=True,method="L-BFGS-B",bounds=[(None,None)]*(len(initial)-1)+[(-3,2)],
                 options={"maxiter":500,"ftol":1.e-11})
    if not fit.success: raise RuntimeError(fit.message)
    return fit.x


def concordance(time,event,prediction):
    pairs=(time[:,None]<time)&event[:,None].astype(bool)
    delta=prediction[None,:]-prediction[:,None]
    return (np.sum(delta[pairs]>0)+.5*np.sum(delta[pairs]==0))/pairs.sum() if pairs.any() else np.nan


def direction_fold(v,items,tr,test,penalties):
    """Relearn the functional axis inside every inner and outer training fold."""
    x,c=design(v,items,tr)
    f=v.function.to_numpy(); ftrain=tr&np.isfinite(f)
    both=np.column_stack([c,x]);_,w=ridge(both[ftrain],f[ftrain],.1)
    clinical=w[-len(items):]; axis=clinical/np.linalg.norm(clinical)
    score=x@axis
    base=np.column_stack([c,score])
    extra=x-score[:,None]*axis
    t=v.time.to_numpy();e=v.event.to_numpy()
    valid=test&((t>0)|(e==1))
    y=np.log(np.maximum(.5,t[valid])/365.)
    losses={}
    for penalty in penalties:
        if np.isinf(penalty):
            xx=base;lam=.1
        else:
            xx=np.column_stack([base,extra])
            lam=np.r_[np.full(base.shape[1],.1),np.full(extra.shape[1],penalty)]
        fit=aft(xx[tr],t[tr],e[tr],lam)
        losses[penalty]=aft_loss(y,e[valid],fit[0]+xx[valid]@fit[1:-1],fit[-1]).mean()
    return losses


def nested(v,items):
    labels=v.data_type.astype(str).to_numpy();names=sorted(set(labels))
    penalties=[np.inf,10.,1.,.1]
    rows=[]; cache={}
    for outer in names:
        inner=[f for f in names if f!=outer]
        for held in inner:
            key=tuple(sorted([outer,held]))
            # The fitted model excludes both groups. The inner evaluation is for
            # 'held' only; never let the outer evaluation select a penalty.
            if (key,held) not in cache:
                tr=~np.isin(labels,key)
                cache[key,held]=direction_fold(v,items,tr,labels==held,penalties)
        inner_mean={p:np.mean([cache[tuple(sorted([outer,f])),f][p] for f in inner]) for p in penalties}
        best=min(penalties,key=inner_mean.get)
        test=labels==outer
        loss=direction_fold(v,items,~test,test,list(dict.fromkeys([np.inf,best])))
        rows.append(dict(fold=outer,extra_penalty=best,inner_gain=inner_mean[np.inf]-inner_mean[best],
                         outer_gain=loss[np.inf]-loss[best],nll_one=loss[np.inf],nll_selected=loss[best]))
    save("cv_nested.csv",rows)


def crossvalidate(v,items,unit,lam):
    rows=[];coefs=[];predictions=[]
    for fold in sorted(v[unit].unique()):
        test=v[unit].eq(fold).to_numpy(); tr=~test
        assert not set(v.id[tr]).intersection(v.id[test])
        x,c=design(v,items,tr)
        both=np.column_stack([c,x]);f=v.function.to_numpy()
        ftrain=tr&np.isfinite(f); ftest=test&np.isfinite(f)
        b,w=ridge(both[ftrain],f[ftrain],lam)
        b0,w0=ridge(c[ftrain],f[ftrain],lam)
        direction=w[-len(items):];direction=direction/np.linalg.norm(direction)
        score=x@direction
        orth=x-score[:,None]*direction
        assert np.allclose(orth@direction,0,atol=1.e-9)
        features={"context":c,"one":np.column_stack([c,score]),"two":np.column_stack([c,score,orth])}
        tt=v.time.to_numpy();ee=v.event.to_numpy()
        y=np.log(np.maximum(.5,tt[test])/365)
        report=dict(split=unit,fold=fold,penalty=lam,n=int(test.sum()),events=int(ee[test].sum()),
                    n_func_train=int(ftrain.sum()),n_func_test=int(ftest.sum()),n_surv_train=int(tr.sum()))
        if ftest.any():
            report["functional_mae"]=np.mean(np.abs(f[ftest]-(b+both[ftest]@w)))
            report["functional_context_mae"]=np.mean(np.abs(f[ftest]-(b0+c[ftest]@w0)))
        for name,xx in features.items():
            theta=aft(xx[tr],tt[tr],ee[tr],lam)
            mu=theta[0]+xx[test]@theta[1:-1]
            loss=aft_loss(y,ee[test],mu,theta[-1])
            informative=ee[test].astype(bool)|(tt[test]>0)
            report["n_informative"]=int(informative.sum())
            report["nll_"+name]=loss[informative].mean()
            report["c_"+name]=concordance(tt[test],ee[test],mu)
            if name=="two":
                raw=theta[-1-len(items):-1]
                projected=raw-raw.dot(direction)*direction
                assert abs(projected.dot(direction))<1e-8
                coefs.extend(dict(split=unit,fold=fold,penalty=lam,item=item,
                                  function_direction=fdir,survival_orthogonal=weight) for
                             item,fdir,weight in zip(items,direction,projected))
            if unit=="data_type" and lam==.1:
                predictions.extend(dict(id=idx,fold=fold,model=name,time=t,event=e,log_years=mean,
                                        loss=nll if valid else np.nan) for idx,t,e,mean,nll,valid in
                                   zip(v.id[test],tt[test],ee[test],mu,loss,informative))
        report["improvement_nll"]=report["nll_one"]-report["nll_two"]
        report["improvement_c"]=report["c_two"]-report["c_one"]
        rows.append(report)
    return rows,coefs,predictions


if __name__=="__main__":
    v,items=data()
    rows=[];coefs=[];preds=[]
    for unit,lam in [("data_type",.1),("data_type",.02),("data_type",.5),("facility",.1)]:
        r,c,p=crossvalidate(v,items,unit,lam)
        rows+=r;coefs+=c;preds+=p
    save("cv_folds.csv",rows);save("cv_weights.csv",coefs);save("cv_predictions.csv",preds)
    overview=[]
    for (unit,lam),g in pd.DataFrame(rows).groupby(["split","penalty"]):
        row=dict(split=unit,penalty=lam,folds=len(g),n=g.n.sum(),events=g.events.sum(),
                 n_func=g.n_func_test.sum(),wins=int(g.improvement_nll.gt(0).sum()))
        for c in ["improvement_nll","improvement_c","c_context","c_one","c_two","nll_context",
                  "nll_one","nll_two","functional_mae","functional_context_mae"]:
            row[c]=g[c].mean()
        row["pooled_nll_gain"]=np.average(g.improvement_nll,weights=g.n_informative)
        row["min_leave_fold_gain"]=min(g.drop(i).improvement_nll.mean() for i in g.index)
        row["max_leave_fold_gain"]=max(g.drop(i).improvement_nll.mean() for i in g.index)
        overview.append(row)
    save("cv_summary.csv",overview)
    nested(v,items)
