"""Leave-one-cohort-out, same-diet 60-day risk transfer, including paired inference."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.special import expit
from scipy.spatial.distance import cdist
from scipy.stats import t as student

OUT=Path(__file__).resolve().parent
PAIRS=[(600,750),(750,900),(450,900)]
MODELS=["X1","X2","X3"]
FEATURES=["flag","ratio","rate","fi","temp","rdw","hb","nlr","plt"]


def ipcw(days,event):
    """Censoring KM up to 60d. Censoring at exactly day 60 establishes survival."""
    g=1.; left=np.ones(len(days))
    for t in np.unique(days[(days<60)&~event]):
        mask=days==t
        g*=1-(mask&~event).sum()/(days>=t).sum()
        left[days>t]=g
    y=(event&(days<=60)).astype(float)
    weights=np.where(y==1,1/left,np.where(days>=60,1/g,0))
    return y,weights


def fit_predict(A,B,y,w,penalty):
    # Ridge with a fixed strength on standardized slopes, a half event and
    # a half non-event at the reference center stabilize a zero-event fit.
    x=np.column_stack([np.ones(len(A)),A])
    target=np.column_stack([np.ones(len(B)),B])
    beta=np.zeros(x.shape[1])
    beta[0]=np.log((w@y+.5)/(w@(1-y)+.5))
    reg=np.r_[0.,np.full(x.shape[1]-1,penalty)]
    def objective(b):
        z=x@b
        return w@(np.logaddexp(0,z)-y*z)+np.logaddexp(0,b[0])-.5*b[0]+.5*(reg*b)@b
    for _ in range(60):
        p=expit(x@beta); center=expit(beta[0])
        grad=x.T@(w*(p-y))+reg*beta
        grad[0]+=center-.5
        h=x.T@((w*p*(1-p))[:,None]*x)+np.diag(reg)
        h[0,0]+=center*(1-center)
        step=np.linalg.solve(h,grad)
        if np.max(np.abs(grad))<1e-7: break
        fac=1.
        old=objective(beta)
        while objective(beta-fac*step)>old+1e-10 and fac>1e-6: fac*=.5
        beta-=fac*step
    else: raise ArithmeticError("Logistic fit did not converge")
    return expit(target@beta),expit(x@beta)


def common(A,B):
    # Common joint support for all models, within the same deficit category.
    # Match the empirical coordinate ranges and the local third-neighbor density.
    out=np.zeros(len(B),dtype=bool)
    for group in np.unique(A[:,0]):
        a=A[A[:,0]==group,1:]; ids=np.flatnonzero(B[:,0]==group); b=B[ids,1:]
        if len(a)<4 or not len(ids): continue
        inside=((b>=a.min(0)-1e-10)&(b<=a.max(0)+1e-10)).all(axis=1)
        d=cdist(a,a)
        np.fill_diagonal(d,np.inf)
        radius=np.quantile(np.partition(d,2,axis=1)[:,2],.95)
        close=np.partition(cdist(b,a),2,axis=1)[:,2]<=radius
        out[ids]=inside & close
    return out


def predict(panel,penalty=1.):
    chunks=[]
    # Compute once per training age; older-age model supplies a calibration control.
    for diet,g in panel.groupby("Diet"):
        folds=g.Cohort.unique()
        for held in folds:
            for a,b in PAIRS+[(750,750),(900,900)]:
                tr=g[g.Cohort.ne(held)&g.landmark.eq(a)]
                te=g[g.Cohort.eq(held)&g.landmark.eq(b)]
                assert set(tr.MouseID).isdisjoint(te.MouseID) and len(te)>0
                av=tr[FEATURES].to_numpy(dtype=float); bv=te[FEATURES].to_numpy(dtype=float)
                mu=av.mean(0); sd=av.std(0); sd[sd<1e-10]=1.
                A=(av-mu)/sd; B=(bv-mu)/sd
                yy,ww=ipcw(tr.days.to_numpy(),tr.event.to_numpy(dtype=bool))
                o=te[["MouseID","Cohort","Diet","days","event"]].copy()
                o["source"]=a; o["target"]=b; o["support"]=common(A,B)
                for name,width in zip(MODELS,[1,3,len(FEATURES)]):
                    pred,train=fit_predict(A[:,:width],B[:,:width],yy,ww,penalty)
                    o[name]=pred
                    if name=="X3":
                        o["high"]=pred>=np.quantile(train,2/3)
                chunks.append(o)
    return pd.concat(chunks,ignore_index=True)


def summary(pred,detail=False):
    rows=[]
    for (a,b),g in pred.groupby(["source","target"]):
        for label,mask in [("all",np.ones(len(g),dtype=bool)),("support",g.support)]:
            sel=g.loc[mask]
            bins=[("all",sel)]
            if detail:
                bins+=list(sel.groupby("high"))
            for subgroup,sub in bins:
                by_diet=[]
                for diet,cell in sub.groupby("Diet"):
                    y,w=ipcw(cell.days.to_numpy(),cell.event.to_numpy(dtype=bool))
                    rr=(w@y)/w.sum()
                    means=cell[MODELS].mean().to_numpy()
                    by_diet.append([rr,*means])
                    if detail:
                        rows.append(dict(source=a,target=b,sample=label,subgroup=str(subgroup),diet=diet,
                            n=len(cell),events=int(y.sum()),censored=int((w==0).sum()),obs=rr,
                            **dict(zip(MODELS,rr-means))))
                vals=np.mean(by_diet,axis=0); rr=vals[0]; residual=rr-vals[1:]
                rows.append(dict(source=a,target=b,sample=label,subgroup=str(subgroup),diet="equal_mean",
                            n=len(sub),events=int(((sub.days<=60)&sub.event).sum()),
                            censored=int(((sub.days<60)&~sub.event).sum()),obs=rr,
                            **dict(zip(MODELS,residual)),X3_minus_X1=residual[2]-residual[0],
                            X2_minus_X1=residual[1]-residual[0],X3_minus_X2=residual[2]-residual[1]))
    return pd.DataFrame(rows)


def main():
    d=pd.read_csv(OUT/"panel.csv.gz").dropna().copy()
    d["flag"]=(d.ratio<=.80).astype(int)
    cv=predict(d)
    cv.to_csv(OUT/"predictions.csv.gz",index=False)
    out=summary(cv,detail=True)
    out.to_csv(OUT/"calibration.csv",index=False)
    fields=["X1","X2","X3","X3_minus_X1","X2_minus_X1","X3_minus_X2"]
    keys=["source","target","sample"]
    base=out[(out.diet=="equal_mean")&(out.subgroup=="all")].set_index(keys)
    replicates=[]
    for held in sorted(d.Cohort.unique()):
        replicates.append(summary(predict(d[d.Cohort.ne(held)])).set_index(keys)[fields].reindex(base.index).to_numpy())
    k=len(replicates); amp=student.ppf(.975,k-1)*(k-1)/np.sqrt(k)
    delta=np.std(replicates,axis=0,ddof=1)*amp
    for i,f in enumerate(fields):
        base[f+"_lo"]=base[f]-delta[:,i]
        base[f+"_hi"]=base[f]+delta[:,i]
    base.to_csv(OUT/"transfer.csv")
    print(base[["n","obs","X1","X2","X3","X3_lo","X3_hi","X3_minus_X1","X3_minus_X1_lo","X3_minus_X1_hi"]].round(4).to_string())
    summary(predict(d,penalty=4.)).to_csv(OUT/"penalty_sensitivity.csv",index=False)
    lag=d.assign(**{k:d.landmark-d[k+"_day"] for k in ["fi","temp","rdw"]})
    lag.groupby("landmark")[["fi","temp","rdw"]].median().to_csv(OUT/"median_days_since_visit.csv")


if __name__=="__main__":
    main()
