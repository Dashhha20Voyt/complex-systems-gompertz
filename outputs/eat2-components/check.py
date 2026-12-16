"""Out-of-scanner comparison of genotype-specific attained-age and duration effects."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['MKL_NUM_THREADS']='1'
from pathlib import Path
import sys
import zipfile
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.stats import t as student

OUT=Path(__file__).resolve().parent
sys.path.append(str(OUT.parent/'additive-transfer'))
from transfer import basis,knots,empirical,errors,AGE,LAG


def source():
    p=OUT/'input.csv.gz'
    if p.exists():
        return pd.read_csv(p)
    with zipfile.ZipFile(OUT.parents[1]/'work/three-wave-reserve/oswal.zip') as archive:
        assert archive.comment.decode()=='ce9208276dc2fdaad860911da74a393b44d459ad'
        name=next(k for k in archive.namelist() if k.endswith('/all_spans.csv.gz'))
        x=pd.read_csv(archive.open(name),compression='gzip')
    x=x[x.Experiment.isin(['eat2_wt_20c','eat2']) & x.food.eq('Live')].copy()
    assert x.Censored.eq(0).all() and x.status.eq(1).all() and x.temperature.eq(20).all()
    x['line']=np.where(x.control==1,'WT','eat2')
    x['batch']=x.Experiment.map({'eat2_wt_20c':'A','eat2':'B'})
    x=x.rename(columns={'slow_age':'B','expansion':'D','Device':'scanner','Plate.Name':'plate'})
    x=x[['batch','line','scanner','plate','e_wrm','B','D']]
    assert len(x)==3545 and x.e_wrm.is_unique and not x.isna().any().any()
    x.to_csv(p,index=False)
    return x


def fit(train,model,spec):
    """Same knots for both genotypes, and separate parameter blocks only as requested."""
    f=train[train.D>train.B]
    b=f.B.to_numpy()
    d=f.D.to_numpy()
    r=d-b
    fine=spec=='fine'
    ag=knots(np.arange(2 if fine else 4,33,2 if fine else 4),d)
    ug=knots(np.arange(1,13) if fine else [1,2,4,6,8,12],r)
    one=np.ones((len(f),1))
    blocks=[]; areas=[]; lower=[]; init=[]; terms=[]
    # Each nonnegative component uses linear ramps. The flexible sensitivity uses
    # nonnegative hat coefficients, with no monotonicity of the resulting function.
    flex=spec=='flexible'
    def add(kind,split,ev,ex,levels,initial):
        codes=f.line.to_numpy()
        for label in np.unique(codes) if split else ['all']:
            mask=(codes==label) if split else np.ones(len(f),bool)
            lo=len(init)
            blocks.append(ev*mask[:,None])
            areas.extend(ex[mask].sum(axis=0))
            lower.extend(levels)
            init.extend(initial)
            terms.append((kind,label,slice(lo,len(init))))
    onset=spec=='offset'
    sep_age=model in ('age','both')
    sep_lag=model in ('duration','both')
    if flex:
        aa=basis(d,ag,False,True)
        ax=basis(d,ag,True,True)-basis(b,ag,True,True)
        add('age_levels',sep_age,aa,ax,np.full(len(ag),1e-7),np.full(len(ag),.1))
    else:
        add('level',sep_age or onset,one,r[:,None],[1e-7],[.1])
        aa=basis(d,ag,False)[:,1:]
        ax=(basis(d,ag,True)-basis(b,ag,True))[:,1:]
        add('age_shape',sep_age,aa,ax,np.zeros(aa.shape[1]),np.full(aa.shape[1],.035))
    uu=basis(r,ug,False,flex)[:,1:]
    ux=basis(r,ug,True,flex)[:,1:]
    add('lag',sep_lag,uu,ux,np.zeros(uu.shape[1]),np.full(uu.shape[1],.035))
    X=np.column_stack(blocks)
    exposure=np.asarray(areas)
    def nll(v):
        h=X@v
        return ((exposure@v-np.log(h).sum())/len(f)+1e-7*(v@v),
                (exposure-(1/h)@X)/len(f)+2e-7*v)
    res=minimize(nll,init,jac=True,method='L-BFGS-B',bounds=[(z,None) for z in lower],
                 options={'maxiter':2400,'ftol':1e-12,'gtol':3e-7,'maxls':50})
    assert res.success,res.message
    def cumulative(x,axis,line):
        out=np.zeros_like(x,dtype=float)
        for kind,lab,sl in terms:
            if lab not in (line,'all'):
                continue
            co=res.x[sl]
            if axis=='age':
                if kind=='level': out+=co[0]*x
                if kind=='age_levels': out+=basis(x,ag,True,True)@co
                if kind=='age_shape': out+=basis(x,ag,True)[...,1:]@co
            elif kind=='lag':
                out+=basis(x,ug,True,flex)[...,1:]@co
        return out
    return cumulative


def make_model(train,model,spec):
    if model=='mutant_R':
        # Integer nanodays keep a death exactly at a grid boundary on the
        # same side for both comparisons R <= t-B and B+R <= t.
        ticks=lambda x: np.rint(x*1e9).astype('int64')
        sub=train[train.line=='eat2']
        r=np.maximum(0,ticks(sub.D.to_numpy())-ticks(sub.B.to_numpy()))
        return lambda b,u: empirical(r,ticks(u))+np.zeros_like(b)
    if model=='WT_only':
        train=train[train.line=='WT']
    cumul=fit(train,model,spec)
    q=(train.D<=train.B).mean()  # same pooled observation-atom for all nested models
    def survival(b,u,line='eat2'):
        ch=cumul(b+u,'age',line)-cumul(b,'age',line)+cumul(u,'lag',line)
        return (1-q)*np.exp(-np.maximum(ch,0))
    return survival


def agecurve(fn,b,ts):
    diff=np.asarray(ts)[:,None]-np.asarray(b)
    return np.where(diff<0,1.,fn(b,np.maximum(diff,0)))


def landmark(fn,b,donors):
    seen=b[b<=15.]
    tail=donors[donors>15.]
    val=agecurve(fn,seen,[20]).sum() if len(seen) else 0
    if len(seen)<len(b):
        assert len(tail)
        val+=(len(b)-len(seen))*agecurve(fn,tail,[20]).mean()
    return val/len(b)


def score(fn,test,donor_B):
    b=test.B.to_numpy()
    d=test.D.to_numpy()
    r=np.maximum(d-b,0)
    sd=agecurve(fn,b,AGE).mean(axis=1)
    indiv=fn(b,LAG[:,None])
    sr=indiv.mean(axis=1)
    truth_d=empirical(d,AGE)
    truth_r=empirical(r,LAG)
    s20=landmark(fn,b,donor_B)
    return dict(D_mae=errors(sd,truth_d,AGE),R_mae=errors(sr,truth_r,LAG),
                R_brier=np.trapezoid(np.mean((indiv-(r>LAG[:,None]))**2,axis=1),LAG)/15,
                S20_from15=s20,obs20=np.mean(d>20),landmark_error=abs(s20-np.mean(d>20))),sd,sr


def comparisons(data):
    # Descriptive, directly observable two-day risk difference at common age,
    # same duration band and same scanner. Use the same weights in both genotypes.
    out=[]
    for (batch,t,lo) in [(s,t,u) for s in ['A','B'] for t in (12,14,16,18) for u in (0,2)]:
        f=data[data.batch==batch].copy()
        f=f[(f.D>t)&((t-f.B)>=lo)&((t-f.B)<lo+2)]
        f['death']=f.D<=t+2
        tab=f.groupby(['scanner','line']).death.agg(['size','sum']).unstack('line')
        if not {'WT','eat2'}.issubset(tab['size'].columns):continue
        keep=tab['size'].min(axis=1,skipna=False)>=3
        ns=tab['size'][keep]; ds=tab['sum'][keep]
        if ns.empty: continue
        w=1/(1/ns.WT+1/ns.eat2)
        risks=(ds/ns).mul(w,axis=0).sum()/w.sum()
        out.append(dict(batch=batch,age=t,duration_lo=lo,scanners=len(ns),
                        n_WT=ns.WT.sum(),n_eat2=ns.eat2.sum(),risk_WT=risks.WT,
                        risk_eat2=risks.eat2,difference=risks.eat2-risks.WT))
    return out


def main():
    data=source()
    assert not (set(data[data.batch=='A'].scanner)&set(data[data.batch=='B'].scanner))
    specs=['primary','offset','flexible','fine']
    models=['shared','age','duration','both']
    scores=[]; curves=[]; gaps=[]; wt_scores=[]
    for trainbatch,targetbatch in [('A','A'),('B','B'),('A','B'),('B','A')]:
        target=data[(data.batch==targetbatch)&(data.line=='eat2')]
        cache={}
        for scanner,te in target.groupby('scanner'):
            tr=data[(data.batch==trainbatch)&(data.scanner!=scanner)]
            assert set(tr.scanner).isdisjoint(te.scanner) and set(tr.e_wrm).isdisjoint(te.e_wrm)
            for spec in specs:
                for model in models+(['WT_only','mutant_R'] if spec=='primary' else []):
                    key=spec,model,scanner if trainbatch==targetbatch else 'whole'
                    if key not in cache:
                        cache[key]=make_model(tr,model,spec)
                    fn=cache[key]
                    donor=tr[tr.line==('WT' if model=='WT_only' else 'eat2')].B.to_numpy()
                    row,sd,sr=score(fn,te,donor)
                    common=dict(train=trainbatch,test=targetbatch,scanner=scanner,spec=spec,model=model,n=len(te))
                    scores.append(dict(**common,**row))
                    wt=data[(data.batch==targetbatch)&(data.line=='WT')&(data.scanner==scanner)]
                    if len(wt) and model not in ['mutant_R']:
                        wt_fn=lambda b,u:fn(b,u,'WT')
                        wtrow,_,_=score(wt_fn,wt,tr[tr.line=='WT'].B.to_numpy())
                        wt_scores.append(dict(**(common|{'n':len(wt)}),**wtrow))
                    if spec=='primary':
                        for k,ts,pred,truth in [('D',AGE,sd,empirical(te.D,AGE)),
                                            ('R',LAG,sr,empirical((te.D-te.B).clip(lower=0),LAG))]:
                            curves.extend(dict(**common,clock=k,time=x,pred=y,obs=z)
                                          for x,y,z in zip(ts,pred,truth))
                    if trainbatch!=targetbatch and scanner==sorted(target.scanner.unique())[0] and model=='both':
                        for t in (12.,14.,16.,18.):
                            for u in (1.,3.):
                                b=np.array([t-u])
                                risk=lambda line: float((1-fn(b,np.array([u+2]),line)/fn(b,np.array([u]),line))[0])
                                gaps.append(dict(batch=trainbatch,spec=spec,age=t,duration=u,
                                                 WT=risk('WT'),eat2=risk('eat2')))
    s=pd.DataFrame(scores)
    s.to_csv(OUT/'folds.csv',index=False)
    s.groupby(['train','test','spec','model'])[['D_mae','R_mae','R_brier','landmark_error']].mean().to_csv(OUT/'summary.csv')
    pd.DataFrame(curves).to_csv(OUT/'curves.csv.gz',index=False)
    pd.DataFrame(comparisons(data)).to_csv(OUT/'matched-risks.csv',index=False)
    pd.DataFrame(gaps).to_csv(OUT/'standardized-risks.csv',index=False)
    pd.DataFrame(wt_scores).to_csv(OUT/'wildtype.csv',index=False)
    w=s[(s.train=='A')&(s.test=='B')&(s.spec=='primary')].pivot(index='scanner',columns='model',values='D_mae')
    contrasts=[]
    for lhs,rhs in [('duration','age'),('age','both'),('both','mutant_R'),('shared','age')]:
        dif=(w[lhs]-w[rhs])*100
        width=student.ppf(.975,len(dif)-1)*dif.std(ddof=1)/np.sqrt(len(dif))
        contrasts.append(dict(lhs=lhs,rhs=rhs,n=len(dif),mean_pp=dif.mean(),
                         lo=dif.mean()-width,hi=dif.mean()+width,positive=(dif>0).sum()))
    pd.DataFrame(contrasts).to_csv(OUT/'paired-external.csv',index=False)
    assert set(s[s.spec=='primary'].groupby(['train','test','model']).n.sum())=={578,737}


if __name__=='__main__':
    main()
