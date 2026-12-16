"""Transfer a one-parameter post-marker hazard between groups without using test deaths."""
from pathlib import Path
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['MKL_NUM_THREADS']='1'
import sys, zipfile
import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar
from scipy.stats import t as student

OUT=Path(__file__).resolve().parent
sys.path.append(str(OUT.parent/'additive-transfer'))
from transfer import fit,basis,empirical,errors,AGE,LAG

GROUPS={'QZ414':'eat-2 A','eat-2 Fed':'eat-2 B','QZ120':'daf-2','glp-1 Fed':'glp-1',
        'MQ1333':'nuo-6','HT1593':'unc-119'}


def source():
    file=OUT/'worms.csv.gz'
    if file.exists():return pd.read_csv(file)
    with zipfile.ZipFile(OUT.parents[1]/'work/three-wave-reserve/oswal.zip') as archive:
        assert archive.comment.decode()=='ce9208276dc2fdaad860911da74a393b44d459ad'
        path=next(p for p in archive.namelist() if p.endswith('/all_spans.csv.gz'))
        x=pd.read_csv(archive.open(path),compression='gzip')
    lookup=x[x.group.isin(GROUPS)].set_index('Experiment').group.map(GROUPS).to_dict()
    f=x[x.Experiment.isin(lookup)&((x.control==1)|x.group.isin(GROUPS))].copy()
    assert f.Censored.eq(0).all() and f.status.eq(1).all() and f.e_wrm.is_unique
    f['label']=f.Experiment.map(lookup)
    f['mutant']=f.group.isin(GROUPS).astype(int)
    f=f.rename(columns={'slow_age':'B','movement_cessation':'M','expansion':'D','Device':'scanner','Plate.Name':'plate'})
    f=f[['label','mutant','scanner','plate','e_wrm','B','M','D']]
    assert sum(f.mutant)==2749
    f.to_csv(file,index=False)
    return f


class Reference:
    def __init__(self,wt,spec='mono'):
        x=wt.assign(series='wt',pool='wt')
        ag,ug=(np.arange(2,33,2),np.arange(1,13)) if spec=='fine' else (np.arange(4,33,4),[1,2,4,6,8,12])
        ages,lags,p,self.flex=fit(x,'mono' if spec=='fine' else spec,ag,ug)
        self.q=(x.D<=x.B).mean()
        self.ka,sl=ages['wt']
        self.a=p[sl]
        self.ku,sl=lags['wt']
        self.u=np.r_[0.,p[sl]]

    def hazard(self,b,r):
        return (np.interp(b+r,self.ka,self.a if self.flex else np.cumsum(self.a))+
                np.interp(r,self.ku,self.u if self.flex else np.cumsum(self.u)))

    def H(self,b,r):
        return ((basis(b+r,self.ka,True,self.flex)-basis(b,self.ka,True,self.flex))@self.a+
                 basis(r,self.ku,True,self.flex)@self.u)

    def onset(self,b,delta):
        # A nondecreasing hazard crosses -delta at most once.
        upper=float(max(self.ku[-1],self.ka[-1])+1.)
        lo=np.zeros_like(b)
        hi=np.full_like(b,upper)
        for _ in range(34):
            mid=(lo+hi)/2
            neg=self.hazard(b,mid)+delta<0
            lo=np.where(neg,mid,lo)
            hi=np.where(neg,hi,mid)
        return np.where(self.hazard(b,0)+delta>=0,0.,np.where(self.hazard(b,upper)+delta<=0,np.inf,hi))

    def H_shift(self,b,r,delta):
        if delta>=0:return self.H(b,r)+delta*r
        start=np.minimum(self.onset(b,delta),r)
        return np.maximum(0,self.H(b,r)-self.H(b,start)+delta*(r-start))


def estimate(ref,mut):
    p=mut[mut.D>mut.B]
    b=p.B.to_numpy()
    r=(p.D-p.B).to_numpy()
    H=ref.H(b,r)
    theta=len(r)/H.sum()
    h=ref.hazard(b,r)
    def loss(delta):
        return np.sum(ref.H_shift(b,r,delta)-np.log(h+delta))
    opt=minimize_scalar(loss,bounds=(-float(h.min())+1e-10,max(3.,2/np.mean(r))),
                        method='bounded',options={'xatol':1e-9})
    assert opt.success
    amounts=[]
    for lo,hi in [(0,2),(2,4),(4,np.inf)]:
        exposure=(ref.H(b,np.minimum(r,hi))-ref.H(b,np.minimum(r,lo))).sum()
        events=np.sum((r>lo)&(r<=hi))
        amounts.append((events,exposure,events/exposure if exposure else np.nan))
    assert np.isclose(sum(row[1] for row in amounts),H.sum())
    return dict(theta=theta,delta=opt.x,segments=amounts)


def curves(ref,params,method,train,b):
    b=np.asarray(b)
    if method=='empirical':
        ticks=lambda x:np.rint(np.asarray(x)*1e9).astype('int64')
        measured=np.maximum(0,ticks(train.D)-ticks(train.B))
    def survival(u):
        if method=='empirical':
            return empirical(measured,ticks(u))*np.ones_like(b)
        if method=='offset':
            h=ref.H_shift(b,u,params['delta'])
        elif method=='three_factors':
            h=0.
            for seg,(lo,hi) in zip(params['segments'],[(0,2),(2,4),(4,np.inf)]):
                mult=seg[2] if np.isfinite(seg[2]) else params['theta']
                h+=mult*(ref.H(b,np.minimum(u,hi))-ref.H(b,np.minimum(u,lo)))
        else:
            h=ref.H(b,u)*({'unit':1.,'fixed_032':.32}.get(method,params['theta']))
        return (1-ref.q)*np.exp(-h)
    gap=AGE[:,None]-b
    sd=np.where(gap<0,1.,survival(np.maximum(0,gap))).mean(axis=1)
    sr=survival(LAG[:,None])
    return sd,sr


def score(ref,params,method,train,test):
    sd,sr=curves(ref,params,method,train,test.B)
    d=test.D.to_numpy()
    r=np.maximum(0,d-test.B.to_numpy())
    assert (np.diff(sd)<=1e-8).all() and (np.diff(sr,axis=0)<=1e-8).all()
    return dict(D_mae=errors(sd,empirical(d,AGE),AGE),R_mae=errors(sr.mean(axis=1),empirical(r,LAG),LAG),
                R_brier=np.trapezoid(np.mean((sr-(r>LAG[:,None]))**2,axis=1),LAG)/15)


def metrics(w,m):
    cv=lambda b:b.std(ddof=1)/b.mean()
    return np.log(cv(m.B)/cv(w.B)),np.log(m.B.mean()/w.B.mean())


def main():
    data=source()
    base={k:(x[x.mutant==0],x[x.mutant==1]) for k,x in data.groupby('label')}
    refs={k:Reference(w) for k,(w,m) in base.items()}
    allpar={k:estimate(refs[k],m) for k,(w,m) in base.items()}
    pars=[]
    for k,(w,m) in base.items():
        par=allpar[k]
        cv,mean=metrics(w,m)
        pars.append(dict(label=k,wt=len(w),mutant=len(m),theta=par['theta'],delta=par['delta'],
                    log_CV_ratio=cv,log_mean_ratio=mean,**{f'theta_{j}':a[2] for j,a in enumerate(par['segments'])},
                    **{f'events_{j}':a[0] for j,a in enumerate(par['segments'])}))
    df=pd.DataFrame(pars).set_index('label')
    df.to_csv(OUT/'parameters.csv')
    scores=[]
    methods=['unit','ph','offset','empirical','three_factors']
    for label,(wt,mut) in base.items():
        cluster='scanner' if mut.scanner.nunique()>1 else 'plate'
        for tag,test in mut.groupby(cluster):
            train=mut[mut[cluster]!=tag]
            wr=wt[wt[cluster]!=tag]
            assert len(train) and len(wr)
            ref=Reference(wr)
            par=estimate(ref,train)
            for model in methods:
                scores.append(dict(design='within',label=label,fold=tag,unit=cluster,n=len(test),
                                   model=model,theta_train=par['theta'],**score(ref,par,model,train,test)))
    external=[]
    for src,dst in [('eat-2 A','eat-2 B'),('eat-2 B','eat-2 A')]:
        wt,mut=base[dst]
        for tag,test in mut.groupby('scanner'):
            modes={'WT_other_target':wt[wt.scanner!=tag],'WT_source':base[src][0],
                   'WT_same_target':wt[wt.scanner==tag]}
            for mode,w in modes.items():
                if w.empty:continue
                ref=refs[src] if mode=='WT_source' else Reference(w)
                for method in methods+['fixed_032']:
                    external.append(dict(source=src,target=dst,base=mode,fold=tag,n=len(test),model=method,
                            **score(ref,allpar[src],method,base[src][1],test)))
    pd.DataFrame(scores).to_csv(OUT/'within.csv',index=False)
    ex=pd.DataFrame(external)
    ex.to_csv(OUT/'between.csv',index=False)
    # A leave-one-genotype-out predictor of level using B only in the target genotype.
    # Use one independent record per training genotype, retaining A for eat-2.
    predictions=[]
    for target,(wt,mut) in base.items():
        others=df.drop(index=['eat-2 B'])
        others=others.drop(index='eat-2 A' if target=='eat-2 B' else target)
        y=np.log(others.theta.to_numpy())
        cv,mean=metrics(wt,mut)
        estimates={'unit':1.,'geometric_mean':np.exp(y.mean())}
        for name,val in [('log_CV_ratio',cv),('log_mean_ratio',mean)]:
            beta=np.polyfit(others[name],y,1)
            estimates[name]=np.exp(np.polyval(beta,val))
        for method,theta in estimates.items():
            ref=refs[target]
            for tag,test in mut.groupby('scanner'):
                predictions.append(dict(label=target,model=method,theta=theta,fold=tag,n=len(test),
                        **score(ref,{'theta':theta},'ph',None,test)))
    pd.DataFrame(predictions).to_csv(OUT/'new-genotype.csv',index=False)
    # Cross-cohort paired uncertainty, conditional on the fitted source model.
    tab=ex[(ex.source=='eat-2 A')&(ex.base=='WT_other_target')].pivot(index='fold',columns='model',values='D_mae')
    dif=100*(tab.ph-tab.empirical)
    width=student.ppf(.975,len(dif)-1)*dif.std(ddof=1)/np.sqrt(len(dif))
    print('PH minus empirical, pp:',dif.mean(),(dif.mean()-width,dif.mean()+width))


if __name__=='__main__':main()
