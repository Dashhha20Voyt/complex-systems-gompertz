"""Fit post-mobility hazards only on wild types; score frozen forecasts on mutants."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['MKL_NUM_THREADS']='1'
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.integrate import quad

OUT=Path(__file__).resolve().parent
AGE=np.arange(0.,30.01,.25)
LAG=np.arange(0.,15.01,.25)
GROUPS={'QZ414':'eat-2','QZ120':'daf-2','glp-1 Fed':'glp-1','MQ1333':'nuo-6','HT1593':'unc-119'}
NOMINAL={'eat2_wt_20c':20,'daf2_age1_25C':25,'wt_glp1_arrest_lifespan':20,
         'nuo6_hif1_21_to_27C':20,'stirred_lifespan':25,'UV20':20,'UV25':25}


def source():
    local=OUT/'input.csv.gz'
    f=pd.read_csv(local if local.exists() else OUT.parent/'mobility-landmark'/'input.csv.gz')
    f['series']=f.Experiment
    uv=f.Experiment=='four_temp_scaling'
    f.loc[uv,'series']='UV'+f.loc[uv,'group'].str[-2:]
    f['temp']=f.series.map(NOMINAL)
    assert f.temp.notna().all()
    return f


def basis(x,knots,integrated,flexible=False):
    """Intercept and capped linear ramps; in flexible mode return linear hat bases."""
    x=np.asarray(x)
    left=knots[:-1]
    widths=np.diff(knots)
    z=np.maximum(x[...,None]-left,0.)
    y=np.minimum(z,widths)
    ramps=(y*y/2/widths+z-y) if integrated else y/widths
    const=x if integrated else np.ones_like(x)
    out=np.concatenate((const[...,None],ramps),axis=-1)
    if flexible:
        out[...,:-1] -= out[...,1:].copy()
    return out


def knots(grid,data):
    # Freeze hazard beyond the last grid knot supported by 95% follow-up quantile.
    return np.asarray([0.]+[v for v in grid if v<=np.quantile(data,.95)])


def fit(train,model,age_grid,lag_grid):
    f=train[train.D>train.B].copy()
    flexible=model=='flexible'
    age_blocks={}
    duration_blocks={}
    designs=[]
    exposure=[]
    init=[]
    bounds=[]
    def append(block,exp,start,lower):
        begin=len(init)
        designs.append(block)
        exposure.extend(exp)
        init.extend(start)
        bounds.extend((x,None) for x in lower)
        return slice(begin,len(init))
    for k,sub in f.groupby('series'):
        mask=(f.series==k).to_numpy()
        kg=knots(age_grid,sub.D)
        if model=='lag_only':
            kg=np.array([0.])
        event=basis(sub.D,kg,False,flexible)
        area=(basis(sub.D,kg,True,flexible)-basis(sub.B,kg,True,flexible)).sum(axis=0)
        block=np.zeros((len(f),len(kg)))
        block[mask]=event
        initial=np.full(len(kg),.03 if not flexible else .2)
        initial[0]=.12
        lower=np.full(len(kg),1e-7 if flexible else 0.)
        lower[0]=1e-7
        age_blocks[k]=(kg,append(block,area,initial,lower))
    if model!='age_only':
        for key,sub in f.groupby('pool'):
            mask=(f.pool==key).to_numpy()
            remaining=(sub.D-sub.B).to_numpy()
            kg=knots(lag_grid,remaining)
            event=basis(remaining,kg,False,flexible)[:,1:]
            area=basis(remaining,kg,True,flexible)[:,1:].sum(axis=0)
            block=np.zeros((len(f),len(kg)-1))
            block[mask]=event
            sl=append(block,area,np.full(len(kg)-1,.03),np.zeros(len(kg)-1))
            duration_blocks[key]=(kg,sl)
    design=np.column_stack(designs)
    exposure=np.asarray(exposure)
    n=len(f)
    def obj(p):
        hazard=design@p
        val=(exposure@p-np.log(hazard).sum())/n+1e-7*p.dot(p)
        grad=(exposure-(1/hazard)@design)/n+2e-7*p
        return val,grad
    opt=minimize(obj,np.array(init),jac=True,method='L-BFGS-B',bounds=bounds,
                 options={'maxiter':2500,'ftol':1e-12,'gtol':3e-7,'maxls':50})
    if not opt.success:
        raise ValueError(opt.message)
    return age_blocks,duration_blocks,opt.x,flexible


def functions(fitted,series,pool):
    ages,lags,p,flex=fitted
    k,sl=ages[series]
    def A(x):
        return basis(x,k,True,flex)@p[sl]
    def P(x):
        if pool not in lags:
            return np.zeros_like(x)
        k,sl=lags[pool]
        return basis(x,k,True,flex)[...,1:]@p[sl]
    return A,P


def probabilities(b,A,P,atom):
    def conditional(u):
        return (1-atom)*np.exp(-np.maximum(0,A(b+u)-A(b)+P(u)))
    surv_r=conditional(LAG[:,None]).mean(axis=1)
    diff=AGE[:,None]-b
    surv_d=np.where(diff<0,1.,conditional(np.maximum(0,diff))).mean(axis=1)
    return surv_d,surv_r


def empirical(x,t):
    return 1-np.searchsorted(np.sort(x),t,side='right')/len(x)


def benchmark(train,b):
    r=np.maximum(0,(train.D-train.B).to_numpy())
    return empirical(r,AGE[:,None]-b).mean(axis=1),empirical(r,LAG)


def errors(estimated,observed,grid):
    return np.trapezoid(np.abs(estimated-observed),grid)/grid[-1]


def plans(controls,series,device):
    same=controls[controls.series==series]
    available=controls[controls.scanner!=device].copy()
    isolated=(available.series==series).any()
    if not isolated:
        available=pd.concat([available,same],ignore_index=True)
    matched=available[available.series==series]
    temp=available[available.temp==NOMINAL[series]].copy()
    return matched,temp,available,isolated


def main():
    data=source()
    targets=data[data.group.isin(GROUPS)]
    controls=data[~data.group.isin(GROUPS)]
    assert len(targets)==2012 and targets.e_wrm.is_unique
    assert set(controls.e_wrm).isdisjoint(targets.e_wrm)
    rows,curves,pieces,checks=[],[],[],[]
    cache={}
    age_grid=np.arange(4.,33.,4.)
    lag_grid=[1.,2.,4.,6.,8.,12.]
    for (group,dev),test in targets.groupby(['group','scanner']):
        series=test.series.iloc[0]
        matched,temp,all_wt,isolated=plans(controls,series,dev)
        b=test.B.to_numpy()
        d=test.D.to_numpy()
        od,orr=empirical(d,AGE),empirical(np.maximum(0,d-b),LAG)
        q=(matched.D<=matched.B).mean()
        config=[('empirical',matched,None),('age_only',matched,'age_only'),
                ('lag_only',matched,'lag_only'),('paired',matched,'mono'),
                ('temperature',temp,'mono'),('all_temperatures',all_wt,'mono'),
                ('temperature_flexible',temp,'flexible'),('temperature_finer',temp,'mono')]
        common=dict(mutant=GROUPS[group],series=series,scanner=dev,n=len(test),
                    independent_scanner=isolated,matched_wt=len(matched),
                    B_outside_WT=np.mean((b<matched.B.min())|(b>matched.B.max())))
        for label,train,model in config:
            if model is None:
                sd,sr=benchmark(train,b)
            else:
                g=train.assign(pool='shared')
                ag,lg=(np.arange(2.,33.,2.),np.arange(1.,13.)) if label=='temperature_finer' else (age_grid,lag_grid)
                # The same control pool and holdout define exactly the same fit across targets.
                key=(label,dev,tuple(sorted(g.series.unique())),len(g),isolated)
                if key not in cache:
                    cache[key]=fit(g,model,ag,lg)
                A,P=functions(cache[key],series,'shared')
                sd,sr=probabilities(b,A,P,q)
                for day in [0.,1.,2.,4.,6.,8.,12.,16.,20.,24.,28.]:
                    h=1e-5
                    pieces.append(dict(**common,model=label,time=day,
                        age_component=float((A(day+h)-A(day))/h),
                        duration_component=float((P(day+h)-P(day))/h)))
            if label in ['empirical','temperature']:
                overlap=test[test.B.between(matched.B.min(),matched.B.max())]
                same_control=controls[(controls.series==series)&(controls.scanner==dev)]
                checks_to_run=[('mutant_in_WT_range',overlap)]
                if isolated:
                    checks_to_run.append(('held_out_WT',same_control))
                for kind,subset in checks_to_run:
                    if not len(subset):
                        continue
                    assert set(train.e_wrm).isdisjoint(subset.e_wrm)
                    bb=subset.B.to_numpy()
                    out=benchmark(matched,bb) if label=='empirical' else probabilities(bb,A,P,q)
                    obs=[empirical(subset.D,AGE),empirical(np.maximum(0,subset.D-bb),LAG)]
                    checks.append(dict(mutant=GROUPS[group],scanner=dev,kind=kind,model=label,
                                       n=len(bb),D_mae=errors(out[0],obs[0],AGE),
                                       R_mae=errors(out[1],obs[1],LAG)))
            for pred in (sd,sr):
                assert (np.diff(pred)<1e-8).all() and (pred>=0).all() and (pred<=1+1e-10).all()
            rows.append(dict(**common,model=label,train_n=len(train),donor_atom=q,
                    D_mae=errors(sd,od,AGE),R_mae=errors(sr,orr,LAG),
                    R_rmst15=np.trapezoid(sr,LAG),obs_R_rmst15=np.trapezoid(orr,LAG),
                    S20=sd[80],obs_S20=od[80]))
            for clock,ts,pred,obs in [('D',AGE,sd,od),('R',LAG,sr,orr)]:
                curves.extend(dict(mutant=GROUPS[group],scanner=dev,n=len(test),model=label,
                                   clock=clock,time=t,predicted=y,observed=z) for t,y,z in zip(ts,pred,obs))
    df=pd.DataFrame(rows)
    df.to_csv(OUT/'folds.csv',index=False)
    df.groupby(['mutant','model'])[['D_mae','R_mae','R_rmst15','obs_R_rmst15']].mean().to_csv(OUT/'summary.csv')
    pd.DataFrame(curves).to_csv(OUT/'curves.csv.gz',index=False)
    pd.DataFrame(pieces).to_csv(OUT/'components.csv.gz',index=False)
    pd.DataFrame(checks).to_csv(OUT/'support-and-wildtype.csv',index=False)


def frailty():
    # Independent conditional on a common Gamma(2,rate=2) frailty.
    # p(B in db,D>t) has density proportional to lambda_B(b)/(2+H_B(b)+H_D(t))**3.
    def average(lo,hi,clock,k):
        def weight(b,t):
            return .02*b/(k+.01*b*b+.004*t*t)**(k+1)
        def risk(b,t):
            v=k+.01*b*b+.004*t*t
            return 1-(v/(v+.004*((t+2)**2-t**2)))**(k+1)
        return (quad(lambda b: weight(b,clock(b))*risk(b,clock(b)),lo,hi)[0]/
                quad(lambda b: weight(b,clock(b)),lo,hi)[0])
    theoretical=[]
    for k in [2,3,4,8]:
        r=[average(lo,hi,clock,k) for lo,hi,clock in
           [(9,14,lambda b:14),(0,9,lambda b:14),(5,8,lambda b:b+2),(12,16,lambda b:b+2)]]
        theoretical.append(dict(k=k,recent=r[0],early=r[1],young=r[2],old=r[3]))
        if k==4:
            assert r[1]>r[0] and r[3]>r[2]
    pd.DataFrame(theoretical).to_csv(OUT/'frailty.csv',index=False)
    # Constant conditional rates test both axes of integration and the atom at B.
    b=np.array([1.,2.])
    sd,sr=probabilities(b,lambda x: .2*x,lambda x:.1*x,.05)
    assert np.allclose(sr,.95*np.exp(-.3*LAG))
    assert np.isclose(sd[8],.95*(1+np.exp(-.3))/2)
    x=np.array([.2,1.3,5.])
    for flex in [False,True]:
        k=np.array([0.,1.,4.])
        assert np.allclose((basis(x+1e-6,k,True,flex)-basis(x,k,True,flex))/1e-6,
                           basis(x,k,False,flex),atol=2e-6)


if __name__=='__main__':
    frailty()
    main()
