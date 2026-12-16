"""Post-score diagnostics, no parameter is fed back to the forecasts."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from prepare import OUT,MOUSE,HUMAN
from predict import theta_for
from network import K,hit,soft

def project(g,y,kind):
    # Rate at median age is exp(intercept). Integrate each candidate over the actual interval.
    a=g.age.to_numpy(float)
    t=g.dt.to_numpy(float)
    m=np.median(a)
    def loss(v):
        scale=np.exp(v[0])
        b=v[1] if len(v)>1 else 0
        if kind=='constant':H=scale*t
        elif kind=='exponential':
            H=scale*np.exp(np.clip(b*(a/m-1),-70,70))*t
            if abs(b)>1e-10:H*=np.expm1(b*t/m)/(b*t/m)
        else:
            k=1+b
            H=scale*m*(a/m)**k*np.expm1(k*np.log1p(t/a))/k
        H=H.clip(1e-15,1e15)
        return np.sum((1-y)*H-y*np.log(-np.expm1(-H)))
    init=[np.log(max(.000001,y.mean())/t.mean())]
    bounds=[(-24,5)]
    if kind!='constant':
        init.append(0.)
        bounds.append((-8,8) if kind=='exponential' else (-.999,8))
    fit=minimize(loss,init,method='L-BFGS-B',bounds=bounds,options={'ftol':1e-12})
    return dict(loss=fit.fun,criterion=2*fit.fun+2*len(init),intercept=fit.x[0],
                slope=fit.x[-1] if len(init)>1 else 0.,age_scale=m,converged=fit.success)

def shape(t):
    rows=[];states=[]
    for sp,a in t.groupby('species'):
        for z in range(8):
            states.append(dict(species=sp,state=z,baseline=int(a.z.eq(z).sum())))
        g=a.dropna(subset=['y'])
        for target in ['y','hit3_net','species_net','kingdom_net']:
            for kind in ['constant','exponential','power']:
                result=project(g,g[target].to_numpy(),kind)
                rows.append(dict(species=sp,target=target,kind=kind,**result))
    d=pd.DataFrame(rows)
    d['delta']=d.criterion-d.groupby(['species','target']).criterion.transform('min')
    d.to_csv(OUT/'shape.csv',index=False)
    pd.DataFrame(states).to_csv(OUT/'states.csv',index=False)
    print(d[(d.target=='y')&(d.delta<2)].groupby('species').kind.agg(list).to_string())

def horizons(folder,t):
    # Rebuild the same baseline order, add documented subsequent living visits as evidence.
    from prepare import mouse,human
    import io,zipfile
    mice,_=mouse(folder)
    import rdata
    with zipfile.ZipFile(folder/'mouse12b.zip') as ar:
        a=rdata.read_rda(io.BytesIO(ar.read(next(f for f in ar.namelist() if f.endswith('RData')))))['merged_dat']
    ids='mouse/'+a.data_type.astype(str)+'/'+a['Mouse.ID'].astype(str)
    mice=mice.copy()
    mice['last']=mice.id.map(a.age_assess.groupby(ids).max())-mice.age_assess
    patients,_=human(folder)
    params=pd.read_csv(OUT/'transfer_parameters.csv')
    rates=pd.read_csv(OUT/'rates.csv').set_index('species')
    rows=[]
    for sp,base,days in [(MOUSE,mice,[30,90,180,365]),(HUMAN,patients,[365,730,1461,2192])]:
        test=t[t.species==sp]
        g=base[base.cluster.isin(test.cluster)].copy()
        assert np.allclose(g.age,test.age) and np.array_equal(g.z,test.z)
        theta=theta_for(rates.loc[sp],'net')
        pars=params[(params.target==sp)&(params.model=='net')&(params['mode']=='species')].iloc[0]
        for day in days:
            g['dt']=day/365.25
            if sp==MOUSE:
                y=np.where(g.time2death.ge(0),g.time2death.le(day).astype(float),np.nan)
                y=np.where(np.isnan(y)&g.time2death.isna()&g['last'].gt(day),0.,y)
            else:
                y=np.where(g.futime>day,0.,np.where(g.status.eq(2),1.,np.nan))
            known=np.isfinite(y)
            for model,pred in [('hit3',hit(theta,g,3)),('transfer',soft(theta,g,pars.logc,pars.b))]:
                valid=known&(g.z.to_numpy()!=7)
                rows.append(dict(species=sp,days=day,model=model,n=len(g),known=known.sum(),
                    observed=np.nanmean(y),pred_known=pred[known].mean(),pred_all=pred.mean(),
                    possible_lo=np.nansum(y)/len(g),possible_hi=(np.nansum(y)+(~known).sum())/len(g),
                    outside=valid.sum(),obs_outside=y[valid].mean(),pred_outside=pred[valid].mean()))
    d=pd.DataFrame(rows)
    d.to_csv(OUT/'horizons.csv',index=False)
    print(d.round(4).to_string(index=False))

if __name__=='__main__':
    folder=Path(sys.argv[1])
    t=pd.read_csv(folder/'frozen23.csv').set_index('row').join(pd.read_csv(folder/'outcomes23.csv'))
    shape(t)
    horizons(folder,t)

