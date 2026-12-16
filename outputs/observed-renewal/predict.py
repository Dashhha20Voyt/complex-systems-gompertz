"""Freeze predictions before scoring. The transfer loss uses only donor calibration deaths."""
import os
for var in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:os.environ[var]='1'
from pathlib import Path
import hashlib,sys
import numpy as np
import pandas as pd
from network import K,names,generator,soft,hit
from prepare import OUT,MOUSE,HUMAN

def kingdom(sp):return 'animal' if sp in [MOUSE,HUMAN] else 'plant'

def grid(model):
    logc=np.arange(-9,2.01,.25)
    b={'scale':[0.],'age':np.arange(-2,2.01,.125)}.get(model,np.arange(0,8.01,.25))
    return np.array([(l,s) for l in logc for s in b])

def logloss(p,y):
    p=p.clip(1e-14,1-1e-14)
    return -(y*np.log(p)+(1-y)*np.log1p(-p)).mean(axis=1)

def theta_for(row,model):
    if model=='ind':return row[['ind_'+s for s in names[:6]]].to_numpy(float)
    return row[names].to_numpy(float)

def predict_grid(data,theta,model,params):
    scale=theta[:3].mean()
    t,ix=np.unique(data.dt.to_numpy(),return_inverse=True)
    z=data.z.to_numpy()
    rate=scale*np.exp(params[:,0,None])
    b=params[:,1,None]
    if model in ['scale','age']:
        return -np.expm1(-rate*data.dt.to_numpy()*data.relative.to_numpy()**b)
    q=generator(theta)
    rates=rate*np.exp(b*K/3)
    killed=q[None,:,:]-np.eye(8)[None,:,:]*rates[:,:,None]
    val,V=np.linalg.eig(killed)
    inv=np.linalg.inv(V)
    coeff=V*inv.sum(axis=2)[:,None,:]
    surv=(np.exp(val[:,None,:]*t[None,:,None])@coeff.transpose(0,2,1)).real
    pred=1-surv[:,ix,z]
    for j in np.flatnonzero(np.linalg.cond(V)>1e8):
        pred[j]=soft(theta,data,*params[j])
    assert np.isfinite(pred).all() and pred.min()>-1e-6 and pred.max()<1.000001
    return pred.clip(0,1)

def main(folder):
    base=pd.read_csv(folder/'base23.csv')
    rates=pd.read_csv(OUT/'rates.csv').set_index('species')
    train=base[base.train].copy()
    # Discard evaluation outcomes immediately. Only donor losses are combined below.
    train['y']=pd.read_csv(folder/'outcomes23.csv',usecols=['y']).loc[train.index,'y']
    test=base[~base.train].copy()
    for sp,t in train.groupby('species'):
        quart=t.age.quantile([.25,.5,.75]).to_numpy()
        for a in (train,test):
            idx=a.species.eq(sp)
            a.loc[idx,'relative']=a.loc[idx,'age']/quart[1]
            a.loc[idx,'quartile']=np.searchsorted(quart,a.loc[idx,'age'],side='left')+1
        g=test[test.species==sp]
        for model in ['net','ind']:
            theta=theta_for(rates.loc[sp],model)
            for k in (2,3):
                test.loc[g.index,f'hit{k}_{model}']=hit(theta,g,k)
    details=[]
    for model in ['net','ind','scale','age']:
        params=grid(model)
        losses={}
        for sp,g in train.dropna(subset=['y']).groupby('species'):
            theta=theta_for(rates.loc[sp],model)
            chunks=[]
            for ix in range(0,len(params),40):
                p=predict_grid(g,theta,model,params[ix:ix+40])
                chunks.append(logloss(p,g.y.to_numpy()))
            losses[sp]=np.concatenate(chunks)
        for sp,g in test.groupby('species'):
            theta=theta_for(rates.loc[sp],model)
            for mode in ['species','kingdom']:
                donors=[s for s in losses if s!=sp and (mode=='species' or kingdom(s)!=kingdom(sp))]
                assert sp not in donors
                if mode=='kingdom':assert all(kingdom(s)!=kingdom(sp) for s in donors)
                costs=np.mean([losses[s] for s in donors],axis=0)
                par=params[np.argmin(costs)]
                p=predict_grid(g,theta,model,par[None,:])[0]
                if model in ['net','ind']:assert np.max(abs(p-soft(theta,g,*par)))<1e-7
                test.loc[g.index,mode+'_'+model]=p
                details.append(dict(target=sp,mode=mode,model=model,logc=par[0],b=par[1],
                    n_donors=len(donors),donors=' | '.join(donors),train_loss=costs.min()))
        print(model,flush=True)
    pd.DataFrame(details).to_csv(OUT/'transfer_parameters.csv',index=False)
    file=folder/'frozen23.csv'
    test.to_csv(file,index_label='row')
    (OUT/'prediction.sha256').write_text(hashlib.sha256(file.read_bytes()).hexdigest()+'  frozen23.csv\n')
if __name__=='__main__':main(Path(sys.argv[1]))

