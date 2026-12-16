import panels as P
from shared import *
import pandas as pd
D=P.D;C=P.C
old=pd.read_csv(D/'old_rates.csv',dtype={'fold':str})
rates=[];out=[];labels=[];scores=[]
def xyz(g):return tuple(g[k].to_numpy(float) for k in ['x','end','dt'])
def run(sp,model,kind,pairs,test,power=1):
    pairs=pairs[pairs.x.gt(0)&pairs.end.gt(0)]
    print(sp,flush=True)
    for fold,h in test.groupby('fold'):
        g=pairs[pairs.fold!=fold];u=pairs[pairs.fold==fold]
        assert set(g.cluster).isdisjoint(h.cluster)
        base=old[(old.species==sp)&(old.model==model)&(old.fold==str(fold))].iloc[0]
        assert len(g)==base.n
        for s in [.5,.1]:
            z=fit(kind,*xyz(g),s,base.a,base.b)
            key=dict(species=sp,model=model,fold=fold,retention=s)
            rates.append(dict(**key,n=len(g),**z))
            ll=density(kind,*xyz(u),s)
            for mode in ['base','individual','shared']:
                a,b,p=(base.a,base.b,0) if mode=='base' else (z['a'],z['b'],z['p'])
                scores.append(dict(**key,mode=mode,n=len(u),ll=ll(a,b,p,mode).sum()))
                for time,j in h.groupby('time'):
                    steps=int(time) if model in ['area','rosettes'] else 1
                    pred=risk(kind,j.x.to_numpy(),j.dt.to_numpy()/steps,steps,a,b,p,s,mode)
                    assert np.all((pred>=0)&(pred<=1+1e-10))
                    out.append(j[['cluster','id','group','time','age','x','dt']].assign(**key,mode=mode,pred=pred))
                    labels.append(j[['y','alt']])
P.run=run
P.plants();P.coral();P.ants();P.trees()
pd.DataFrame(rates).to_csv(D/'gate_rates.csv',index=False)
pd.DataFrame(scores).to_csv(D/'transition_scores.csv',index=False)
pd.concat(out,ignore_index=True).to_csv(C/'pred27.csv',index=False)
pd.concat(labels,ignore_index=True).to_csv(C/'labels27.csv',index=False)

