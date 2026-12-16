"""Sharp bounds for the composition contrast from an external partial order of risks."""
import numpy as np
import pandas as pd
from scipy.optimize import linprog
from transfer import OUT,OLD,matrices

def bound(v,donor,tol=.01):
    a=[]
    for i in range(len(v)):
        for j in range(len(v)):
            if donor[j]-donor[i]>tol+1e-10:
                row=np.zeros(len(v));row[i]=1;row[j]=-1;a.append(row)
    kw=dict(A_ub=np.stack(a) if a else None,b_ub=np.zeros(len(a)) if a else None,bounds=(0,1),method='highs')
    low,neg_high=[linprog(obj,**kw) for obj in [v,-v]]
    assert low.success and neg_high.success
    lo,hi=low.fun,-neg_high.fun
    assert lo<1e-8 and hi> -1e-8
    if hi-lo<1e-8:label='zero'
    elif lo>=-1e-8:label='nondecreasing'
    elif hi<=1e-8:label='nonincreasing'
    else:label='ambiguous'
    return lo,hi,label

def main():
    db={r['id']:r for r in matrices.load('plant')};rows=[]
    for r in pd.read_csv(OLD/'matrix_sites.csv').itertuples():
        src=db[r.start_id];donors=np.mean([db[int(i)]['d'] for i in str(r.donor_ids).split('|')],axis=0)
        first,second=[db[int(i)] for i in r.test_ids.split('|')]
        w=src['reproductive'].astype(float);w/=sum(w)
        # Forecast composition from early local survivor transitions and external survival.
        use=(w>0)&(donors<1-1e-12)
        pred=src['p'][:,use]@(w[use]*(1-donors[use]));pred/=pred.sum()
        obs=first['u'][:,w>0]@w[w>0];obs/=obs.sum()
        for mode,mix in [('forecast',pred),('observed_mix',obs)]:
            mask=(mix>1e-12)|(w>1e-12);delta=(mix-w)[mask];d=donors[mask]
            assert abs(sum(delta))<1e-8
            for gap in [0,.01,.05]:
                lo,hi,label=bound(delta,d,gap)
                rows.append(dict(species=r.species,site=r.site,mode=mode,gap=gap,lower=lo,upper=hi,certificate=label,
                            observed_composition=r.stage_component,total=r.observed))
    result=pd.DataFrame(rows);result.to_csv(OUT/'order_certificates.csv',index=False)
    df=result.query("mode=='forecast' and gap==.01").copy()
    df['outcome']=np.select([df.observed_composition>.0100000001,df.observed_composition<-.0100000001],['up','down'],'within')
    print(pd.crosstab(df.certificate,df.outcome).to_string())

if __name__=='__main__':main()
