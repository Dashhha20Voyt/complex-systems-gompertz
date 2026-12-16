"""Age patterns across every mixture of the admissible starting stages."""
from pathlib import Path
import json
from itertools import combinations
import numpy as np
import pandas as pd
from scipy.optimize import brentq

D=Path(__file__).resolve().parent
tol=1e-11
def annual(a,b):
    # a and b are conditional one- and two-year survival, indexed by initial stage.
    # After updating the mixing weights to the current survivors, both are linear.
    gain=a*a-b
    # h_next >= h_now iff b <= a^2. The maximum of a^2-b is at a vertex.
    down=gain.max()<=tol
    up=gain.min()>=-tol
    pure_up=up
    low=high=np.nan
    ok=(a.min()>0 and b.min()>0 and a.max()<np.exp(-1e-8) and (b/a).max()<np.exp(-1e-8))
    if ok:
        ratios=np.log(b/a)/np.log(a)
        low=ratios.min()
        high=ratios.max()
    for i,j in combinations(range(len(a)),2):
        A,B=a[i],b[i]
        da,db=a[j]-A,b[j]-B
        if da:
            t=np.clip((db-2*A*da)/(2*da*da),0,1)
            up=up and (A+t*da)**2-(B+t*db)>=-tol
        if ok:
            # R=log(b)/log(a)-1. Derivative sign is that of g.
            # g'=da*db*log(a/b). For opposite increments g has constant sign.
            def g(t):
                x,y=A+t*da,B+t*db
                return db*x*np.log(x)-da*y*np.log(y)
            if da*db>0 and g(0)<0<g(1):
                t=brentq(g,0,1)
                x,y=A+t*da,B+t*db
                low=min(low,np.log(y/x)/np.log(x))
            # Independent verification on a grid.
            w=np.linspace(0,1,51)
            x=(1-w)*A+w*a[j]
            y=(1-w)*B+w*b[j]
            values=np.log(y/x)/np.log(x)
            assert values.min()>=low*(1-2e-6) and values.max()<=high*(1+2e-6)
    return bool(up),bool(down),bool(pure_up),low,high

def classify(row):
    S=np.asarray(json.loads(row.survival))
    assert S.shape==(7,row.n) and (S[:-1]>0).all()
    assert (np.diff(S,axis=0)<=1e-12).all()
    steps=[annual(S[i+1]/S[i],S[i+2]/S[i]) for i in range(5)]
    up,down,pure=map(all,zip(*(t[:3] for t in steps)))
    pattern='flat' if up and down else 'up' if up else 'down' if down else 'other'
    lo=np.log(np.min([t[3] for t in steps]))
    hi=np.log(np.max([t[4] for t in steps]))
    # Largest fall in annual conditional death probability, over all mixtures and years.
    # On a chord y=m*x+c maximize y/x-x=m+c/x-x.
    fall=-np.inf
    for i in range(5):
        x,y=S[i+1]/S[i],S[i+2]/S[i]
        fall=max(fall,np.max(y/x-x))
        for j,k in combinations(range(row.n),2):
            if x[j]==x[k]:
                continue
            m=(y[j]-y[k])/(x[j]-x[k])
            c=y[j]-m*x[j]
            if c<0 and min(x[j],x[k])<np.sqrt(-c)<max(x[j],x[k]):
                fall=max(fall,m-2*np.sqrt(-c))
    return dict(db=row.db,id=row.id,species=row.species,n=row.n,form=row.form,
                min_final=S[-1].min(),excess=row.excess,pattern=pattern,
                pure_up=pure,masked=pure and not up,lo=lo,hi=hi,max_fall=fall)

if __name__=='__main__':
    data=pd.read_csv(D/'projections.csv.gz')
    out=pd.DataFrame([classify(row) for row in data.itertuples()])
    out.to_csv(D/'modes.csv',index=False)
    results=[]
    for tag,v in [('all',out),('multiple',out[out.n>=2]),('survival',out[out.min_final>=.01]),
                  ('strict',out[out.excess<=1e-12]),('trees',out[out.form=='Tree'])]:
        for db,m in v.groupby('db'):
            eligible=m.dropna(subset=['lo','hi'])
            for eps in [.01,.02,.05]:
                # Require strict growth at all steps and a positive common slope band.
                passes=(eligible.lo>1e-10)&(eligible.hi-eligible.lo<=2*eps)
                counts=m.pattern.value_counts()
                results.append(dict(sample=tag,db=db,eps=eps,n=len(m),species=m.species.nunique(),
                    up=counts.get('up',0),down=counts.get('down',0),flat=counts.get('flat',0),
                    other=counts.get('other',0),masked=m.masked.sum(),eligible=len(eligible),
                    gompertz_band=passes.sum(),passing_species=eligible[passes].species.nunique()))
    summary=pd.DataFrame(results)
    summary.to_csv(D/'summary.csv',index=False)
    print(summary.to_string(index=False))

