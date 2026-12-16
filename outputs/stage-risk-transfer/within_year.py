"""Within-site/year contrasts following first recorded flowering; same current stage."""
import numpy as np
import pandas as pd
from transfer import individuals,OUT

def build():
    a=individuals.load().dropna(subset=['Surv','logSize']).copy()
    cut=a.loc[a.Class.eq('A') & a.Year.le(2011),'logSize'].median()
    out=[]
    for (site,plant),g in a.groupby(['Site','id']):
        g=g.sort_values('Year')
        # Require a preceding nonflowering observation and a complete yearly history.
        if g.Class.iloc[0]!='J' or not (np.diff(g.Year)==1).all():
            # Retain prefix before a gap instead of deleting records based on future visits.
            if g.Class.iloc[0]!='J':continue
            gap=np.flatnonzero(np.diff(g.Year)>1)
            if len(gap):g=g.iloc[:gap[0]+1]
        seen=None
        for r in g.itertuples():
            if r.Class!='A':continue
            if seen is None:seen=r.Year
            out.append(dict(site=site,id=plant,year=r.Year,large=r.logSize>cut,elapsed=r.Year-seen,
                            death=int(1-r.Surv),region=r.Region))
    return pd.DataFrame(out)

def contrasts(a,keys):
    a=a.assign(repeat=a.elapsed.gt(0))
    h=a.groupby(keys+['repeat']).death.agg(['sum','size']).unstack().dropna()
    d0,n0=h['sum'][False],h['size'][False];d1,n1=h['sum'][True],h['size'][True]
    h=pd.DataFrame(dict(n0=n0,d0=d0,n1=n1,d1=d1),index=h.index).reset_index()
    h['weight']=h.n0*h.n1/(h.n0+h.n1)
    h['difference']=h.d1/h.n1-h.d0/h.n0
    h['num']=h.weight*h.difference
    by=h.groupby('site')[['num','weight']].sum().to_numpy()
    rng=np.random.default_rng(814);boot=by[rng.integers(len(by),size=(12000,len(by)))].sum(axis=1)
    limits=np.quantile(boot[:,0]/boot[:,1],[.025,.975])
    return h,dict(groups=len(h),sites=len(by),n0=int(n0.sum()),n1=int(n1.sum()),d0=int(d0.sum()),d1=int(d1.sum()),
                  difference=h.num.sum()/h.weight.sum(),lower=limits[0],upper=limits[1])

if __name__=='__main__':
    data=build();rows=[]
    for name,g in [('all',data),('future',data[data.year>=2012])]:
        for size in [False,True]:
            h,r=contrasts(g,['site','year']+(['large'] if size else []))
            if name=='all' and size:h.to_csv(OUT/'within_year_cells.csv',index=False)
            rows.append(dict(period=name,match_size=size,**r))
    x=pd.DataFrame(rows);x.to_csv(OUT/'within_year.csv',index=False);print(x.to_string(index=False))
