"""Reproduce the three independent resprouting checks. Dependencies: numpy, pandas, scipy."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.special import expit
from scipy.optimize import minimize
from scipy.stats import norm

OUT = Path(__file__).resolve().parent
IN = OUT/'inputs'
summaries, scores, forecasts = [], [], []

def wilson(s,n):
    p = s/n
    z = norm.ppf(.975)
    m = (p+z*z/(2*n))/(1+z*z/n)
    w = z*np.sqrt(p*(1-p)/n+z*z/(4*n*n))/(1+z*z/n)
    return m-w,m+w

def describe(name,d):
    rec = dict(test=name)
    for r in [0,1]:
        a = d[d.marker.eq(r)]
        n = len(a)
        if not n:
            return
        rec.update({f'n{r}':n,f'positive{r}':int(a.outcome.sum()),f'unknown{r}':int(a.outcome.isna().sum())})
    a0,a1 = rec['positive0'],rec['positive1']
    n0,n1 = rec['n0']-rec['unknown0'],rec['n1']-rec['unknown1']
    p0,p1 = a0/n0,a1/n1
    l0,u0 = wilson(a0,n0)
    l1,u1 = wilson(a1,n1)
    rec.update(difference=p1-p0,
               individual_lo=p1-p0-np.hypot(p1-l1,u0-p0),
               individual_hi=p1-p0+np.hypot(u1-p1,p0-l0))
    summaries.append(rec)

def matrix(train,test,cols,cats):
    num = [v for v in cols if v not in cats]
    mu, sd = train[num].mean(),train[num].std(ddof=0).replace(0,1)
    def make(d):
        x = [(d[num]-mu).div(sd).to_numpy(),np.ones((len(d),1))]
        for col in cats:
            if col in cols:
                # Categories only seen on the held-out site receive no learned coefficient.
                x.append(np.column_stack([d[col].eq(v) for v in sorted(train[col].unique())]))
        return np.column_stack(x).astype(float)
    return make(train),make(test),len(num)

def crossvalidate(name,d,base,extra,cats):
    data=d.dropna(subset=['outcome',*base,*extra]).copy()
    if 'weight' not in data:
        data['weight']=1
    data['p0']=np.nan
    data['p1']=np.nan
    for fold in sorted(data.fold.unique()):
        train=data[data.fold.ne(fold)]
        test=data[data.fold.eq(fold)]
        assert not set(train.id)&set(test.id)
        for i,cols in enumerate((base,base+extra)):
            x,xt,intercept=matrix(train,test,cols,cats)
            y,w=train.outcome.to_numpy(),train.weight.to_numpy()
            penalty=np.ones(x.shape[1])
            penalty[intercept]=0
            def loss(b):
                xb=x@b
                return (w@(np.logaddexp(0,xb)-y*xb)+.5*np.sum(penalty*b*b),
                        x.T@(w*(expit(xb)-y))+penalty*b)
            fit=minimize(loss,np.zeros(x.shape[1]),jac=True,method='L-BFGS-B',
                         options={'ftol':1e-14,'maxiter':600})
            assert fit.success,fit.message
            data.loc[test.index,'p'+str(i)]=expit(xt@fit.x)
    for fold,v in [('all',data),*list(data.groupby('fold'))]:
        y,w=v.outcome.to_numpy(),v.weight.to_numpy()
        def brier(p):
            return np.average(y*(1-p)**2+(1-y)*p**2,weights=w)
        b0,b1=brier(v.p0),brier(v.p1)
        scores.append(dict(test=name,fold=fold,n=int(sum(w)),base=b0,plus=b1,gain=b0-b1))
    forecasts.append(data[['id','fold','outcome','weight','p0','p1']].assign(test=name))

def niigata():
    d=pd.read_csv(IN/'stage-shift dataset.csv').rename(columns={'individual_id':'id','resprouted_2024':'marker',
            'study_stands':'fold','species_abbreviation':'species','cutting_season':'season'})
    assert d.id.is_unique and d.marker.isin([0,1]).all()
    ba=d.total_basal_area_of_resprouts_2025_mm2
    height=d.maximum_resprout_height_2025_cm
    assert height.notna().equals(ba.notna()) and height.dropna().ge(1).all() and ba.dropna().gt(0).all()
    # Explicit documentation endpoint. Unmeasured sprouts, including <1 cm, are compatible with life.
    d['outcome']=ba.notna().astype(int)
    d['log_area']=np.log(d.stump_basal_area_mm2)
    describe('Niigata_all',d)
    for site,a in d.groupby('fold'):
        describe('Niigata_'+site,a)
    crossvalidate('Niigata_year2_record',d,['species','log_area','ppfd_2024','season'],['marker'],['species','season'])

def harvard():
    d=pd.read_csv(IN/'hf002-02-experiment.csv',encoding='latin1',low_memory=False)
    def visit(year):
        v=d[d.year.eq(year)].set_index('tree')
        assert v.index.is_unique
        return v
    v=visit(1990)[['cond','species','dbh','x','y','manip_dam','can_90']].copy()
    for y in [1991,1996]:
        v=v.join(visit(y)[['cond','leaf','basp','trsp','brsp']].add_suffix(str(y)),how='left')
    # Alive in 1991 independently of basal sprouts, with surviving original foliage.
    v=v[v.cond.isin(['L','M']) & v.cond1991.eq('L') & v.leaf1991.str.match('^L[1-4]',na=False)].copy()
    v=v[v.manip_dam.isin(['SNAP','CRSN','UPRT','RTBR'])].copy()
    assert v.basp1991.isin(['T','F']).all()
    v['marker']=v.basp1991.eq('T').astype(int)
    foliage=v.leaf1996.str.match('^L[1-4]',na=False)
    basal=pd.to_numeric(v.basp1996,errors='raise')
    positive=foliage | basal.gt(0) | v.trsp1996.eq('T') | v.brsp1996.eq('T')
    negative=v.leaf1996.eq('F') & basal.eq(0) & v.trsp1996.eq('F') & v.brsp1996.eq('F')
    v['outcome']=np.select([positive,negative],[1.,0.],default=np.nan)
    v['crown']=np.where(foliage,1.,np.where(v.leaf1996.eq('F'),0.,np.nan))
    v['id']=v.index
    v['log_dbh']=np.log(v.dbh)
    v['leaf_grade']=v.leaf1991.str[1].astype(int)
    v['fold']=np.minimum((v.y/40).astype(int),3)
    describe('Harvard_snap_below_half',v[v.manip_dam.eq('SNAP')])
    describe('Harvard_snap_any_height',v[v.manip_dam.isin(['SNAP','CRSN'])])
    describe('Harvard_severe_any',v)
    describe('Harvard_severe_crown',v.assign(outcome=v.crown))
    describe('Harvard_snap_below_half_crown',v[v.manip_dam.eq('SNAP')].assign(outcome=v.crown))
    cols=['species','manip_dam','log_dbh','leaf_grade','x','y']
    crossvalidate('Harvard_any_green',v,cols,['marker'],['species','manip_dam'])
    crossvalidate('Harvard_original_crown',v.assign(outcome=v.crown),cols,['marker'],['species','manip_dam'])
    v[['id','species','manip_dam','dbh','fold','marker','outcome','crown']].to_csv(OUT/'harvard_cohort.csv',index=False)

def oak():
    d=pd.read_csv(IN/'oak_table1.csv').rename(columns={'locality':'fold','stand':'id','n':'weight'})
    for y in [1,3]:
        pct='pct'+str(y)
        a=d[d[pct].notna()].copy()
        # Each published percentage uniquely determines the integer numerator.
        vals=[]
        for r in a.itertuples():
            obs=getattr(r,pct)
            matches=[k for k in range(r.weight+1) if abs(k*100/r.weight-obs)<.050001]
            assert len(matches)==1
            vals.append(matches[0])
        a['positive']=vals
        if y==1:
            assert a.positive.sum()==245 and a.weight.sum()==425
        a['outcome']=a.positive/a.weight
        a['older']=a.age>=40
        group=a.groupby('older')[['positive','weight']].sum()
        for older,g in group.iterrows():
            print('Oak season',y,'older',older,int(g.positive),int(g.weight))
        base=['elevation','slope']
        if a.year.nunique()>1:
            base.append('year')
        crossvalidate('Quercus_age_year'+str(y),a,base,['age'],[])
        a.to_csv(OUT/('oak_season'+str(y)+'.csv'),index=False)

if __name__=='__main__':
    niigata()
    harvard()
    oak()
    rates=pd.DataFrame(summaries)
    rates.to_csv(OUT/'comparisons.csv',index=False)
    result=pd.DataFrame(scores)
    result.to_csv(OUT/'validation.csv',index=False)
    pd.concat(forecasts,ignore_index=True).to_csv(OUT/'predictions.csv',index=False)
    print(rates.to_string(index=False))
    print(result[(result.fold=='all')|result.test.str.startswith('Niigata')].to_string(index=False))
