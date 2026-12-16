"""Post hoc diagnostics. No mortality labels enter estimation of transition parameters."""
from models import fit,forecast
import pandas as pd,numpy as np,zipfile,sys,hashlib
from pathlib import Path
C=Path(sys.argv[1]);D=Path(__file__).resolve().parent
rates=[];results=[]
def predict(g,h,kind,k):
    g=g[(g.x>0)&(g.end>0)]
    assert not set(g.cluster)&set(h.cluster)
    z=fit(kind,g.x,g.end,g.dt)
    rates.append(dict(**k,n=len(g),**z))
    return h.assign(p=forecast(kind,h.x.to_numpy(),h.dt.to_numpy(),z['a'],z['b'])[0])
def score(h,sp,m):
    for i,b in h.dropna(subset=['y']).groupby('band'):
        results.append(dict(species=sp,model=m,band=i,n=len(b),observed=b.y.mean(),pred=b.p.mean(),brier=((b.y-b.p)**2).mean()))
z=zipfile.ZipFile(C/'0v9n6j4.zip')
a=pd.read_csv(z.open('Size and Physiology Data.csv'),sep='\t',encoding='latin1',na_values=['.','. ']).sort_values(['Individual','Month'])
a['cluster']=a.Block.str[0];a['band']=a.Age.map({'young':1,'old':6})
a['x']=a['# Rosettes'];a['end']=a.groupby('Individual').x.shift(-1);a['dt']=1/12
h=a[a.Month==0].copy();h['dt']=1.;h['y']=h.Individual.map(a[a.Month==12].set_index('Individual').Mortality.eq('dead').astype(int))
out=[]
for (cl,age),b in h.groupby(['cluster','band']):
    g=a[(a.cluster!=cl)&(a.band==age)]
    out.append(predict(g,b,'BD',dict(species='Plantago',model='age',fold=cl,band=age)))
score(pd.concat(out),'Plantago','age')
# Bound for all shared risk functions, given the observed empirical distributions.
p=pd.crosstab(h.x,h.band,normalize='columns');delta=p[6]-p[1]
gap=h[h.band==6].y.mean()-h[h.band==1].y.mean()
t=h.groupby(['band','x']).y.agg(['size','sum','mean']).reset_index()
t.to_csv(D/'rosettes.csv',index=False)
# Conditional randomization test. Within each stratum, condition on total events
# and old/young counts. This tests exchangeability, not a causal age effect.
from scipy.stats import hypergeom
tests=[]
for cols in [['x'],['x','cluster','Competition Treatment']]:
    mass=np.ones(1);obs=exp=N=0
    for _,v in h.groupby(cols):
        n=(v.band==6).sum();d=v.y.sum()
        if n==0 or n==len(v):continue
        obs+=v.loc[v.band==6,'y'].sum();exp+=d*n/len(v);N+=len(v)
        mass=np.convolve(mass,hypergeom.pmf(np.arange(n+1),len(v),d,n))
    assert abs(mass.sum()-1)<1e-10
    tests.append(dict(strata='+'.join(cols),overlap=N,old_deaths=obs,null_expected=exp,p_two=mass[abs(np.arange(len(mass))-exp)>=abs(obs-exp)-1e-10].sum(),observed_gap=gap,TV=abs(delta).sum()/2,monotone_bound=max(0,delta.cumsum().max())))
pd.DataFrame(tests).to_csv(D/'bounds.csv',index=False)
print(tests)
wa=pd.read_csv(C/'WA.csv');ore=pd.read_csv(C/'OR.csv')
wa['cluster']='WA/'+wa.cluster;ore['cluster']='OR/'+ore.cluster
wa['fold']=wa.cluster.map(lambda x:int(hashlib.sha256(x.encode()).hexdigest()[:8],16)%4)
for sp in pd.read_csv(D/'screen.csv').query('train>=100 & test>=100').species:
    h=wa[wa.species==sp].copy();g=ore[ore.species==sp].copy()
    h['band'],bins=pd.qcut(h.age,4,labels=False,retbins=True);h['band']+=1
    bins[0]=-np.inf;bins[-1]=np.inf;g['band']=pd.cut(g.age,bins,labels=False)+1
    for m in ['age_OR','local_WA']:
        out=[]
        for i,b in h.groupby('band' if m=='age_OR' else 'fold'):
            f=g[g.band==i] if m=='age_OR' else h[h.fold!=i]
            out.append(predict(f,b,'F',dict(species=sp,model=m,fold=i,band=i if m=='age_OR' else 0)))
        score(pd.concat(out),sp,m)
pd.DataFrame(rates).to_csv(D/'sensitivity_rates.csv',index=False)
pd.DataFrame(results).to_csv(D/'sensitivity.csv',index=False)
print(pd.DataFrame(results).head(2))

