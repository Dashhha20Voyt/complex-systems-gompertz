"""Cross-fit only on positive measurements. Export held-out predictions and separate labels."""
from models import fit,forecast
import pandas as pd,numpy as np,zipfile,sys,hashlib
from pathlib import Path
C=Path(sys.argv[1]);D=Path(__file__).resolve().parent
rates=[];pred=[];truth=[];growth=[];screen=[]
def raw(key,n,sep='\t'):
    z=zipfile.ZipFile(C/(key+'.zip'))
    return pd.read_csv(z.open(n),sep=sep,encoding='latin1',na_values=['.','. '])
def run(sp,model,method,pairs,test,power=1):
    pairs=pairs[(pairs.x>0)&(pairs.end>0)].copy()
    for fold,h in test.groupby('fold'):
        g=pairs[pairs.fold!=fold]
        assert set(g.cluster).isdisjoint(h.cluster)
        pars=fit(method,g.x**power,g.end**power,g.dt)
        rates.append(dict(species=sp,model=model,method=method,fold=fold,power=power,n=len(g),**pars))
        def fc(a):return forecast(method,a.x.to_numpy()**power,a.dt.to_numpy(),pars['a'],pars['b'])
        assert h.x.gt(0).all()
        f=fc(h)[0]
        v=h.drop(columns=['y','alt']).assign(species=sp,model=model,p=f)
        pred.append(v);truth.append(h[['y','alt']])
        u=pairs[pairs.fold==fold]
        if len(u):
            mu=fc(u)[1]
            growth.append(dict(species=sp,model=model,fold=fold,n=len(u),sse=np.sum((u.end**power-mu)**2),persistence=np.sum((u.end**power-u.x**power)**2)))
def gaps(a,step):
    b=a.sort_values(['id','time']).copy()
    nxt=b.groupby('id')[['time','x']].shift(-1)
    return b.assign(end=nxt.x,dt=step)[(nxt.time-b.time)==1]
def plants():
    a=raw('0v9n6j4','Size and Physiology Data.csv')
    a['fold']=a['cluster']=a.Block.str[0]
    a['id']=a.Individual;a['time']=a.Month;a['age']=a.Age.map({'young':1,'old':6})
    for col,name in [('# Rosettes','rosettes'),('Total Leaf #','leaves')]:
        a['x']=pd.to_numeric(a[col],errors='coerce')
        a.loc[a.x.mod(1).gt(0),'x']=np.nan # one fractional leaf count, no rounding
        g=gaps(a,1/12)
        h=a[a.time.between(1,12)][['id','time','Mortality']].merge(a[a.time.eq(0)][['id','cluster','fold','age','x']],on='id',validate='m:1')
        h['y']=h.Mortality.map({'alive':0,'dead':1});h['alt']=h.y
        h=h.drop(columns='Mortality').assign(group='baseline',dt=h.time/12)
        run('Plantago',name,'BD',g,h)
        run('Plantago',name+'_continuous','F',g,h)
def coral():
    a=raw('r7sqv9srj','Palmyra_7site_pocillopora_sizes_2013-2019.csv',',')
    a['fold']=a['cluster']=a.Site;a['id']=a.GenSiteID
    for t in range(2013,2019):
        f=a['Fate_'+str(t)]
        assert (a['size_'+str(t)].gt(0)==f.isin(['alive','died'])).all()
        assert (a['size_'+str(t+1)].gt(0)==f.isin(['alive','recruit'])).all()
    g=pd.concat([a[['id','cluster','fold']].assign(x=a['size_'+str(t)],end=a['size_'+str(t+1)],dt=1) for t in range(2013,2019)])
    test=[]
    for year,group in [(2013,'baseline'),(2014,'recruits')]:
        b=a[a.size_2013.gt(0) if year==2013 else a.Fate_2013.eq('recruit')]
        for t in range(year+1,2020):
            y=(b[['Fate_'+str(k) for k in range(year,t)]]=='died').any(axis=1).astype(int)
            assert y.eq(b['size_'+str(t)].eq(0)).all()
            test.append(b[['id','cluster','fold']].assign(x=b['size_'+str(year)],dt=t-year,time=t-year,age=np.nan,group=group,y=y,alt=y))
    for k,p in [('area',1),('radius',.5)]:run('Pocillopora',k,'F',g,pd.concat(test),p)
def ants():
    z=zipfile.ZipFile(C/'brv15dvqd.zip')
    a=pd.read_csv(z.open('size_mortality_years.txt'),sep='\t',na_values='.',dtype={'name':str})
    dup=a.loc[a.duplicated(['name','year'],keep=False),'name']
    a=a[~a.name.isin(dup)].copy()
    a['id']=a.name
    a['cluster']=a.name.astype(float).astype(int) # keep related labels in same fold only
    a['fold']=a.cluster.map(lambda x:int(hashlib.sha256(str(x).encode()).hexdigest()[:8],16)%5)
    a['x']=np.exp(a['size']);a['time']=a.year
    g=gaps(a,1)
    h=a[a.year.eq(2019)&a.x.gt(0)].copy()
    h['y']=h['alt']=h.mortality
    h=h[['id','cluster','fold','x','y','alt']].assign(time=1,dt=1,age=np.nan,group='baseline')
    for k,p in [('volume',1),('length',1/3)]:run('Pogonomyrmex',k,'F',g,h,p)
def trees():
    a=pd.concat([pd.read_csv(C/(st+'.csv')) for st in ['OR','WA']])
    a['fold']=a.state;a['cluster']=a.state+'/'+a.cluster
    for sp,v in a.groupby('species'):
        n=(v.state.eq('OR')&v.end.gt(0)).sum();m=v.state.eq('WA').sum()
        screen.append(dict(species=sp,train=n,test=m))
        if min(n,m)<100:continue
        h=v[v.state.eq('WA')][['id','cluster','fold','x','age','dt','y','alt']].assign(time=10,group='baseline')
        run(sp,'crown','F',v,h)
        run(sp,'sqrt_crown','F',v,h,.5)
plants();coral();ants();trees()
pd.DataFrame(rates).to_csv(D/'rates.csv',index=False)
pd.DataFrame(growth).to_csv(D/'growth.csv',index=False)
pd.DataFrame(screen).to_csv(D/'screen.csv',index=False)
for name,rows in [('pred',pred),('truth',truth)]:pd.concat(rows,ignore_index=True).to_csv(C/(name+'.csv'),index=False)
print(pd.DataFrame(rates).groupby('model').agg({'n':'min','converged':'mean','boundary':'sum','near_opt':'min'}))

