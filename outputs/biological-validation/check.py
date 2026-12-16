from model import *
import pandas as pd,sys,zipfile
from pathlib import Path
from scipy.stats import spearmanr
D=Path(__file__).resolve().parent
cache=Path(sys.argv[1])
a=pd.read_csv(cache/'pred.csv',low_memory=False)
plant='Plantago lanceolata'
mouse='Mus musculus'
human='Homo sapiens'
other=[mouse,human,plant]
rng=np.random.default_rng(128313)
rates=pd.read_csv(D/'rates.csv').query("model=='full'").set_index('species')
def draws(x):
    # First row = original sample. Resample complete clusters with replacement.
    mat=x.groupby(level=0).sum().to_numpy()
    n=len(mat)
    return np.vstack([mat.sum(0)]+[mat[rng.integers(0,n,(min(32,1000-j),n))].sum(1) for j in range(0,1000,32)])
def ci(name,v):
    valid=v[1:][np.isfinite(v[1:])]
    lo,hi=np.percentile(valid,[2.5,97.5]) if len(valid)>=800 else [np.nan]*2
    return {name:v[0],name+'_lo':lo,name+'_hi':hi,name+'_valid':len(valid)}
def unit(b,s):
    return b.id if s==plant else b.cluster
def bound(b):
    # Extremal age gap among time-monotone risks conditional on pattern.
    if not (b.group.eq(1).any() and b.group.eq(-1).any()):return np.nan,np.nan
    w=b.group/np.where(b.group==1,b.group.eq(1).sum(),b.group.eq(-1).sum())
    q=b.assign(w=w).groupby(['z','dt']).w.sum().sort_index(ascending=False).groupby(level=0).cumsum()
    return q.groupby(level=0).min().clip(upper=0).sum(),q.groupby(level=0).max().clip(lower=0).sum()
scores=[];gaps=[]
models='flat ageonly count both ind net full k2 k3'.split()
for (s,area),v in a.groupby(['species','area']):
    if area=='away' and v.y.count()<100:continue
    for how in ['main']+(['first'] if s==mouse else [])+(['alt'] if s not in [mouse,plant] else []):
        b=v[v['first']] if how=='first' else v.copy()
        b=b.assign(y=b.alt if how=='alt' else b.y)
        missing=b.y.isna().sum()
        b=b.dropna(subset=['y']).copy()
        info=dict(species=s,area=area,analysis=how,n=len(b),dead=int(b.y.sum()),missing=missing,clusters=unit(b,s).nunique())
        loss=(b[models].to_numpy()-b.y.to_numpy()[:,None])**2
        x=draws(pd.DataFrame(np.c_[np.ones(len(b)),loss],index=unit(b,s)))
        av=x[:,1:]/x[:,:1]
        for j,m in enumerate(models):
            scores.append(dict(**info,model=m,pred=b[m].mean(),auc=auc(b.y,b[m]),brier=av[0,j],**ci('full_minus',av[:,6]-av[:,j])))
        g=dict(**info,lam=rates.loc[s,'lam'],auc_exposure=auc(b.y,b.exposure),auc_burden=auc(b.y,b.burden))
        g['min'],g['max']=bound(b)
        for k,side in [(-1,'young'),(1,'old')]:
            c=b[b.group==k]
            g[side]=len(c);g[side+'_risk']=c.y.mean();g[side+'_age']=c.age.mean()
        for m in ['y','burden','exposure']+models:
            g[m]=b.loc[b.group==1,m].mean()-b.loc[b.group==-1,m].mean()
        h=b.group.eq(1).astype(float);l=b.group.eq(-1).astype(float)
        x=draws(pd.DataFrame(np.c_[h,l,h*b.y,l*b.y,h*(b.y-b.full),l*(b.y-b.full)],index=unit(b,s)))
        with np.errstate(invalid='ignore',divide='ignore'):
            g.update(ci('gap',x[:,2]/x[:,0]-x[:,3]/x[:,1]))
            g.update(ci('residual',x[:,4]/x[:,0]-x[:,5]/x[:,1]))
        gaps.append(g)
pd.DataFrame(scores).to_csv(D/'scores.csv',index=False)
pd.DataFrame(gaps).to_csv(D/'gaps.csv',index=False)
# Equivalent annual log survival loss in two intervals for the same entrants.
long=pd.read_csv(cache/'long.csv')
v=a[a.species.isin(other)&a['first']].copy()
v['dt2']=v.dt*np.where(v.species==plant,6/11,.5)
v['dt']-=v.dt2
long=pd.concat([long,v],ignore_index=True)
rows=[]
for s,b in long.groupby('species'):
    n=len(b)
    b=b.dropna(subset=['y','early'])
    assert (b.y>=b.early).all()
    # Mean first duration over entrants, second over actual or expected survivors.
    x=draws(pd.DataFrame(np.c_[np.ones(len(b)),1-b.early,1-b.y,b.dt,b.dt2*(1-b.early),
        1-b.half,1-b.full,b.dt2*(1-b.half)],index=unit(b,s)))
    row=dict(species=s,n=len(b),missing=n-len(b),clusters=unit(b,s).nunique(),t1=b.dt.mean(),
             t2=b.loc[b.early==0,'dt2'].mean(),dead1=int(b.early.sum()),dead2=int((b.y-b.early).sum()),lam=rates.loc[s,'lam'])
    with np.errstate(invalid='ignore',divide='ignore'):
        for prefix,j in [('obs',1),('fit',5)]:
            h1=-np.log(x[:,j]/x[:,0])/(x[:,3]/x[:,0])
            h2=-np.log(x[:,j+1]/x[:,j])/(x[:,j+2]/x[:,j])
            row.update({prefix+'1':h1[0],prefix+'2':h2[0]})
            row.update(ci(prefix,h2-h1))
            row.update(ci(prefix+'ratio',np.divide(h2,h1,out=np.full_like(h1,np.nan),where=h1>0)))
            if j==1:obs=h2-h1
            else:row.update(ci('error',obs-(h2-h1)))
    rows.append(row)
pd.DataFrame(rows).to_csv(D/'follow.csv',index=False)
sheep=[]
with zipfile.ZipFile(cache/'sheep.zip') as f:
    surv=pd.read_csv(f.open('Survival_all.csv'))
    for i,sex in enumerate(['f','m'],1):
        a=pd.read_csv(f.open('ClockData_'+sex+'.csv')).dropna(subset=['UnshedWool_recode','Scouring_recode','TeethDeform_recode'])
        a['v']=a[['UnshedWool_recode','Scouring_recode','TeethDeform_recode']].sum(axis=1)
        b=surv[surv.Sex==i].dropna(subset=['surv_wint']).copy()
        b['v']=1-b.surv_wint
        for g,age,name in [(a,'AgeY','signs'),(b,'CAge','death')]:
            u=g[age].between(1,3);v=g[age].ge(6)
            x=draws(pd.DataFrame(np.c_[u,v,u*g.v,v*g.v],index=g.ID_recode))
            sheep.append(dict(sex=sex,measure=name,young=u.sum(),old=v.sum(),young_mean=x[0,2]/x[0,0],old_mean=x[0,3]/x[0,1],**ci('gap',x[:,3]/x[:,1]-x[:,2]/x[:,0])))
pd.DataFrame(sheep).to_csv(D/'sheep.csv',index=False)

