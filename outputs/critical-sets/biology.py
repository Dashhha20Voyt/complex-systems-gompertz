"""Limits on monotone classification and prediction by a run of unresolved impairment."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching
D=Path(__file__).resolve().parent
plant=pd.read_csv(D/'plant.csv')
# Individual 90 was coded dead at month 11 and alive at month 12.
plant=plant[plant.Individual!=90]
coral=pd.read_csv(D/'coral.csv').rename(columns={'Colony Number':'id','Presence of BBD':'band'})
assert not coral.duplicated(['id','Day']).any()
bounds=[]
def limit(name,features,death):
    # Larger entries mean greater damage. An inversion forbids two correct classifications.
    x=np.asarray(features,float);y=np.asarray(death,int)
    assert np.isfinite(x).all()
    dead=x[y==1];live=x[y==0]
    conflict=(dead[:,None,:]<=live[None,:,:]).all(axis=2)
    ties=(dead[:,None,:]==live[None,:,:]).all(axis=2)
    concordant=(dead[:,None,:]>=live[None,:,:]).all(axis=2)&~ties
    match=maximum_bipartite_matching(csr_matrix(conflict),perm_type='column')
    errors=int((match>=0).sum())
    # Construct a matching upper bound on achievable errors by the alternating-path cover.
    left=match<0;right=np.zeros(len(live),bool)
    while True:
        new=conflict[left].any(axis=0)
        if np.array_equal(new,right):break
        right=new
        left|=(match>=0)&right[np.maximum(match,0)]
    prediction=(dead[left,None,:]<=x[None,:,:]).all(axis=2).any(axis=0)
    assert (prediction!=y).sum()==errors
    bounds.append(dict(model=name,n=len(y),deaths=y.sum(),errors=errors,ceiling=1-errors/len(y),
        majority=max(y.mean(),1-y.mean()),pairs=conflict.size,tied=ties.sum(),
        inverse=conflict.sum()-ties.sum(),ordered=concordant.sum()))
p=plant[plant.Month==1].dropna(subset=['# Rosettes','Total Leaf #','Fv/Fm','SPAD']).copy()
p['dead']=p.Individual.map(plant[plant.Month==12].set_index('Individual').Mortality.eq('dead'))
p['old']=p.Age.eq('old').astype(int)
features=-p[['# Rosettes','Total Leaf #','Fv/Fm','SPAD']]
limit('plant_counts',features.iloc[:,:2],p.dead)
limit('plant_function',features.iloc[:,2:],p.dead)
limit('plant_all',features,p.dead)
limit('plant_with_age',features.assign(old=p.old),p.dead)
m=pd.read_csv(D/'mouse_counts.csv');m=m.loc[m.index.repeat(m.n)]
limit('mouse_four',m.iloc[:,1:5],m.dead)
for cohort,h in m.groupby('data_type'):
    if h.dead.nunique()==2:limit('mouse_'+cohort,h.iloc[:,1:5],h.dead)
v=coral[(coral.Day==40)&(coral.Category!='Dead')].copy()
v['bleached']=v.Category.eq('Bleached').astype(int)
v['dead']=v.id.map(coral[coral.Day==361].set_index('id').Category.eq('Dead'))
limit('coral_pair',v[['bleached','band']],v.dead)
v.groupby(['bleached','band']).dead.agg(['size','sum','mean']).to_csv(D/'coral_outcomes.csv')
b=pd.DataFrame(bounds);b.to_csv(D/'monotone.csv',index=False)
print(b[~b.model.str.contains('cohort')].round(4).to_string(index=False))

def step(dist,onset,recovery):
    # States 0,...,m-1 count successive impaired surveys. Missing mass has crossed the boundary.
    new=np.zeros_like(dist)
    new[0]=dist[0]*(1-onset)+dist[1:].sum()*recovery
    if len(dist)>1:new[1]=dist[0]*onset
    if len(dist)>2:new[2:]=dist[1:-1]*(1-recovery)
    return new

forecasts=[];rates=[];contradictions=[]
def panel(name,status,outcome,fold,age):
    # Unknown or deceased visits are NA. Death frequency is never used in rates.
    states=status.to_numpy(float)
    assert np.isfinite(states[:,0]).all()
    folds=np.asarray(fold);ages=np.asarray(age)
    for k in sorted(set(folds)):
        train=states[folds!=k]
        x=train[:,:-1].ravel();y=train[:,1:].ravel()
        mask=np.isfinite(x)&np.isfinite(y)
        onset=y[mask&(x==0)].mean();recovery=1-y[mask&(x==1)].mean()
        assert np.isfinite(onset+recovery)
        rates.append(dict(system=name,group='+'.join(sorted(set(ages))),fold=k,pairs=mask.sum(),onset=onset,recovery=recovery))
        for duration in [1,2,3,4]:
            for group in sorted(set(ages[folds==k])):
                use=(folds==k)&(ages==group)
                dist=np.zeros(duration)
                impaired=states[use,0].mean()
                dist[0]=1-impaired
                if duration>1:dist[1]=impaired
                for j,time in enumerate(status.columns):
                    if j:dist=step(dist,onset,recovery)
                    truth=outcome.iloc[use,j]
                    forecasts.append(dict(system=name,fold=k,group=group,duration=duration,time=time,
                        n=use.sum(),dead=truth.sum(),pred=1-dist.sum()))
    # If a visible run were immediately lethal, a subject observed alive after it is a counterexample.
    for duration in [1,2,3,4]:
        run=np.zeros(len(states),int);ever=np.zeros(len(states),bool)
        for column in states.T:
            run=np.where(column==1,run+1,0);ever|=run>=duration
        alive_end=~outcome.iloc[:,-1].to_numpy(bool)
        contradictions.append(dict(system=name,duration=duration,hit_alive=ever.sum(),
            hit_and_survived=(ever&alive_end).sum(),deaths_without_recorded_run=(~ever&~alive_end).sum()))
def plants():
    w=plant[plant.Month<=12]
    y=w.pivot(index='Individual',columns='Month',values='Mortality')
    # One missing status was followed by a live observation. Missing leaf measurement stays unknown.
    assert y.isna().sum().sum()==1
    assert (y.eq('dead').astype(int).diff(axis=1).fillna(0)>=0).all().all()
    base=w[w.Month==0].set_index('Individual').loc[y.index]
    for col,name in [('Total Leaf #','leaves'),('# Rosettes','rosettes')]:
        size=w.pivot(index='Individual',columns='Month',values=col)
        if name=='leaves':size=size.mask(size.mod(1).ne(0))
        for frac in [.25,.5,.75]:
            status=size.le(size[0]*frac,axis=0).astype(float).where(size.notna()&y.eq('alive'))
            panel(name+'_'+str(frac),status,y.eq('dead'),base.Block.str[0],base.Age)
            if name=='leaves' and frac==.5:
                for age in ['young','old']:
                    use=base.Age.eq(age)
                    panel('age_specific',status.loc[use],y.eq('dead').loc[use],
                          base.Block.loc[use].str[0],base.Age.loc[use])
def colonies():
    y=coral.pivot(index='id',columns='Day',values='Category')
    dead=y.eq('Dead')
    assert (dead.astype(int).diff(axis=1).fillna(0)>=0).all().all()
    band=coral.pivot(index='id',columns='Day',values='band').eq(1)
    for name,state in [('bleach',y.eq('Bleached')),('both',y.eq('Bleached')&band)]:
        panel(name,state.astype(float).where(~dead),dead,np.arange(len(y))%5,np.repeat('all',len(y)))
plants();colonies()
pd.DataFrame(rates).to_csv(D/'recovery_rates.csv',index=False)
pd.DataFrame(contradictions).to_csv(D/'observed_runs.csv',index=False)
f=pd.DataFrame(forecasts);f['expected']=f.pred*f.n
f=f.groupby(['system','group','duration','time'])[['n','dead','expected']].sum().reset_index()
f['pred']=f.expected/f.n;f['obs']=f.dead/f.n
f.to_csv(D/'run_forecasts.csv',index=False)
print(f[f.system.isin(['leaves_0.5','both','bleach'])].groupby(['system','group','duration']).last()[['obs','pred']].round(4))

