"""Functional markers and separately recorded mortality. All thresholds fixed without fitting."""
from pathlib import Path
import hashlib
import sys
import numpy as np
import pandas as pd
from scipy.stats import beta

OUT=Path(__file__).resolve().parent
ROOT=OUT.parents[1]
DATA=ROOT/'work/g7src'
SOURCES={'OR':'Oregon','WA':'Washington'}
SPECIES={202:'Pseudotsuga menziesii',122:'Pinus ponderosa'}
AGE=[0,50,100,150,np.inf]

def collect(state):
    variables='CN PREV_TRE_CN PLT_CN SPCD STATUSCD BHAGE CDIEBKCD TRANSCD AGENTCD'.split()
    ids={c:'string' for c in variables[:3]}
    trees=pd.concat(c[c.SPCD.isin(SPECIES)] for c in pd.read_csv(DATA/(state+'_TREE.zip'),
                    dtype=ids,usecols=variables,chunksize=200000)).reset_index(drop=True)
    plot=pd.read_csv(DATA/(state+'_PLOT.zip'),dtype={'CN':'string'},
                    usecols='CN UNITCD COUNTYCD PLOT MEASYEAR MEASMON REMPER ELEV'.split())
    trees=trees.merge(plot.rename(columns={'CN':'PLT_CN'}),how='left',on='PLT_CN',validate='m:1')
    parent=dict(zip(trees.CN,trees.PREV_TRE_CN))
    def origin(x):
        while pd.notna(parent.get(x)):x=parent[x]
        return x
    before=trees[trees.STATUSCD.eq(1)&trees.MEASYEAR.ge(2000)&trees.BHAGE.between(1,1000)&
                 trees.CDIEBKCD.between(0,100)&trees.TRANSCD.between(0,100)].copy()
    before['id']=before.CN.map(origin)
    before=before.sort_values(['MEASYEAR','CN']).drop_duplicates('id')
    after=trees[trees.PREV_TRE_CN.notna()].sort_values(['MEASYEAR','CN']).drop_duplicates('PREV_TRE_CN')
    g=before.merge(after[['PREV_TRE_CN','MEASYEAR','MEASMON','REMPER','STATUSCD','AGENTCD']],
                   left_on='CN',right_on='PREV_TRE_CN',suffixes=('','_end'),how='left',validate='1:1')
    g['dt']=g.REMPER_end.fillna(g.MEASYEAR_end-g.MEASYEAR+(g.MEASMON_end-g.MEASMON).fillna(0)/12)
    g['known']=g.STATUSCD_end.isin([1,2])&g.dt.between(8,12)
    g['death']=np.where(g.known,g.STATUSCD_end.eq(2).astype(int),np.nan)
    g['cause']=g.AGENTCD_end.where(g.death.eq(1))
    g['species']=g.SPCD.map(SPECIES);g['state']=state
    g['site']=state+'_'+g.UNITCD.astype(str)+'_'+g.COUNTYCD.astype(str)+'_'+g.PLOT.astype(str)
    g['age']=pd.cut(g.BHAGE,AGE,right=False,labels=False)
    # Environment standardization uses the state, inventory unit and enrollment decade.
    g['env']=state+'/'+g.UNITCD.astype(str)+'/'+(g.MEASYEAR//10*10).astype(str)
    # Approximate prevalent crown impairment: visual indicators, not independent gold standards.
    g['a']=g.CDIEBKCD>20;g['b']=g.TRANSCD>50
    g['union']=g.a|g.b
    g['arm']=g.site.map(lambda key:int(hashlib.sha256(('paired-field-v1/'+key).encode()).hexdigest(),16)%2)
    return g

def risk_counts(g):
    rows=[]
    for (sp,env,age,arm),h in g.groupby(['species','env','age','arm']):
        dc=h[h.death.eq(1)]
        rows.append(dict(species=sp,env=env,age=age,arm=arm,n=len(h),n_outcome=h.known.sum(),
              deaths=len(dc),a=h.a.sum(),b=h.b.sum(),union=h.union.sum(),alive_both_positive=((h.a&h.b)&h.death.eq(0)).sum(),
              deaths_a_positive=dc.a.sum(),deaths_b_positive=dc.b.sum(),deaths_union_positive=dc.union.sum()))
    return pd.DataFrame(rows)

def shape(q):
    if not np.isfinite(q).all() or np.any(q<=0):return 'undetermined'
    d=np.diff(np.log(q)); eps=np.log(1.25)
    if np.all(abs(d)<=eps) and np.ptp(np.log(q))<=eps:return 'constant'
    if d[0]>eps and np.ptp(np.log(q[1:]))<=eps:return 'plateau'
    if np.all(d>=-eps) and q[-1]>1.25*max(q[0],q[1]):return 'rising'
    if np.all(d<=eps) and q[-1]<.8*min(q[0],q[1]):return 'declining'
    return 'undetermined'

def compare(g):
    table=risk_counts(g)
    table.to_csv(OUT/'forest_cells.csv',index=False)
    curves=[];performance=[]
    for sp,h in g.groupby('species'):
        sizes=h.groupby(['env','arm','age']).size().unstack(['arm','age']).reindex(columns=pd.MultiIndex.from_product([range(2),range(4)])).fillna(0)
        envs=sizes[sizes.min(axis=1)>0].index
        x=h[h.env.isin(envs)]
        for rot in range(2):
            donor=x[x.arm==rot];test=x[x.arm!=rot]
            assert set(donor.site).isdisjoint(test.site)
            for name in ['a','b','union']:
                pred=[];obs=[];lo=[];hi=[]
                for age in range(4):
                    m=donor[donor.age==age].groupby('env')[name].mean().reindex(envs)
                    v=test[test.age==age]
                    counts=v.groupby('env').death.agg(['count','sum','size']).reindex(envs)
                    code_rates={}
                    for title,codes in [('fire_or_management',[30,80]),('insects_or_disease',[10,20]),('unknown',[70])]:
                        events=v.cause.isin(codes).groupby(v.env).sum().reindex(envs)
                        code_rates['mortality_'+title]=(events/counts['count']).mean() if len(counts) and counts['count'].min()>0 else np.nan
                    # Keep fixed initial support and equal weights for all ages.
                    pred.append(m.mean() if len(m) else np.nan)
                    obs.append((counts['sum']/counts['count']).mean() if len(counts) and counts['count'].min()>0 else np.nan)
                    lo.append((counts['sum']/counts['size']).mean());hi.append(((counts['sum']+counts['size']-counts['count'])/counts['size']).mean())
                    curves.append(dict(species=sp,rotation=rot,test=name,age=age,envs=len(envs),marker_n=(donor.age==age).sum(),
                        validation_n=len(v),validation_known=v.known.sum(),validation_deaths=v.death.sum(),plots=v.site.nunique(),
                        prediction=pred[-1],mortality=obs[-1],mortality_missing_lower=lo[-1],mortality_missing_upper=hi[-1],**code_rates))
                performance.append(dict(species=sp,rotation=rot,test=name,n_env=len(envs),sites=len(set(test.site)),
                      forecast_shape=shape(np.array(pred)),observed_point_shape=shape(np.array(obs)),mae=np.mean(np.abs(np.array(pred)-obs))))
    pd.DataFrame(curves).to_csv(OUT/'forest_validation.csv',index=False)
    pd.DataFrame(performance).to_csv(OUT/'forest_scores.csv',index=False)
    g['cause_label']=g.cause.fillna(-1)
    deaths=g[g.death.eq(1)]
    ds=deaths.groupby(['species','cause_label']).agg(deaths=('id','size'),A=('a','sum'),B=('b','sum'),either=('union','sum')).reset_index()
    ds['negative_both']=ds.deaths-ds.either;ds.to_csv(OUT/'forest_causes.csv',index=False)
    calibrated=[];orders=[]
    g['k']=g.a.astype(int)+g.b.astype(int)
    g['biotic']=g.cause.isin([10,20]).astype(float).where(g.known)
    g['external']=g.cause.isin([30,80]).astype(float).where(g.known)
    for sp,h in g.groupby('species'):
        sizes=h.groupby(['env','arm','age']).size().unstack(['arm','age']).reindex(columns=pd.MultiIndex.from_product([range(2),range(4)])).fillna(0)
        envs=sizes[sizes.min(axis=1)>0].index
        for rot in range(2):
            donor=h[(h.arm==rot)&h.env.isin(envs)]
            valid=h[(h.arm!=rot)&h.env.isin(envs)]
            for e in envs:
                de=donor[donor.env==e]
                tails=np.array([[de.loc[de.age==age,'union'].mean(),(de.loc[de.age==age,'k']==2).mean()] for age in range(4)])
                for i,(da,db) in enumerate(np.diff(tails,axis=0)):
                    orders.append(dict(species=sp,rotation=rot,env=e,younger_group=i,any_difference=da,both_difference=db))
            for outcome in ['death','biotic','external']:
                for col in ['a','k','age_only','observed']:
                    for age in range(4):
                        rates=[]
                        for e in envs:
                            de=donor[donor.env==e];j=de[de.age==age]
                            if col=='observed':p=valid.loc[(valid.env==e)&(valid.age==age),outcome].mean()
                            elif col=='age_only':p=j[outcome].mean()
                            else:
                                pk=j[col].value_counts(normalize=True)
                                rk=de.groupby(col)[outcome].mean().reindex(pk.index)
                                p=np.nan if rk.isna().any() else pk.dot(rk)
                            rates.append(p)
                        calibrated.append(dict(species=sp,rotation=rot,outcome=outcome,method=col,age=age,risk=np.mean(rates)))
    pd.DataFrame(calibrated).to_csv(OUT/'forest_calibrated.csv',index=False)
    pd.DataFrame(orders).to_csv(OUT/'forest_ordering.csv',index=False)
    print(g.groupby('species').agg(n=('id','size'),known=('known','sum'),deaths=('death','sum'),dt=('dt','median')))
    print(ds.groupby('species')[['deaths','A','B','either','negative_both']].sum())
    print(pd.DataFrame(performance).to_string(index=False))

def dogs():
    # Hall et al. Results and Discussion: 19 necropsy-positive dogs, 10 nonazotemic,
    # 5 died for other reasons including 4 nonazotemic, all 19 SDMA positive.
    rows=[]
    for label,n,miss in [('renal_primary',14,10-4),('other_primary_with_CKD',5,4),('all_necropsy_CKD',19,10)]:
        for marker,k in [('creatinine',miss),('creatinine_or_SDMA',0)]:
            rows.append(dict(group=label,n=n,marker=marker,missed=k,
                      upper95_one_sided=beta.ppf(.95,k+1,n-k)))
    pd.DataFrame(rows).to_csv(OUT/'dog_detection.csv',index=False)
    assert 14+5==19 and rows[0]['missed']==6

if __name__=='__main__':
    dogs()
    panel=OUT/'inputs/forest_panel.csv.gz'
    if '--from-panel' in sys.argv:
        forest=pd.read_csv(panel)
    else:
        forest=pd.concat([collect(st) for st in SOURCES],ignore_index=True)
        keep='species state env age site id arm known death cause dt a b union'.split()
        panel.parent.mkdir(exist_ok=True)
        forest[keep].to_csv(panel,index=False)
    compare(forest)
