"""Rebuild baseline and living-transition proxies; separate all test deaths."""
from pathlib import Path
import sys, hashlib, io, zipfile, importlib.util
import numpy as np
import pandas as pd

OUT=Path(__file__).resolve().parent
ROOT=OUT.parents[1]
RAW=ROOT/'work/g7src'
WORK=ROOT/'work/three-criteria'
WORK.mkdir(exist_ok=True)
up=OUT.parent/'observed-renewal'/'prepare.py'
spec=importlib.util.spec_from_file_location('upstream',up)
source=importlib.util.module_from_spec(spec); spec.loader.exec_module(source)

def partition(key):
    return int.from_bytes(hashlib.sha256(('tri36/'+str(key)).encode()).digest()[:4],'big')%2==0

def finish(g,m,group='auto'):
    g=g.copy()
    g['a']=g.unit.map({s:partition(s) for s in g.unit.unique()})
    if group=='auto':
        g['band']=-1
        for sp,v in g.groupby('species'):
            cuts=v.loc[v.a,'age'].quantile([.25,.5,.75]).to_numpy()
            g.loc[v.index,'band']=np.searchsorted(cuts,v.age,side='left')+1
    g=g.sort_values(['species','id','age']).drop_duplicates(['species','id','band']).copy()
    g['row']=g.species+'|'+g.id.astype(str)+'|'+g.band.astype(str)
    assert g.row.is_unique
    g['m']=m
    return g[['row','species','unit','id','env','strict','age','band','z','end','dt','m','a','y']]

def forest(st):
    g,_=source.forest(RAW,st)
    allow=set(pd.read_csv(OUT.parent/'observed-renewal'/'screen.csv').query('used').species)
    g=g[g.species.isin(allow)&g.dt.between(9,11)].copy()
    elevations=pd.read_csv(RAW/(st+'_PLOT.zip'),dtype={'CN':str},usecols=['CN','ELEV']).set_index('CN').ELEV
    g['elev']=g.PLT_CN.map(elevations)
    g=g.dropna(subset=['elev'])
    g['env']=st+'/'+g.UNITCD.astype(str)+'/'+(g.elev//2000).astype(int).astype(str)+'/'+(g.MEASYEAR//5*5).astype(str)
    g['strict']=g.env+'/'+g.COUNTYCD.astype(str)
    g['unit']=g.cluster
    g['id']=st+'/'+g.id
    return g

def mice():
    sys.path.extend(str(f) for f in RAW.glob('*.whl'))
    import rdata
    with zipfile.ZipFile(RAW/'mouse12b.zip') as ar:
        buf=ar.read(next(n for n in ar.namelist() if n.endswith('RData')))
    g=rdata.read_rda(io.BytesIO(buf))['merged_dat']
    cats=[s.split() for s in ['Alopecia Loss_of_fur_colour Dermatitis Loss_of_whiskers Coat_condition Piloerection',
            'Kyphosis Tail_stiffening Gait_disorders Tremor Forelimb_grip_strength Vestibular_disturbance',
            'Cataracts Corneal_capacity Eye_discharge_swelling Microphthalmia Vision_loss Menace_reflex']]
    g=g[g.age_assess.gt(0)].dropna(subset=sum(cats,[])).copy()
    g['z']=source.code(*[g[c].max(axis=1).ge(.5) for c in cats])
    g['id']='mouse/'+g.data_type.astype(str)+'/'+g['Mouse.ID'].astype(str)
    g['unit']=g.id
    g['age']=g.age_assess
    g=g.sort_values(['id','age']).reset_index(drop=True)
    assert not g.duplicated(['id','age']).any()
    g['end']=np.nan
    for _,h in g.groupby('id'):
        t=h.age.to_numpy()
        for i,k in enumerate(h.index):
            cand=np.flatnonzero((t-t[i]>=60)&(t-t[i]<=120))
            if len(cand):
                j=cand[np.argmin(abs(t[cand]-t[i]-90))]
                g.at[k,'end']=h.z.iloc[j]
    g['env']=g[['facility','data_type','sex','strain','diet']].astype(str).agg('/'.join,axis=1)
    g['strict']=g.env
    g['species']='Mus musculus';g['dt']=90
    g['y']=g.time2death.le(90).astype(float).where(g.time2death.ge(0))
    return finish(g,3)

def worms():
    rows=[]
    with zipfile.ZipFile(ROOT/'work/function-episodes/worm.zip') as ar:
        def table(n):
            return pd.read_csv(ar.open(f'SourceData_Figure3/{n}/{n}_N2.csv'),header=None)
        t1,t2=[table(n).set_index(0) for n in ['SpontaneousLocomotion','StimulatedLocomotion']]
        life=table('Lifespan')[0].to_numpy()
    mats=[]
    for t in (t1,t2):
        baseline=t.loc[2:4].median().where(t.loc[2:4].count().ge(3))
        mats.append(t.div(baseline.where(baseline.gt(0)),axis=1))
    both=mats[0].notna()&mats[1].notna()
    state=(mats[0].lt(.5).astype(int)+2*mats[1].lt(.5).astype(int)).where(both)
    for j,t in enumerate([6,10,14,18],1):
        for i,val in enumerate(state.loc[t]):
            if pd.isna(val):continue
            assert life[i]>t
            rows.append(dict(species='Caenorhabditis elegans',env='N2/standard',strict='N2/standard',
                id=f'worm/{i}',unit=f'worm/{i}',age=t,band=j,z=int(val),end=state.loc[t+4].iloc[i],
                y=int(life[i]<=t+4),dt=4))
    return finish(pd.DataFrame(rows),2,'fixed')

def herb():
    g=pd.read_csv(ROOT/'work/data32/plant.csv')
    g=g[g.Individual.ne(90)].copy()
    cols=['Total Leaf #','# Rosettes','SPAD']
    z=source.code(g[cols[0]].le(33),g[cols[1]].le(3),g[cols[2]].le(33))
    g['z']=z.where(g[cols].notna().all(axis=1)&g.Mortality.eq('alive'))
    start=g[g.Month.eq(1)&g.z.notna()].copy()
    end=g[g.Month.eq(10)].set_index('Individual')
    start['end']=start.Individual.map(end.z)
    start['y']=start.Individual.map(end.Mortality.map({'alive':0.,'dead':1.}))
    start['age']=start.Age.eq('old').astype(int)
    start['band']=1+start.age
    start['env']=start.Block.str[0]+'/'+start['Competition Treatment']
    start['strict']=start.env;start['dt']=9
    start['id']='plantago/'+start.Individual.astype(str)
    start['unit']=start.id;start['species']='Plantago lanceolata'
    return finish(start,3,'fixed')

if __name__=='__main__':
    trees=finish(pd.concat([forest('OR'),forest('WA')],ignore_index=True),3)
    full=pd.concat([trees,mice(),worms(),herb()],ignore_index=True)
    assert full.row.is_unique
    # Reserve all group-B outcomes exclusively for the evaluation program.
    full.loc[~full.a,['row','y']].to_csv(WORK/'outcomes.csv',index=False)
    f=full.drop(columns='y')
    f.loc[~f.a,['z','end']]=np.nan
    f.to_csv(WORK/'features.csv',index=False)
    print(f.groupby('species').agg(rows=('row','size'),subjects=('id','nunique')).to_string())
