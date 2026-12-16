"""Build disjoint panels. Keep individual records only in the local working folder."""
import hashlib
import io
from pathlib import Path
import sys
import zipfile
import numpy as np
import pandas as pd

OUT = Path(__file__).resolve().parent
MOUSE = "Mus musculus"
HUMAN = "Homo sapiens"
def split(key):
    return int(hashlib.sha256(('renew23/'+str(key)).encode()).hexdigest()[:8],16)%10 < 6

def code(a,b,c):
    return a.astype(int)+2*b.astype(int)+4*c.astype(int)

def mammals(data,species):
    data=data.sort_values(['id','time']).copy()
    data['species']=species
    nxt=data.groupby('id')[['time','z']].shift(-1)
    pairs=data.assign(dt=nxt.time-data.time,end=nxt.z).dropna(subset=['end'])
    assert (pairs.dt>0).all()
    return data.drop_duplicates('id'),pairs

def mouse(folder):
    # Optional pure-Python wheels for offline reproduction.
    sys.path.extend(str(f) for f in folder.glob('*.whl'))
    import rdata
    with zipfile.ZipFile(folder/'mouse12b.zip') as archive:
        raw=archive.read(next(n for n in archive.namelist() if n.endswith('RData')))
    a=rdata.read_rda(io.BytesIO(raw))['merged_dat'].copy()
    groups=[s.split() for s in [
        'Alopecia Loss_of_fur_colour Dermatitis Loss_of_whiskers Coat_condition Piloerection',
        'Kyphosis Tail_stiffening Gait_disorders Tremor Forelimb_grip_strength Vestibular_disturbance',
        'Cataracts Corneal_capacity Eye_discharge_swelling Microphthalmia Vision_loss Menace_reflex']]
    a=a[a.age_assess.gt(0)].dropna(subset=sum(groups,[])).copy()
    a['z']=code(*[a[g].max(axis=1).ge(.5) for g in groups])
    a['cluster']='mouse/'+a.data_type.astype(str)
    a['id']=a.cluster+'/'+a['Mouse.ID'].astype(str)
    a['time']=a['age']=a.age_assess/365.25
    a['dt']=90/365.25
    a['y']=np.where(a.time2death.ge(0),a.time2death.le(90).astype(float),np.nan)
    a['alt']=a.y
    return mammals(a,MOUSE)

def human(folder):
    a=pd.read_csv(folder/'pbcseq.csv').dropna(subset=['hepato','spiders','edema']).copy()
    a['cluster']='pbc/'+a.id.astype(str)
    a['z']=code(a.hepato,a.spiders,a.edema.gt(0))
    a['time']=a.day/365.25
    a['age']+=a.time
    a['dt']=4.
    rem=a.futime-a.day
    a['y']=np.where(rem>1461,0.,np.where(a.status.eq(2),1.,np.nan))
    a['alt']=np.where((rem<=1461)&a.status.eq(1),1.,a.y)
    base,pairs=mammals(a,HUMAN)
    return base[base.day.eq(0)],pairs

def forest(folder,state):
    plots=pd.read_csv(folder/f'{state}_PLOT.zip',dtype={'CN':str},
        usecols='CN MEASYEAR MEASMON REMPER UNITCD COUNTYCD PLOT'.split()).set_index('CN')
    a=pd.read_csv(folder/f'{state}_TREE.zip',dtype={s:str for s in ['CN','PREV_TRE_CN','PLT_CN']},
        usecols='CN PREV_TRE_CN PLT_CN SPCD STATUSCD AGENTCD CR CCLCD CULL BHAGE'.split())
    a=a.join(plots,on='PLT_CN')
    prev=dict(zip(a.CN,a.PREV_TRE_CN))
    def root(x):
        for _ in range(60):
            y=prev.get(x)
            if pd.isna(y):return x
            x=y
        raise ValueError('cycle')
    ok=a.CR.between(0,100)&a.CCLCD.between(1,5)&a.CULL.between(0,100)&a.STATUSCD.eq(1)
    a['z']=np.where(ok,code(a.CR.lt(30),a.CCLCD.ge(4),a.CULL.gt(0)),np.nan)
    first=a[ok & a.MEASYEAR.ge(2000) & a.BHAGE.between(1,998)]
    follow=a.loc[a.PREV_TRE_CN.notna(),'PREV_TRE_CN STATUSCD AGENTCD REMPER MEASYEAR MEASMON z'.split()]
    g=first.merge(follow,left_on='CN',right_on='PREV_TRE_CN',suffixes=('','2'))
    g['dt']=g.REMPER2.fillna(g.MEASYEAR2-g.MEASYEAR+(g.MEASMON2-g.MEASMON).fillna(0)/12)
    g=g[g.dt.between(8,12)].copy()
    g['id']=g.CN.map(root)
    g['cluster']=state+'/'+g.UNITCD.astype(str)+'/'+g.COUNTYCD.astype(str)+'/'+g.PLOT.astype(str)
    g['y']=np.where(g.STATUSCD2.isin([1,2]),g.STATUSCD2.eq(2).astype(float),np.nan)
    g['alt']=np.where(g.y.eq(1)&g.AGENTCD2.eq(80),0.,g.y)
    g['age']=g.BHAGE
    g['end']=g.z2
    names=pd.read_csv(folder/'species13.csv',encoding='latin1',usecols=['SPCD','GENUS','SPECIES'])
    g=g.merge(names,on='SPCD',validate='m:1')
    g['species']=g.GENUS+' '+g.SPECIES
    g=g[g.species.str.fullmatch('[A-Z][a-z-]+ [a-z-]+',na=False)&~g.SPECIES.isin(['sp','spp'])]
    assert not g.CN.duplicated().any()
    return g.sort_values('MEASYEAR').drop_duplicates('id'),g.dropna(subset=['end'])

def main(folder):
    sets=[mouse(folder),human(folder)]
    for state in ['OR','WA']:
        cache=folder/f'panels23_{state}.pkl'
        # Always reconstruct from public archives.
        sets.append(forest(folder,state))
    common=['species','cluster','age','z','dt']
    base=pd.concat([x[common+['y','alt']] for x,_ in sets],ignore_index=True)
    pairs=pd.concat([y[common+['end']] for _,y in sets],ignore_index=True)
    for t in (base,pairs):
        t['train']=t.cluster.map(split)
        t['z']=t.z.astype(int)
    pairs['end']=pairs.end.astype(int)
    eligible=pd.concat([pairs[pairs.train].groupby('species').size().rename('training_pairs'),
                        base[~base.train].groupby('species').size().rename('test_baselines')],axis=1).fillna(0)
    eligible['used']=(eligible.training_pairs>=150)&(eligible.test_baselines>=100)
    eligible.to_csv(OUT/'screen.csv')
    chosen=eligible[eligible.used].index
    print(eligible.loc[chosen])
    base=base[base.species.isin(chosen)].reset_index(drop=True)
    pairs=pairs[pairs.species.isin(chosen)].reset_index(drop=True)
    base[['species','cluster','age','z','dt','train']].to_csv(folder/'base23.csv',index=False)
    base[['y','alt']].to_csv(folder/'outcomes23.csv',index=False)
    pairs.to_csv(folder/'pairs23.csv',index=False)

if __name__=='__main__':main(Path(sys.argv[1]))

