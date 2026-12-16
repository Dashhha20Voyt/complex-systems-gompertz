"""Private working tables. No subject-level data are written to the report directory."""
from pathlib import Path
import numpy as np
import pandas as pd
import zipfile,io,sys
from source23 import code,split,MOUSE,HUMAN
D=Path(__file__).resolve().parent
PLANT='Plantago lanceolata'
raw=Path(sys.argv[1]);cache=Path(sys.argv[2])
b=pd.concat([pd.read_csv(raw/'base23.csv'),pd.read_csv(raw/'outcomes23.csv')],axis=1)
pairs=pd.read_csv(raw/'pairs23.csv')
b=b[b.species!=MOUSE].copy()
b['first']=True
b['id']=np.arange(len(b)).astype(str)
b['region']='original'
ext=pd.read_csv(cache/'external.csv')
ext['train']=False
ext['id']='ext'+ext.index.astype(str)
ext['first']=True
sys.path.extend(str(f) for f in raw.glob('*.whl'))
import rdata
with zipfile.ZipFile(raw/'mouse12b.zip') as archive:
    data=archive.read(next(n for n in archive.namelist() if n.endswith('RData')))
m=rdata.read_rda(io.BytesIO(data))['merged_dat']
groups=[s.split() for s in [
'Alopecia Loss_of_fur_colour Dermatitis Loss_of_whiskers Coat_condition Piloerection',
'Kyphosis Tail_stiffening Gait_disorders Tremor Forelimb_grip_strength Vestibular_disturbance',
'Cataracts Corneal_capacity Eye_discharge_swelling Microphthalmia Vision_loss Menace_reflex']]
m=m[m.age_assess.gt(0)].dropna(subset=sum(groups,[])).copy()
m['cluster']='mouse/'+m.data_type.astype(str)
m['id']=m.cluster+'/'+m['Mouse.ID'].astype(str)
m['z']=code(*[m[g].max(axis=1).ge(.5) for g in groups])
m['age']=m.age_assess/365.25
m['dt']=180/365.25
m['species']=MOUSE
m['train']=m.cluster.map(split)
m=m.sort_values(['id','age'])
m['first']=~m.id.duplicated()
m['y']=m.time2death.le(180).astype(float).where(m.time2death.ge(0))
m['alt']=m.y
m['early']=m.time2death.le(90).astype(float).where(m.time2death.ge(0))
m['region']='original'
assert not m.duplicated(['id','age']).any()
print('Mouse visits, known, individuals',len(m),m.y.count(),m.id.nunique())
print(m.groupby(['train','first']).agg(n=('y','count'),dead=('y','sum'),animals=('id','nunique')))
# Add 2-year outcomes for the original PBC baseline. Verify exact alignment.
p=pd.read_csv(raw/'pbcseq.csv').dropna(subset=['hepato','spiders','edema']).sort_values(['id','day'])
p=p[p.day==0].copy()
assert np.allclose(p.age,b[b.species.eq(HUMAN)].age)
assert (code(p.hepato,p.spiders,p.edema.gt(0)).values==b[b.species.eq(HUMAN)].z.values).all()
assert np.allclose(np.where(p.futime>1461,0.,np.where(p.status.eq(2),1.,np.nan)),b[b.species.eq(HUMAN)].y,equal_nan=True)
b.loc[b.species.eq(HUMAN),'early']=np.where(p.futime>730.5,0.,np.where(p.status.eq(2),1.,np.nan))
# Plant baseline at month 1. Half of the next 11 months falls between surveys.
a=pd.read_csv(cache/'plant.csv')
a=a[(a.Individual!=90)&a.Month.between(1,12)].copy()
a['id']='plant/'+a.Individual.astype(str)
a['age']=a.Age.eq('old').astype(float)
a['cluster']='plant/'+a.Block.str[0]
a['train']=~a.Block.str.startswith('3')
a['species']=PLANT
a['z']=code(a['Total Leaf #'].le(33),a['# Rosettes'].le(3),a.SPAD.le(33))
a['z']=a.z.where(a[['Total Leaf #','# Rosettes','SPAD']].notna().all(axis=1)&a.Mortality.eq('alive')&a['Total Leaf #'].mod(1).eq(0))
a=a.sort_values(['id','Month'])
a['end']=a.groupby('id').z.shift(-1)
a['dt']=1/12
assert a.groupby('id').Month.diff().dropna().eq(1).all()
pairs=pd.concat([pairs,a.dropna(subset=['z','end'])[pairs.columns]],ignore_index=True)
p=a[a.Month.eq(1)&a.z.notna()].copy()
for col,t in [('y',12),('early',6)]:
    status=a[a.Month.eq(t)].set_index('id').Mortality
    assert status.notna().all()
    p[col]=p.id.map(status.eq('dead')).astype(float)
p['alt']=p.y;p['dt']=11/12;p['region']='original';p['first']=True
cols=['species','id','cluster','region','age','z','dt','train','first','y','early','alt']
allb=pd.concat([v.reindex(columns=cols) for v in [b,ext,m,p]],ignore_index=True)
allb['z']=allb.z.astype(int)
assert not set(allb[allb.train].cluster)&set(allb[~allb.train].cluster)
allb.to_csv(cache/'base.csv',index=False)
pairs.to_csv(cache/'pairs.csv',index=False)
print('Plant baseline',p.groupby(['train','age']).y.agg(['size','sum']))
print('Other states',ext.groupby('species').y.count())

