"""Prepare stage measurements known by the prediction date."""
from pathlib import Path
import io, sys, zipfile
import numpy as np
import pandas as pd
import rdata

ROOT = Path(__file__).resolve().parent
MODULES = {
    'coat':['Alopecia','Loss_of_fur_colour','Dermatitis','Loss_of_whiskers','Coat_condition','Piloerection'],
    'movement':['Kyphosis','Tail_stiffening','Gait_disorders','Tremor','Forelimb_grip_strength','Vestibular_disturbance'],
    'eyes':['Cataracts','Corneal_capacity','Eye_discharge_swelling','Microphthalmia','Vision_loss','Menace_reflex'],
    'body':['Tumours','Distended_abdomen','Body_condition_score','Rectal_prolapse','Vaginal_uterine_penile_prolapse','Diarrhoea'],
    'respiration':['Nasal_discharge','Breathing_rate_depth']
}
ITEMS = sum(MODULES.values(),[])

def mice(folder):
    with zipfile.ZipFile(folder/'mouse12b.zip') as archive:
        data = archive.read(next(n for n in archive.namelist() if n.endswith('RData')))
    g = rdata.read_rda(io.BytesIO(data))['merged_dat'].copy()
    assert len(set(ITEMS))==26
    g['animal'] = g.data_type.astype(str)+'_'+g['Mouse.ID'].astype(str)
    g = g.sort_values(['animal','age_assess'])
    assert not g.duplicated(['animal','age_assess']).any()
    assert g.groupby('animal').facility.nunique().max()==1
    complete = g[ITEMS].notna().all(axis=1)&g.age_assess.gt(0)
    prior = g.groupby('animal')
    gap = g.age_assess-prior.age_assess.shift()
    previous = prior[ITEMS].shift()
    changes = g[ITEMS]-previous
    g['damage'] = changes.clip(lower=0).mean(axis=1)*90/gap
    g['recovery'] = (-changes).clip(lower=0).mean(axis=1)*90/gap
    g['gap'] = gap
    g['age'] = g.age_assess/365.25
    g['mean'] = g[ITEMS].mean(axis=1)
    for name,cols in MODULES.items():
        g[name] = g[cols].mean(axis=1)
    g['worst'] = g[list(MODULES)].max(axis=1)
    g['cluster'] = g.data_type.astype(str)
    g['dt'] = 1.
    known = g.time2death.notna()&g.time2death.ge(0)
    g['y'] = g.time2death.le(90).astype(int)
    pairs = complete&previous.notna().all(axis=1)&gap.between(14,200)&(g.age_assess>gap)
    assert np.allclose((g.damage-g.recovery)[pairs],((g['mean']-previous.mean(axis=1))*90/gap)[pairs])
    frames = []
    for key,mask in [('first',complete),('repeat',pairs)]:
        frame = g[mask].drop_duplicates('animal').copy()
        frame = frame[known.loc[frame.index]].copy()
        frame['sample'] = key
        frames.append(frame)
    selected = ['sample','facility','sex','strain','cluster','dt','y','age','mean','worst','damage','recovery','gap']+list(MODULES)+ITEMS
    out = pd.concat(frames)[selected]
    assert out[['facility','strain']].notna().all().all()
    print(out.groupby('sample').agg({'y':['size','sum'],'facility':'nunique','strain':'nunique','cluster':'nunique'}))
    out.to_csv(folder/'mice18.csv',index=False)

def human(folder,cycle):
    demo = pd.read_sas(folder/f'DEMO{cycle}.xpt')[['SEQN','RIDAGEYR','RIAGENDR','SDMVSTRA','SDMVPSU']]
    grip = pd.read_sas(folder/f'MGX{cycle}.xpt')
    rows = []
    for line in (folder/(cycle+'.dat')).read_text().splitlines():
        if line[14]!='1':
            continue
        months = line[39:].split()
        if len(months)==1:
            months = [months[0][:3],months[0][3:]]
        assert len(months)==2
        if months[1]!='.' and line[15] in '01':
            rows.append((int(line[:6]),int(line[15]),float(months[1])))
    linked = pd.DataFrame(rows,columns=['SEQN','dead','months'])
    g = demo.merge(grip,on='SEQN',validate='1:1').merge(linked,on='SEQN',validate='1:1')
    g = g[g.RIDAGEYR.between(40,79)&g.MGDCGSZ.notna()&(g.dead.eq(1)|g.months.ge(48))].copy()
    hands = pd.DataFrame({h:g[[f'MGXH{h}T{j}' for j in (1,2,3)]].max(axis=1) for h in (1,2)})
    assert np.allclose(hands.sum(axis=1),g.MGDCGSZ)
    g['weak'] = hands.min(axis=1)
    g['strong'] = hands.max(axis=1)
    g['total'] = hands.sum(axis=1)
    g['asymmetry'] = (g.strong-g.weak)/g.total
    g['male'] = g.RIAGENDR.eq(1).astype(int)
    g['age'] = g.RIDAGEYR
    g['cluster'] = cycle+'_'+g.SDMVSTRA.astype(str)+'_'+g.SDMVPSU.astype(str)
    g['cycle'] = cycle
    g['y'] = (g.dead.eq(1)&g.months.le(48)).astype(int)
    g['dt'] = 1.
    return g['cycle cluster age male weak strong total asymmetry y dt'.split()]

if __name__=='__main__':
    folder = Path(sys.argv[1])
    mice(folder)
    g = pd.concat([human(folder,k) for k in 'GH'])
    print(g.groupby('cycle').y.agg(['size','sum']))
    g.to_csv(folder/'humans17.csv',index=False)


