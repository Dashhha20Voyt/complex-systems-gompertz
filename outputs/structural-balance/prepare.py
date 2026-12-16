"""Rebuild baseline and outcome files separately from local archives; no fitting."""
from pathlib import Path
import io
import sys
import zipfile
import numpy as np
import pandas as pd

OUT = Path(__file__).resolve().parent
ROOT = OUT.parents[1]
DATA = ROOT / 'work/g7src'
sys.path.insert(0, str(OUT.parent/'remaining-risk'))
from cohorts import climate_info, key

def pairs_for(state, cross, climate):
    p = pd.read_csv(DATA/f'{state}_PLOT.zip', usecols='CN PREV_PLT_CN STATECD UNITCD COUNTYCD PLOT MEASYEAR MEASMON MEASDAY PLOT_STATUS_CD'.split(),
                    dtype={'CN':str, 'PREV_PLT_CN':str})
    p['date'] = pd.to_datetime(dict(year=p.MEASYEAR,month=p.MEASMON,day=p.MEASDAY),errors='coerce')
    p = p[p.PLOT_STATUS_CD.eq(1) & p.MEASYEAR.ge(2000) & p.date.notna()].copy()
    p['unit'] = p[['STATECD','UNITCD','COUNTYCD','PLOT']].astype(str).agg('-'.join,axis=1)
    n = p[p.PREV_PLT_CN.notna() & ~p.PREV_PLT_CN.duplicated(keep=False)]
    g = p.merge(n[['CN','PREV_PLT_CN','unit','date']],left_on=['CN','unit'],right_on=['PREV_PLT_CN','unit'],
                suffixes=('','2'),validate='1:1')
    g = g[(g.date2-g.date).dt.days.ge(365)].copy()
    divisions = (g.STATECD.astype(str).str.zfill(2)+g.COUNTYCD.astype(str).str.zfill(3)).map(cross)
    labels = []
    for d,t in zip(divisions,g.date):
        begin = t.year*12+t.month-1
        x = np.array([climate.get((d,m),np.nan) for m in range(begin, begin+12)])
        labels.append(('dry' if (x<=-2).sum()>=3 else 'ordinary') if np.isfinite(x).all() else None)
    g['weather'] = labels
    return g.dropna(subset='weather').sort_values(['date','CN']).drop_duplicates('unit')

def forest(state, cross, climate):
    p = pairs_for(state,cross,climate)
    t = pd.read_csv(DATA/f'{state}_TREE.zip',usecols='CN PLT_CN PREV_TRE_CN SPCD STATUSCD BHAGE DIA CR MORTYR AGENTCD'.split(),
                    dtype={i:str for i in ['CN','PLT_CN','PREV_TRE_CN']})
    t = t[t.SPCD.isin([122,202])].copy()
    d = t[t.STATUSCD.eq(1) & (t.BHAGE.between(20,49)|t.BHAGE.between(100,149)) & t.DIA.gt(0) & t.CR.between(0,100)].merge(
        p[['CN','CN2','unit','date','date2','weather']].rename(columns={'CN':'PLT_CN'}),on='PLT_CN',validate='m:1')
    d['old'] = d.BHAGE.ge(100).astype(int)
    d['rank'] = d.CN.map(lambda x:key('balance-tree|'+x))
    d = d.sort_values(['rank','CN']).drop_duplicates(['unit','SPCD','old'])
    n = t[t.PREV_TRE_CN.notna() & ~t.PREV_TRE_CN.duplicated(keep=False)]
    d = d.merge(n[['PREV_TRE_CN','PLT_CN','SPCD','STATUSCD','MORTYR','AGENTCD']],
                left_on=['CN','CN2','SPCD'],right_on=['PREV_TRE_CN','PLT_CN','SPCD'],how='left',suffixes=('','2'),validate='1:1')
    d['A'],d['B'] = d.DIA.lt(10),d.CR.lt(30)
    d['species'] = d.SPCD.map({122:'Pinus ponderosa',202:'Pseudotsuga menziesii'})
    d['group'] = state+'/'+d.weather
    y = d.MORTYR2
    valid = y.between(d.date.dt.year,d.date2.dt.year)
    year = y.where(valid,2000).astype(int).astype(str)
    start = pd.concat([pd.to_datetime(year+'-01-01'),d.date+pd.Timedelta(days=1)],axis=1).max(axis=1)
    stop = pd.concat([pd.to_datetime(year+'-12-31'),d.date2],axis=1).min(axis=1)
    valid &= start.le(stop)
    end = d.date+pd.Timedelta(days=365)
    dead,alive = d.STATUSCD2.eq(2), d.STATUSCD2.eq(1)
    d['total_lo'] = dead & ((valid & stop.le(end))|d.date2.le(end))
    d['total_hi'] = ~alive & ~(dead & valid & start.gt(end))
    fire = dead & d.AGENTCD2.between(30,39)
    other = dead & (d.AGENTCD2.between(10,29)|d.AGENTCD2.between(40,69)|d.AGENTCD2.between(80,89))
    for col,yes,no in [('focal',fire,other),('rest',other,fire)]:
        d[col+'_lo'] = d.total_lo & yes
        d[col+'_hi'] = d.total_hi & ~no
    return d

def mice():
    sys.path.extend(str(f) for f in DATA.glob('*.whl'))
    import rdata
    with zipfile.ZipFile(DATA/'mouse12b.zip') as archive:
        raw = archive.read(next(n for n in archive.namelist() if n.endswith('RData')))
    g = rdata.read_rda(io.BytesIO(raw))['merged_dat'].copy()
    g['unit'] = g.data_type.astype(str)+'/'+g['Mouse.ID'].astype(str)
    assert not g.duplicated(['unit','age_assess']).any()
    g['last'] = g.groupby('unit').age_assess.transform('max')
    g['death'] = g.groupby('unit').age_death.transform('max')
    assert (g.groupby('unit').age_death.nunique()<=1).all()
    # Seven records in the source imply that an examination followed death.
    # Preserve their vital observations; an inconsistent death date supplies no endpoint.
    g['death'] = g.death.where(g.death.ge(g['last']))
    d = g[(g.age_assess.between(365,600,inclusive='left')|g.age_assess.between(730,965,inclusive='left'))].dropna(
        subset=['Tumours','Kyphosis','Gait_disorders','facility','sex','strain','diet','data_type']).copy()
    d['old'] = d.age_assess.ge(730).astype(int)
    d = d.sort_values('age_assess').drop_duplicates(['unit','old']).copy()
    d['species'] = 'Mus musculus'
    d['group'] = d[['data_type','facility','sex','strain','diet']].astype(str).agg('/'.join,axis=1)
    d['A'],d['B'] = d.Tumours.gt(0),d[['Kyphosis','Gait_disorders']].max(axis=1).gt(0)
    delay = d.death-d.age_assess
    assert not (delay < -0.01).any()
    d['total_lo'] = delay.le(365)
    d['total_hi'] = d.total_lo|~(delay.gt(365)|(d['last']-d.age_assess).ge(365))
    for c in ['focal','rest']:
        d[c+'_lo'] = False
        d[c+'_hi'] = d.total_hi
    return d

if __name__=='__main__':
    cross,climate = climate_info()
    g = pd.concat([mice()]+[forest(s,cross,climate) for s in ['AZ','CO','NM']],ignore_index=True)
    g['arm'] = g.unit.map(lambda s:'DV'[key('balance-v1|'+s)%2])
    ids = ['species','group','unit','old','arm']
    outcomes = [p+'_'+s for p in ['total','focal','rest'] for s in ['lo','hi']]
    assert not g.duplicated(ids).any()
    assert g.groupby('unit').arm.nunique().max()==1
    for p in ['total','focal','rest']:
        assert (g[p+'_lo']<=g[p+'_hi']).all()
    assert (g.focal_lo.astype(int)+g.rest_lo.astype(int)<=g.total_lo).all()
    for c in outcomes+['A','B']:
        g[c]=g[c].astype(int)
    for arm,cols,fn in [('D',['A','B'],'structure'),('V',outcomes,'validation')]:
        g.loc[g.arm.eq(arm),ids+cols].to_csv(OUT/(fn+'.csv.gz'),index=False)
    print(g.groupby(['species','arm']).size().to_string())
