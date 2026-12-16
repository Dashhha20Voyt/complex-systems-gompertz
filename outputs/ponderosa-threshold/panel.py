"""Rebuild one baseline tree per new FIA plot and interval-coded 365-day outcomes."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd

OUT = Path(__file__).resolve().parent
ROOT = OUT.parents[1]
DATA = ROOT/'work/g7src'
sys.path.insert(0,str(OUT.parent/'remaining-risk'))
from cohorts import key, climate_info

STATES = 'AZ CO ID MT ND NE NM NV OR SD UT WA WY'.split()
PREVIOUS = OUT.parent/'structural-balance'

def new_plots(st, exclude):
    p = pd.read_csv(DATA/f'{st}_PLOT.zip',
                    usecols='CN PREV_PLT_CN STATECD UNITCD COUNTYCD PLOT MEASYEAR MEASMON MEASDAY PLOT_STATUS_CD'.split(),
                    dtype={'CN':str,'PREV_PLT_CN':str})
    p['date'] = pd.to_datetime(dict(year=p.MEASYEAR,month=p.MEASMON,day=p.MEASDAY),errors='coerce')
    p = p[p.date.notna() & p.MEASYEAR.ge(2000) & p.PLOT_STATUS_CD.eq(1)].copy()
    p['unit'] = p[['STATECD','UNITCD','COUNTYCD','PLOT']].astype(str).agg('-'.join,axis=1)
    p = p[~p.unit.isin(exclude)]
    p['county'] = p.STATECD.astype(str).str.zfill(2)+p.COUNTYCD.astype(str).str.zfill(3)
    nxt = p[p.PREV_PLT_CN.notna() & ~p.PREV_PLT_CN.duplicated(keep=False)]
    out = p.merge(nxt[['PREV_PLT_CN','CN','unit','date']],left_on=['CN','unit'],
                  right_on=['PREV_PLT_CN','unit'],suffixes=('','2'),validate='1:1')
    return out[(out.date2-out.date).dt.days.ge(365)][['unit','county','CN','CN2','date','date2']]

def forest(st,exclude,cross,climate,expanded=False):
    pairs = new_plots(st,exclude)
    cols = 'CN PLT_CN PREV_TRE_CN SPCD STATUSCD BHAGE DIA CR MORTYR'.split()
    blocks = pd.read_csv(DATA/f'{st}_TREE.zip',usecols=cols,dtype={k:str for k in cols[:3]},chunksize=180000)
    t = pd.concat([x[x.SPCD.eq(122)] for x in blocks],ignore_index=True)
    eligible = t.STATUSCD.eq(1) & t.DIA.gt(0) & t.CR.between(0,100) & (t.BHAGE.between(20,49)|t.BHAGE.between(100,149))
    d = t[eligible].merge(pairs.rename(columns={'CN':'PLT_CN'}),on='PLT_CN',validate='m:1')
    if d.empty:
        return None
    visits = d[['PLT_CN','date','county']].drop_duplicates().copy()
    def label(row):
        begin = row.date.year*12+row.date.month-1
        div = cross.get(row.county)
        vals = [climate.get((div,m),np.nan) for m in range(begin,begin+12)]
        if not np.isfinite(vals).all():
            return None
        return 'dry' if (np.array(vals)<=-2).sum()>=3 else 'ordinary'
    visits['weather'] = [label(row) for row in visits.itertuples()]
    d = d.merge(visits[['PLT_CN','weather']],on='PLT_CN',validate='m:1').dropna(subset='weather').copy()
    if d.empty:
        return None
    d['rank'] = d.CN.map(lambda x:key('pine-tree-v1|'+x))
    d['old'] = d.BHAGE.ge(100).astype(int)
    d['cell'] = d.DIA.lt(10).astype(int)+2*d.CR.lt(30).astype(int)
    d = d.sort_values(['date','PLT_CN','rank','CN'])
    if expanded:
        d = d[d.PLT_CN.eq(d.groupby('unit').PLT_CN.transform('first'))].copy()
        d['by_cell'] = ~d.duplicated(['unit','cell'])
        d['by_age'] = ~d.duplicated(['unit','old'])
        d = d[d.by_cell|d.by_age].copy()
    else:
        d = d.drop_duplicates('unit')
    nxt = t[t.PREV_TRE_CN.notna() & ~t.PREV_TRE_CN.duplicated(keep=False)]
    d = d.merge(nxt[['PREV_TRE_CN','PLT_CN','STATUSCD','MORTYR']],
                left_on=['CN','CN2'],right_on=['PREV_TRE_CN','PLT_CN'],
                how='left',suffixes=('','2'),validate='1:1')
    end = d.date+pd.Timedelta(days=365)
    y = d.MORTYR2
    valid = y.between(d.date.dt.year,d.date2.dt.year)
    year = y.where(valid,2000).astype(int).astype(str)
    first = pd.concat([pd.to_datetime(year+'-01-01'),d.date+pd.Timedelta(days=1)],axis=1).max(axis=1)
    last = pd.concat([pd.to_datetime(year+'-12-31'),d.date2],axis=1).min(axis=1)
    valid &= first.le(last)
    dead,alive = d.STATUSCD2.eq(2),d.STATUSCD2.eq(1)
    d['lo'] = (dead & ((valid & last.le(end))|d.date2.le(end))).astype(int)
    d['hi'] = (~alive & ~(dead & valid & first.gt(end))).astype(int)
    d['status'] = np.select([alive,dead & valid,dead,d.STATUSCD2.eq(3)],
                            ['alive','dead_year','dead_unknown_year','removed'], default='unresolved')
    d['state'] = st
    fields = ['unit','county','state','weather','date','date2','BHAGE','DIA','CR','old','cell','lo','hi','status']
    return d[fields+(['by_cell','by_age'] if expanded else [])]

def build(expanded=False):
    exclusions = set()
    old=[PREVIOUS/(fn+'.csv.gz') for fn in ['structure','validation']]
    if all(p.is_file() for p in old):
        for path in old:
            p = pd.read_csv(path,usecols=['unit','species'])
            exclusions.update(p.loc[p.species.ne('Mus musculus'),'unit'])
    else:
        exclusions.update(pd.read_csv(OUT/'excluded-plots.csv.gz').unit)
    cross,climate = climate_info()
    frames=[]
    for st in STATES:
        d=forest(st,exclusions,cross,climate,expanded)
        print(st,len(d) if d is not None else 0,flush=True)
        if d is not None:
            frames.append(d)
    g = pd.concat(frames,ignore_index=True)
    assert not set(g.unit).intersection(exclusions)
    if not expanded:
        assert g.unit.is_unique
    counties = g[['state','county']].drop_duplicates().copy()
    counties['rank'] = counties.county.map(lambda x:key('pine-county-v1|'+x))
    counties = counties.sort_values(['state','rank','county'])
    counties['geo'] = np.where(counties.groupby('state').cumcount()%2==0,'C','V')
    g = g.merge(counties[['county','geo']],on='county',validate='m:1')
    g['site'] = g.unit.map(lambda x:'CV'[key('pine-site-v1|'+x)%2])
    assert g.groupby('county').geo.nunique().max()==1 and g.lo.le(g.hi).all()
    if expanded:
        d = g[(g.geo.eq('C')&g.by_cell)|(g.geo.eq('V')&g.by_age)].copy()
        assert not d[d.geo.eq('C')].duplicated(['unit','cell']).any()
        assert not d[d.geo.eq('V')].duplicated(['unit','old']).any()
        primary=pd.read_csv(OUT/'panel.csv.gz')[['unit','geo']]
        assert len(primary.merge(d[['unit','geo']].drop_duplicates(),validate='1:1'))==len(primary)==d.unit.nunique()
        d.to_csv(OUT/'panel-expanded.csv.gz',index=False)
    else:
        g.to_csv(OUT/'panel.csv.gz',index=False)
        pd.Series(sorted(exclusions),name='unit').to_csv(OUT/'excluded-plots.csv.gz',index=False)

if __name__=='__main__':
    build('--expanded' in sys.argv)
