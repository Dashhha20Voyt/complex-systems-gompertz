"""Rebuild analytic tables from FIA state CSV ZIPs and NOAA climate divisions."""
from pathlib import Path
import numpy as np
import pandas as pd

OUT = Path(__file__).resolve().parent
ROOT = OUT.parents[1]
RAW = ROOT / 'work/g7src'
NOAA = ROOT / 'work/onset-cause'
OLD = ROOT / 'outputs/multi-age/panel.csv.gz'
IDS = ['CN', 'PLT_CN', 'PREV_TRE_CN']
DAMAGE = [f'DMG_AGENT{i}_CD_PNWRS' for i in [1,2,3]] + [f'DAMAGE_AGENT_CD{i}' for i in [1,2,3]]
LOCATION = ['DAMLOC1','DAMLOC2','DAMLOC1_PNWRS','DAMLOC2_PNWRS','DAMTYP1','DAMTYP2']

def weather(df):
    county = pd.read_csv(NOAA/'county-to-climdivs.txt',skiprows=3,sep=r'\s+',dtype=str)
    if county.POSTAL_FIPS_ID.duplicated().any():
        raise ValueError('Ambiguous county mapping')
    mapping = county.set_index('POSTAL_FIPS_ID').CLIMDIV_ID.to_dict()
    climate = {}
    for line in (NOAA/'climdiv-pdsidv-v1.0.0-20261207').read_text().splitlines():
        parts = line.split()
        if len(parts)==13:
            climate.update({(parts[0][:4],int(parts[0][-4:])*12+i):float(v)
                            for i,v in enumerate(parts[1:]) if float(v)>-90})
    def summary(row):
        state, _, county, _ = row.site.split('-')
        div = mapping.get(f'{int(state):02d}{int(county):03d}')
        m = int(np.floor(row.t*12 + 1.e-6))
        def dry(start,stop):
            values = [climate.get((div,k),np.nan) for k in range(start,stop)]
            return np.mean(np.array(values)<=-2) if np.isfinite(values).all() else np.nan
        # 60 complete months per window. Skip the measurement month.
        return div,dry(m-120,m-60),dry(m-60,m),dry(m+1,m+61)
    env = df[['site','t']].drop_duplicates().copy()
    env[['division','dry_old','dry_recent','dry_follow']] = [summary(r) for r in env.itertuples()]
    return df.merge(env,on=['site','t'],validate='m:1')

def endpoint(df):
    dead, alive = df.status.eq(2), df.status.eq(1)
    date_ok = df.deathyear.lt(df.end) & (df.deathyear+1).gt(df.t)
    early = date_ok & (df.deathyear+1).le(df.t+5)
    possible = ~date_ok | df.deathyear.lt(df.t+5)
    natural = df.agent.isin([10,20,30,40,50,60])
    uncertain = ~natural & ~df.agent.eq(80)
    df['lo'] = (dead & natural & early).astype(int)
    df['hi'] = (~(dead|alive) | (dead & (natural|uncertain) & possible)).astype(int)
    df['all_lo'] = (dead & early).astype(int)
    df['all_hi'] = (~(dead|alive) | (dead & possible)).astype(int)
    assert (df.lo<=df.hi).all() and (df.end>=df.t+5).all()
    return df

def cores(state):
    p = pd.read_csv(RAW/f'{state}_PLOT.zip', usecols='CN PREV_PLT_CN STATECD UNITCD COUNTYCD PLOT MEASYEAR MEASMON ELEV'.split(),
                    dtype={'CN':str,'PREV_PLT_CN':str})
    # Require known month for both limits of the follow-up.
    p = p[p.MEASMON.between(1,12) & p.MEASYEAR.between(1990,2026)].copy()
    p['t'] = p.MEASYEAR+(p.MEASMON-.5)/12
    p['site'] = p[['STATECD','UNITCD','COUNTYCD','PLOT']].astype(str).agg('-'.join,axis=1)
    nxt = p[p.PREV_PLT_CN.notna() & ~p.PREV_PLT_CN.duplicated(False)]
    visits = p.merge(nxt[['CN','PREV_PLT_CN','t','site']],left_on=['CN','site'],right_on=['PREV_PLT_CN','site'],suffixes=('','_next'),validate='1:1')
    visits = visits[(visits.t_next-visits.t).between(8,12)]
    cols = IDS + 'SPCD STATUSCD HT ACTUALHT AGENTCD MORTYR BHAGE CR MIST_CL_CD DIA INC5YR_PNWRS INC10YR_PNWRS'.split() + DAMAGE + LOCATION
    records = pd.concat([r[r.SPCD.isin([122,202])] for r in pd.read_csv(RAW/f'{state}_TREE.zip',usecols=cols,dtype=dict.fromkeys(IDS,str),chunksize=180000)],ignore_index=True)
    alive = records[records.STATUSCD.eq(1) & records.BHAGE.between(10,998) & records.DIA.gt(0) &
                    records.INC5YR_PNWRS.between(1,999) & records.INC10YR_PNWRS.between(1,999) &
                    records.INC10YR_PNWRS.ge(records.INC5YR_PNWRS)].copy()
    alive['recent'] = alive.INC5YR_PNWRS*1.27/5
    alive['prior'] = (alive.INC10YR_PNWRS-alive.INC5YR_PNWRS)*1.27/5
    alive['slow'] = alive.prior-alive.recent
    alive['screened'] = alive[[DAMAGE[0],DAMAGE[3],'DAMLOC1','DAMLOC1_PNWRS']].eq(0).any(axis=1)
    alive['clean'] = (alive.screened & ~alive[DAMAGE+LOCATION].gt(0).any(axis=1) & alive.HT.gt(0) &
                      alive.HT.eq(alive.ACTUALHT) & alive.CR.between(21,100) & alive.MIST_CL_CD.eq(0))
    alive = alive.merge(visits[['CN','site','t','t_next','CN_next','ELEV']].rename(columns={'CN':'PLT_CN','t_next':'end'}),on='PLT_CN',validate='m:1')
    n = records[records.PREV_TRE_CN.notna() & ~records.PREV_TRE_CN.duplicated(False)]
    alive = alive.merge(n[['PREV_TRE_CN','PLT_CN','SPCD','STATUSCD','MORTYR','AGENTCD']].rename(columns={'PLT_CN':'CN_next','STATUSCD':'status','MORTYR':'deathyear','AGENTCD':'agent'}),left_on=['CN','CN_next','SPCD'],right_on=['PREV_TRE_CN','CN_next','SPCD'],how='left',validate='1:1',suffixes=('','_n'))
    parents = records.set_index('CN').PREV_TRE_CN.dropna().to_dict()
    def oldest(c):
        seen = set()
        while c in parents:
            if c in seen:
                raise ValueError('Cycle in tree links')
            seen.add(c)
            c = parents[c]
        return c
    alive['tree'] = alive.CN.map(oldest)
    # First eligible clean landmark for each individual; independent of outcome.
    alive = alive[alive.clean].sort_values('t').drop_duplicates('tree').copy()
    alive['state'] = state
    alive = alive.rename(columns={'BHAGE':'age','DIA':'diameter'})
    use = 'site state tree SPCD t end age diameter ELEV prior recent slow status deathyear agent'.split()
    return endpoint(alive[use].copy())

def age_panel(d):
    a = d[d.CR.between(21,100) & d.MIST_CL_CD.eq(0) &
          d['first'].isin(['intact','break']) & d.CRb.between(0,100) & d.MIST_CL_CDb.between(0,6)].copy()
    a['sign'] = (a['first'].eq('break') | a.CRb.le(20) | a.MIST_CL_CDb.gt(0)).astype(int)
    a['age'] += a.year1-a.year
    a['status'] = a['last'].map({'dead':2,'alive':1})
    a = a.rename(columns={'year1':'t','year2':'end','MORTYRc':'deathyear','AGENTCDc':'agent'})
    return weather(endpoint(a['site tree state SPCD age sign t end status deathyear agent'.split()].copy()))

if __name__=='__main__':
    old = pd.read_csv(OLD,dtype={'tree':str,'site':str})
    age_panel(old).to_csv(OUT/'age_panel.csv.gz',index=False)
    cohort = weather(pd.concat([cores(s) for s in ['OR','WA']],ignore_index=True))
    cohort['previous_site'] = cohort.site.isin(old.site)
    assert not cohort.tree.duplicated().any()
    cohort.to_csv(OUT/'cores.csv.gz',index=False)
    print(cohort.groupby(['state','previous_site']).agg(trees=('lo','size'),plots=('site','nunique'),events=('lo','sum'),possible=('hi','sum'),first=('t','min'),last=('t','max')).to_string())
