"""Descriptive within-event forecast check and climate histories. No model fitting."""
from pathlib import Path
import re
import sys
import numpy as np
import pandas as pd


def main(out,cache):
    p=pd.read_csv(out/'predictions.csv')
    o=pd.read_csv(out/'observations.csv')
    d=p[p.base3.notna()].merge(o[['eid','outcome3']],on='eid',validate='many_to_one')
    records=[]
    for (mode,part),g in d.groupby(['mode','part']):
        for model in ['base3','tail3']:
            avg=g.groupby(['site','year'])[model].transform('mean')
            diff=(avg-g.outcome3)**2-(g[model]-g.outcome3)**2
            gains=diff.groupby([g.site,g.year]).mean().groupby('site').mean()
            records.append(dict(mode=mode,part=part,model=model,within_event_gain=gains.mean()))
    pd.DataFrame(records).to_csv(out/'within_event.csv',index=False)
    if (cache/'legacy_events.csv').exists():
        event=pd.read_csv(cache/'legacy_events.csv')
        c=pd.read_csv(out/'annual_climate.csv')
        event=event[event.SiteID.isin(c.site)].rename(columns={'SiteID':'site','Year':'author_label'})
        series=[]
        for t in event.itertuples():
            obs=c[(c.site==t.site)&c.year.between(t.start_year-1,t.end_year+3)].copy()
            obs['author_label']=t.author_label
            obs['offset_from_start']=obs.year-t.start_year
            series.append(obs)
        pd.concat(series,ignore_index=True).to_csv(out/'legacy_climate_windows.csv',index=False)
    if (cache/'noaa.txt').exists():
        refs=[]
        for t in pd.read_csv(out/'noaa_sources.csv').itertuples():
            raw=(cache/(t.site+'.txt')).read_text(encoding='utf-8-sig',errors='replace')
            def field(key):
                matches=re.findall(r'^#\s*'+key+r':\s*([^\r\n]*)',raw,flags=re.M)
                return ' | '.join(k.strip() for k in matches if k.strip() and not k.strip().startswith('#'))
            refs.append(dict(site=t.site,investigators=t.investigators,dataset_doi=t.dataset_doi,
                             title=field('Study_Name'),noaa=field('NOAA_Landing_Page'),
                             publication=field('Published_Title'),publication_doi=field('DOI'),
                             retrieved='2026-12-11'))
        pd.DataFrame(refs).to_csv(out/'references_noaa.csv',index=False)


if __name__=='__main__':main(*map(Path,sys.argv[1:3]))
