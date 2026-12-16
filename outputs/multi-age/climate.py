from pathlib import Path
import numpy as np
import pandas as pd

def attach(d,src):
    county=pd.read_csv(src/'county-to-climdivs.txt',skiprows=3,sep=r'\s+',dtype=str)
    county=county.set_index('POSTAL_FIPS_ID').CLIMDIV_ID.to_dict()
    climate={}
    for row in next(src.glob('climdiv-pdsidv-v*')).read_text().splitlines():
        fields=row.split()
        if len(fields)!=13:
            continue
        division=fields[0][:4]
        year=int(fields[0][-4:])
        if 1990<=year<=2026:
            climate.update({(division,year*12+i):float(v) for i,v in enumerate(fields[1:]) if float(v)>-90})
    def periods(row):
        s,_,c,_=row.site.split('-')
        division=county.get(f'{int(s):02}{int(c):03}')
        if division is None:
            return None,np.nan,np.nan
        # Only complete months strictly between the field visits.
        months=np.floor(np.array([row.year,row.year1,row.year2])*12+1e-6).astype(int)
        frac=[]
        for a,b in zip(months,months[1:]):
            v=[climate[(division,m)] for m in range(a+1,b)]
            frac.append(np.mean(np.array(v)<=-2))
        return division,*frac
    env=d[['site','year','year1','year2']].drop_duplicates().copy()
    env[['division','frac1','frac2']]=[periods(r) for r in env.itertuples()]
    return d.merge(env,validate='m:1')
