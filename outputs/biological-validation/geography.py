"""External FIA validation. Use the same first-occasion extraction as XXIII."""
import sys,hashlib,json
from pathlib import Path
import pandas as pd
from source23 import forest
raw=Path(sys.argv[1]);cache=Path(sys.argv[2]);cache.mkdir(parents=True,exist_ok=True)
species=set(pd.read_csv(raw/'base23.csv').species)
urls={};rows=[]
for state in 'AZ CO ID MT NM NV SD UT WY'.split():
    for suffix in ['PLOT','TREE']:
        f=raw/(state+'_'+suffix+'.zip')
        urls[f.name]=['https://apps.fs.usda.gov/fia/datamart/CSV/'+f.name,hashlib.sha256(f.read_bytes()).hexdigest()]
    b,_=forest(raw,state)
    b=b[b.species.isin(species)].copy()
    print(state,len(b),flush=True)
    b['region']=state
    rows.append(b[['species','cluster','age','z','dt','y','alt','region']])
pd.concat(rows).to_csv(cache/'external.csv',index=False)
Path(__file__).with_name('geography_sources.json').write_text(json.dumps(urls,indent=2))

