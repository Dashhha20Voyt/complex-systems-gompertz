from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import urllib.request
import hashlib
import json

OUT=Path(__file__).resolve().parent
RAW=OUT.parents[1]/'work/two-assays'
urls={}
for year,suffix,demo,lab in [(1999,'A','DEMO','LAB18'),(2001,'B','DEMO_B','L40_B')]:
    for file in [demo,lab,'SSCYST_'+suffix,'SMQ' if year==1999 else 'SMQ_B']:
        urls[file+'.xpt']=f'https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/{year}/DataFiles/{file}.xpt'
    urls[f'mort_{year}.dat']=f'https://ftp.cdc.gov/pub/Health_Statistics/NCHS/datalinkage/linked_mortality/NHANES_{year}_{year+1}_MORT_2019_PUBLIC.dat'
def get(item):
    name,url=item
    path=RAW/name
    if not path.exists():
        with urllib.request.urlopen(url,timeout=40) as r:data=r.read()
        if name.endswith('.xpt'):assert data.startswith(b'HEADER RECORD')
        else: assert data[:6].strip().isdigit()
        path.write_bytes(data)
    return name,{'url':url,'sha256':hashlib.sha256(path.read_bytes()).hexdigest()}
if __name__=='__main__':
    RAW.mkdir(exist_ok=True,parents=True)
    with ThreadPoolExecutor(8) as pool:
        manifest=dict(pool.map(get,urls.items()))
    (OUT/'human_sources.json').write_text(json.dumps(manifest,indent=2))
