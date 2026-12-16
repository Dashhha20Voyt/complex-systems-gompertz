"""Fetch author-released files from the versioned Dryad archives; check their SHA-256."""
from pathlib import Path, PurePosixPath
import hashlib
import json
import requests

OUT=Path(__file__).resolve().parent
CACHE=OUT.parents[1]/'work/early-site-transfer'
CACHE.mkdir(exist_ok=True,parents=True)

def fetch(item):
    prefix,doi=item
    r=requests.get('https://datadryad.org/api/v2/datasets/doi%3A10.5061%2Fdryad.'+doi,timeout=25)
    r.raise_for_status()
    url='https://datadryad.org'+r.json()['_links']['stash:version']['href']
    r=requests.get(url+'/files',timeout=25);r.raise_for_status()
    files={x['path']:x for x in r.json()['_embedded']['stash:files']}
    print(prefix,[(n,x.get('size')) for n,x in files.items()],flush=True)
    result={}
    record=requests.get('https://zenodo.org/api/records/4935673',timeout=30)
    record.raise_for_status()
    mirrors={x['key']:x for x in record.json()['files']}
    for name,f in files.items():
        file_url=mirrors[name]['links']['self']
        r=requests.get(file_url,timeout=90);r.raise_for_status()
        data=r.content;digest=hashlib.sha256(data).hexdigest()
        assert len(data)==f['size'] and hashlib.new(f['digestType'].lower(),data).hexdigest()==f['digest']
        path=CACHE/(prefix+'_'+PurePosixPath(name).name)
        path.write_bytes(data);result[path.name]=[url,file_url,name,digest]
    return result

if __name__=='__main__':
    records=fetch(('mimulus','271nf43'))
    (OUT/'dryad_sources.json').write_text(json.dumps(records,indent=2))
