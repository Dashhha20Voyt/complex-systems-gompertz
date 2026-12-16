"""Cache primary AmP input records for anatomical matches, plus the Dryad life table."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import re
import zipfile
import hashlib
import io
import pandas as pd
import requests

root = Path(__file__).resolve().parents[2]
cache = root / 'work/family-traits'
amp = cache / 'amp'
amp.mkdir(parents=True, exist_ok=True)
with zipfile.ZipFile(next((root/'work/bernard25').glob('5929*'))) as z:
    taxa = pd.read_csv(z.open(z.namelist()[0])).SpeciesAccepted.dropna().unique()

def fetch(name):
    p = amp / (name+'.m')
    if p.exists():
        return (name, 'cached')
    url = f'https://debtheory.fr/add_my_pet/entries/{name}/mydata_{name}.m'
    try:
        r = requests.get(url, timeout=14)
        if r.ok and 'function' in r.text[:200] and 'metaData' in r.text[:300]:
            p.write_bytes(r.content)
            return (name, 'ok')
        return (name, r.status_code)
    except requests.RequestException:
        return (name, 'connection')

def life():
    for fn, id, digest in [('primate_life_tables.tsv',4712292,'07525db56ad5c02a322596fe374b8147eb758b092d5fee49394149e60889ad81'),('README.md',4712353,'b47096ee43f37030675afdbde28e82f6505c2ffd187d00119950b217963859f0')]:
        target = cache / fn
        if target.exists() and hashlib.sha256(target.read_bytes()).hexdigest()==digest:
            continue
        for u in [f'https://datadryad.org/downloads/file_stream/{id}',f'https://datadryad.org/downloads/file_stream/{id}?download=1',f'https://datadryad.org/api/v2/files/{id}/download']:
            try:
                r=requests.get(u,timeout=12)
                print(fn,r.status_code,len(r.content),flush=True)
                if hashlib.sha256(r.content).hexdigest()==digest:
                    target.write_bytes(r.content)
                    break
            except requests.RequestException:
                continue
    for doi,names in [('m905qfvd5',{'primate_life_tables.tsv','README.md'}),('fj974',{'DataRecord_2_DLC_Animal_List_05Feb2019.csv','DataRecord_3_DLC_Weight_File_05Feb2019.csv'})]:
        if all((cache/n).is_file() and (cache/n).stat().st_size>1000 for n in names):continue
        meta=requests.get('https://datadryad.org/api/v2/datasets/doi%3A10.5061%2Fdryad.'+doi,timeout=25)
        meta.raise_for_status()
        r=requests.get('https://datadryad.org'+meta.json()['_links']['stash:version']['href']+'/download',timeout=90)
        r.raise_for_status()
        with zipfile.ZipFile(io.BytesIO(r.content)) as archive:
            for name in names:
                data=archive.read(name)
                if name=='primate_life_tables.tsv':
                    assert hashlib.sha256(data).hexdigest()=='07525db56ad5c02a322596fe374b8147eb758b092d5fee49394149e60889ad81'
                (cache/name).write_bytes(data)
    for name,file_id in [('mosaic_main_traits.csv',37345879),('mosaic_climate.csv',37346302)]:
        if (cache/name).exists():continue
        r=requests.get(f'https://ndownloader.figshare.com/files/{file_id}',timeout=60)
        r.raise_for_status()
        (cache/name).write_bytes(r.content)

if __name__ == '__main__':
    with ThreadPoolExecutor(12) as pool:
        future=pool.submit(life)
        log=list(pool.map(fetch, sorted(set(taxa))))
        future.result()
    pd.DataFrame(log,columns=['taxon','status']).to_csv(cache/'amp_download.csv',index=False)
    print(pd.Series([s for n,s in log]).value_counts())
