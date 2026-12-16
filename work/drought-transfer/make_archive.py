import hashlib
import zipfile
from pathlib import Path
import pandas as pd

root=Path.cwd()
out=root/'outputs/drought-transfer'
cache=root/'work/drought-transfer'
paths={f.name:f for f in out.iterdir() if f.is_file()}
for name in ['features.csv','pine.csv','labels.csv','legacy_events.csv','noaa.txt','sites.csv']:
    paths['inputs/'+name]=cache/name
for r in pd.read_csv(out/'noaa_sources.csv').itertuples():
    paths['inputs/'+r.site+'.txt']=cache/(r.site+'.txt')
for f in cache.glob('spei03_*.bin'):
    paths['inputs/'+f.name]=f
paths['raw_su/events.csv']=cache/'su_site_tree.csv'
archive=root/'outputs/drought-transfer.zip'
with zipfile.ZipFile(archive,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=7) as z:
    hashes=[]
    for arc,fp in sorted(paths.items()):
        raw=fp.read_bytes()
        hashes.append(hashlib.sha256(raw).hexdigest()+'  '+arc)
        z.writestr(arc,raw)
    z.writestr('SHA256SUMS.txt','\n'.join(hashes)+'\n')
with zipfile.ZipFile(archive) as z:
    assert z.testzip() is None
    for row in z.read('SHA256SUMS.txt').decode().splitlines():
        expected,path=row.split('  ',1)
        assert hashlib.sha256(z.read(path)).hexdigest()==expected
print('archived',len(paths),'files,',archive.stat().st_size,'bytes')
