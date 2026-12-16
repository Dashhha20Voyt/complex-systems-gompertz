import sys,json,hashlib,urllib.request as u,zipfile,io
from pathlib import Path
out=Path(__file__).resolve().parent
cache=Path(sys.argv[1]);cache.mkdir(parents=True,exist_ok=True)
for key in sys.argv[2:]:
 try:
    root='https://datadryad.org'
    meta=cache/(key+'.json')
    if not meta.exists():meta.write_bytes(u.urlopen(root+'/api/v2/datasets/doi%3A10.5061%2Fdryad.'+key,timeout=40).read())
    a=json.loads(meta.read_bytes());v=a['_links']['stash:version']['href']
    print(key,v,a.get('storageSize'),flush=True)
    file=cache/(key+'.zip')
    if not file.exists():file.write_bytes(u.urlopen(root+v+'/download',timeout=90).read())
    z=zipfile.ZipFile(file);print(z.namelist()[:25],hashlib.sha256(file.read_bytes()).hexdigest(),flush=True)
 except Exception as e:print(key,str(e),flush=True)

