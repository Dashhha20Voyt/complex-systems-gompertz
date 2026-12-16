import urllib.request as u,json,pathlib
p=pathlib.Path('work/proposal-data');p.mkdir(exist_ok=True)
def fetch(url):
 return u.urlopen(u.Request(url,headers={'User-Agent':'Academic data verification/1.0'}),timeout=12).read()
base='https://datadryad.org'
for tag in ['7pvmcvdpk','brv15dvqd']:
 try:
  data=json.loads(fetch(base+'/api/v2/datasets/doi%3A10.5061%2Fdryad.'+tag))
  print(tag,data.get('license'),data['_links'].keys(),flush=True)
  version=data['_links']['stash:version']['href']
  files=json.loads(fetch(base+version+'/files'))['_embedded']['stash:files']
  for f in files:
   print(f['path'],f.get('size'),flush=True)
   if f['path'].lower().startswith(('bernard','known_age','size_mortality','survive')):
    try:
     b=fetch(base+f['_links']['stash:download']['href'])
     print(b[:150],len(b.splitlines()),flush=True)
     (p/pathlib.Path(f['path']).name).write_bytes(b)
    except Exception as exc:print(exc,flush=True)
 except Exception as exc:print(exc,flush=True)
