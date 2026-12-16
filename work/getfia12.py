from pathlib import Path
import urllib.request as u,concurrent.futures as cf,zipfile,sys,shutil
def get(n):
 p=Path(__file__).parent/'g7src'/(n+'.zip')
 try:
  with u.urlopen('https://apps.fs.usda.gov/fia/datamart/CSV/'+p.name,timeout=140) as f,p.with_suffix('.part').open('wb') as o:shutil.copyfileobj(f,o)
  assert zipfile.is_zipfile(p.with_suffix('.part'));p.with_suffix('.part').replace(p)
  print(n,p.stat().st_size,flush=True)
 except Exception as e:print(n,e,flush=True)
with cf.ThreadPoolExecutor(5) as pool:list(pool.map(get,sys.argv[1:]))

