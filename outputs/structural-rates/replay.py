"""Reproduce from compact data without network access. Run in an unpacked copy."""
import sys,subprocess as sp,zipfile,hashlib,json,gzip,shutil
from pathlib import Path
D=Path(__file__).resolve().parent
C=Path(sys.argv[1]).resolve();C.mkdir(parents=True,exist_ok=True)
for k,(url,n,digest) in json.loads((D/'dryad.json').read_text()).items():
    raw=zipfile.ZipFile(D/'inputs.zip').read(n)
    assert hashlib.sha256(raw).hexdigest()==digest
    with zipfile.ZipFile(C/(k+'.zip'),'w') as f:f.writestr(n,raw)
for st in ['OR','WA']:
    with gzip.open(D/(st+'.csv.gz'),'rb') as f,(C/(st+'.csv')).open('wb') as o:shutil.copyfileobj(f,o)
for script in ['predict','score','sensitivity','architecture','verify','end']:
    sp.run([sys.executable,'-X','utf8',str(D/(script+'.py')),str(C)],check=True)

