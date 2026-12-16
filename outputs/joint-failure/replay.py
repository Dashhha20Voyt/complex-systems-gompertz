"""Reproduce the XXVII analysis from deposited tables. No network required."""
from pathlib import Path
import gzip,zipfile,subprocess as sp,sys,hashlib,json,shutil
D=Path(__file__).resolve().parent;C=Path(sys.argv[1]).resolve();C.mkdir(parents=True,exist_ok=True)
for k,(url,n,digest) in json.loads((D/'dryad.json').read_text()).items():
    raw=zipfile.ZipFile(D/'inputs.zip').read(n)
    assert hashlib.sha256(raw).hexdigest()==digest
    with zipfile.ZipFile(C/(k+'.zip'),'w') as f:f.writestr(n,raw)
for st in ['OR','WA']:
    with gzip.open(D/(st+'.csv.gz'),'rb') as f,(C/(st+'.csv')).open('wb') as o:shutil.copyfileobj(f,o)
for script in ['leaf','coral','connectivity','joint_leaf','system_test','compare','check','finish']:
    sp.run([sys.executable,'-X','utf8',str(D/(script+'.py')),str(C)],check=True)

