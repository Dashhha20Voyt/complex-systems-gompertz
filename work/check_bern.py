from pathlib import Path as P
import subprocess as sp,sys,hashlib
d=P('outputs/bernard')
def checks():return {x.name:hashlib.sha256(x.read_bytes()).hexdigest() for x in d.glob('*.csv')}
before=checks()
for name in ['traits','reinke','compare','discussion']:
 r=sp.run([sys.executable,'-X','utf8',str(d/(name+'.py')),'work/bernard25'],capture_output=True,encoding='utf8')
 print(name,r.returncode,r.stdout[-180:],r.stderr[-460:])
 r.check_returncode()
assert all(checks()[k]==v for k,v in before.items())
