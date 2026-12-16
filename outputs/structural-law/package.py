from pathlib import Path
from zipfile import ZipFile,ZIP_DEFLATED
import subprocess,sys
d=Path(__file__).resolve().parent
subprocess.run([sys.executable,'-X','utf8',str(d/'build.py')],check=True)
z=d/'structural-law.zip'
with ZipFile(z,'w',ZIP_DEFLATED) as a:
 for f in [*(p for p in d.iterdir() if p.is_file() and p.suffix!='.zip'),*(p for p in (d.parent/'model-comparison').iterdir() if p.is_file()),d.parent/'mathematical-lectures/aging-interactive.html']:
  a.write(f,f.relative_to(d.parent))
 for name in ['report.html','protected-states.zip']:
  f=d.parent/'protected-states'/name
  if f.exists():a.write(f,f.relative_to(d.parent))
with ZipFile(z) as a:
 assert a.testzip() is None
 print(len(a.namelist()),z.stat().st_size)
