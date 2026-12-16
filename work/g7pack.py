from pathlib import Path
import hashlib,zipfile
W=Path(__file__).parent
O=W.parent/'outputs/stage-transfer'
R=W/'g7replay'
def sha(f):return hashlib.sha256(f.read_bytes()).hexdigest()
files=sorted(O.glob('*.csv'))+[O/'sources.json']
lines=[]
for f in files:
 assert sha(f)==sha(R/f.name),f.name
 lines.append(sha(f)+'  '+f.name)
assert sha(O/'Stage.lean') in (O/'lean-check.txt').read_text(encoding='utf8')
(O/'replay.txt').write_text('Repeated from original RData and Pladias inputs without pickle cache. All tabular outputs below identical (SHA256).\n'+'\n'.join(lines)+'\n',encoding='utf8')
archive=O/'stage-transfer.zip'
with zipfile.ZipFile(archive,'w',zipfile.ZIP_DEFLATED) as z:
 for f in sorted(O.iterdir()):
  if f.is_file() and f.suffix!='.zip':z.write(f,f.name)
with zipfile.ZipFile(archive) as z:
 assert z.testzip() is None
 print(len(z.namelist()),archive.stat().st_size,sha(archive))

