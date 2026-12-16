"""Verify the stored Lean source hashes and rerun the axiom audit on the local compiled library."""
from pathlib import Path
import hashlib,json,os,re,subprocess
here=Path(__file__).resolve().parent
out=here.parent
project=out/'gompertz-local-stability-2026-12-02/project'
dep=out.parent/'work/lean-fpt'
lib=dep/'mathlib4-4.24.0'
lean=dep/'lean-4.24.0-windows/bin/lean.exe'
manifest=json.loads((project/'manifest.json').read_text(encoding='utf8'))
def digest(f):
    return hashlib.sha256(f.read_bytes()).hexdigest()
for name,sha in manifest['modules'].items():
    assert digest(project/'Mathlib'/name)==digest(lib/'Mathlib'/name)==sha
allowed={'propext','Quot.sound','Classical.choice'}
def names(s):
    found=[]
    for name,deps in re.findall(r"'([^']+)' depends on axioms:\s*\[([^\]]*)\]",s):
        assert set(re.findall(r'[\w.]+',deps))<=allowed
        found.append(name)
    return found
extra={}
for log in sorted(out.glob('*/lean-check.txt')):
    s=log.read_text(encoding='utf8')
    f,=log.parent.glob('*.lean')
    assert digest(f) in s and 'Exit 0' in s
    extra[f.parent.name]=len(names(s))
print('Additional logs',extra,sum(extra.values()),flush=True)
paths=[d/'.lake/build/lib/lean' for d in [lib,*sorted((lib/'.lake/packages').iterdir())]]
env=dict(os.environ,LEAN_PATH=os.pathsep.join(map(str,paths)))
def run(*args):
    p=subprocess.run([lean,*args],env=env,cwd=project,encoding='utf8',capture_output=True,timeout=1800)
    if p.returncode:raise RuntimeError((p.stdout+p.stderr)[:900])
    return p.stdout
version=run('--version').strip()
audit=run(project/'ProofAudit.lean')
actual=names(audit)
assert len(actual)==len(set(actual))==218 and set(actual)==set(manifest['theorems'])
(here/'lean-audit.txt').write_text(version+'\n'+audit,encoding='utf8')
print(version,len(actual),len(manifest['modules']))

