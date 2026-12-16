"""Reproducible file gate, target build and all-declaration axiom audit."""
import datetime, hashlib, json, os, pathlib, re, shutil, subprocess, sys

sys.stdout.reconfigure(encoding='utf-8')
ROOT=pathlib.Path(__file__).resolve().parents[2]
OUT=ROOT/'outputs/gompertz-quantitative-2026-12-02/formal'
BASE=ROOT/'work/lean-fpt'
PROJECT=BASE/'mathlib4-4.24.0'
BIN=BASE/'lean-4.24.0-windows/bin'
SOURCE=OUT/'GompertzQuantitative.lean'
env=dict(os.environ)
env['PATH']=str(BIN)+os.pathsep+r'C:\Users\Admin\.cache\codex-runtimes\codex-primary-runtime\dependencies\native\git\cmd'+os.pathsep+env.get('PATH','')
# Only these existing task-local checkouts are trusted, only in child processes.
repos=[PROJECT,*[p for p in (PROJECT/'.lake/packages').iterdir() if p.is_dir()]]
env['GIT_CONFIG_COUNT']=str(len(repos))
for i,repo in enumerate(repos):
    env[f'GIT_CONFIG_KEY_{i}']='safe.directory'
    env[f'GIT_CONFIG_VALUE_{i}']=repo.as_posix()
log=['UTC '+datetime.datetime.now(datetime.timezone.utc).isoformat(),
     'SHA256 '+hashlib.sha256(SOURCE.read_bytes()).hexdigest()]

def run(args):
    p=subprocess.run([str(x) for x in args],cwd=PROJECT,env=env,capture_output=True,
        text=True,encoding='utf-8',errors='replace',timeout=240)
    log.extend(['COMMAND '+subprocess.list2cmdline([str(x) for x in args]),
                'EXIT '+str(p.returncode),p.stdout,p.stderr])
    (OUT/'verification.log').write_text('\n'.join(log),encoding='utf-8')
    print(p.stdout,flush=True)
    print(p.stderr,flush=True)
    if p.returncode: sys.exit(p.returncode)
    return p.stdout

run([BIN/'lean.exe','--version'])
run([BIN/'lake.exe','env','lean',SOURCE])
target=PROJECT/'Mathlib/GompertzQuantitative.lean'
shutil.copy2(SOURCE,target)
run([BIN/'lake.exe','build','Mathlib.GompertzQuantitative'])
text=SOURCE.read_text(encoding='utf-8')
clean=re.sub(r'/-.*?-/', '',text,flags=re.S)
assert not re.search(r'\b(sorry|admit|axiom)\b',clean)
names=re.findall(r'^theorem (\w+)',text,re.M)
audit=ROOT/'tmp/GompertzQuantitativeAxioms.lean'
audit.write_text('import Mathlib.GompertzQuantitative\n'+
    '\n'.join('#print axioms GompertzQuantitative.'+name for name in names)+'\n',encoding='utf-8')
out=run([BIN/'lake.exe','env','lean',audit])
blocks=re.findall(r'depends on axioms:\s*\[([^\]]*)\]',out,re.S)
assert len(blocks)==len(names),(len(blocks),len(names))
allowed={'propext','Classical.choice','Quot.sound'}
assert all(set(re.findall(r'[\w.]+',b))<=allowed for b in blocks)
result=dict(theorems=names,count=len(names),allowed_axioms=sorted(allowed),
    no_sorry=True,target_build_passed=True,all_axioms_passed=True,
    source_sha256=hashlib.sha256(SOURCE.read_bytes()).hexdigest(),
    scope='Finite Poisson survival calculus and error bounds; resource algebra. Global ODE arguments are not formalized.')
(OUT/'verification.json').write_text(json.dumps(result,indent=2),encoding='utf-8')
print(json.dumps(result,indent=2))
