"""Recheck original sources and the new audit in dependency order without changing statements."""
import datetime, hashlib, json, os, pathlib, re, shutil, subprocess, sys
sys.stdout.reconfigure(encoding='utf-8')
sys.stderr.reconfigure(encoding='utf-8')
ROOT=pathlib.Path(__file__).resolve().parents[1]
OUT=ROOT/'outputs'/'gompertz-checked-report'/'formal'
BASE=ROOT/'work'/'lean-fpt'
PROJECT=BASE/'mathlib4-4.24.0'
BIN=BASE/'lean-4.24.0-windows'/'bin'
OUT.mkdir(parents=True,exist_ok=True)
env=dict(os.environ)
env['PATH']=str(BIN)+os.pathsep+env.get('PATH','')
env['MATHLIB_CACHE_DIR']=str(BASE/'cache')
sources=[ROOT/'outputs'/'lean-fpt'/'FirstPassageGompertz.lean',
 ROOT/'outputs'/'gompertz-universality-v2'/'formal'/'GompertzUniversality.lean',
 OUT/'GompertzAudit.lean']
log=['Verification UTC: '+datetime.datetime.now(datetime.timezone.utc).isoformat(),
     'Mathlib tag: v4.24.0; original theorem signatures preserved.']
records=[]
def run(args):
    print('RUN',subprocess.list2cmdline(args),flush=True)
    p=subprocess.run(args,cwd=PROJECT,env=env,capture_output=True,text=True,
                     encoding='utf-8',errors='replace')
    log.extend(['COMMAND: '+subprocess.list2cmdline(args),'EXIT CODE: '+str(p.returncode),
                p.stdout,p.stderr])
    (OUT/'verification.log').write_text('\n'.join(log),encoding='utf-8')
    print(p.stdout,flush=True)
    print(p.stderr,file=sys.stderr,flush=True)
    if p.returncode:sys.exit(p.returncode)
run([str(BIN/'lean.exe'),'--version'])
for source in sources:
    data=source.read_bytes();name=source.name
    record={'file':name,'sha256':hashlib.sha256(data).hexdigest(),
            'theorems':len(re.findall(r'^theorem\s',data.decode('utf-8'),re.M))}
    records.append(record);log.append('SOURCE: '+json.dumps(record))
    destination=OUT/name
    if source.resolve()!=destination.resolve():shutil.copy2(source,destination)
    shutil.copy2(source,PROJECT/'Mathlib'/name)
    run([str(BIN/'lake.exe'),'env','lean','Mathlib/'+name])
    run([str(BIN/'lake.exe'),'build','Mathlib.'+source.stem])
assert 'sorryAx' not in '\n'.join(log)
(OUT/'source-manifest.json').write_text(json.dumps(records,indent=2),encoding='utf-8')
print('ALL THREE SOURCE FILES AND MODULE BUILDS PASSED',flush=True)
