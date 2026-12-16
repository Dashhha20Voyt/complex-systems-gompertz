"""Check the new network-universality module and preserve the compiler evidence."""
import datetime
import hashlib
import os
import pathlib
import shutil
import subprocess
import sys

sys.stdout.reconfigure(encoding='utf-8')
sys.stderr.reconfigure(encoding='utf-8')
root = pathlib.Path(__file__).resolve().parent
workspace = root.parents[1]
out = workspace/'outputs'/'gompertz-universality-v2'/'formal'
source = out/'GompertzUniversality.lean'
mathlib = root/'mathlib4-4.24.0'
binary = root/'lean-4.24.0-windows'/'bin'
env = dict(os.environ)
env['PATH'] = str(binary)+os.pathsep+env.get('PATH','')
env['MATHLIB_CACHE_DIR'] = str(root/'cache')
log = ['Verification UTC: '+datetime.datetime.now(datetime.timezone.utc).isoformat(),
       'Lean source SHA256: '+hashlib.sha256(source.read_bytes()).hexdigest(),
       'Imported FirstPassageGompertz SHA256: '+hashlib.sha256(
           (workspace/'outputs'/'lean-fpt'/'FirstPassageGompertz.lean').read_bytes()).hexdigest(),
       'Mathlib source tag: v4.24.0']

def run(args):
    print('RUN',subprocess.list2cmdline(args),flush=True)
    result = subprocess.run(args,cwd=mathlib,env=env,capture_output=True,
                            text=True,encoding='utf-8',errors='replace')
    log.extend(['COMMAND: '+subprocess.list2cmdline(args),'EXIT CODE: '+str(result.returncode),
                result.stdout,result.stderr])
    (out/'verification.log').write_text('\n'.join(log),encoding='utf-8')
    print(result.stdout,end='',flush=True)
    print(result.stderr,end='',file=sys.stderr,flush=True)
    if result.returncode:
        sys.exit(result.returncode)

run([str(binary/'lean.exe'),'--version'])
run([str(binary/'lake.exe'),'env','lean',str(source)])
shutil.copy2(source,mathlib/'Mathlib'/'GompertzUniversality.lean')
run([str(binary/'lake.exe'),'build','Mathlib.GompertzUniversality'])
print('ALL UNIVERSALITY VERIFICATION GATES PASSED',flush=True)
