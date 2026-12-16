"""Build the proof overlay in a mathlib v4.24.0 checkout and audit every theorem."""
import argparse,datetime,hashlib,json,os,pathlib,re,shutil,subprocess
p=argparse.ArgumentParser()
p.add_argument('--mathlib',required=True,type=pathlib.Path)
p.add_argument('--lake',default='lake')
a=p.parse_args();root=pathlib.Path(__file__).resolve().parent
project=a.mathlib.resolve();manifest=json.loads((root/'manifest.json').read_text(encoding='utf-8'))
env=dict(os.environ)
lake=pathlib.Path(a.lake)
if lake.is_absolute():env['PATH']=str(lake.parent)+os.pathsep+env.get('PATH','')
repos=[project,*[d for d in (project/'.lake/packages').glob('*') if d.is_dir()]]
env['GIT_CONFIG_COUNT']=str(len(repos))
for i,d in enumerate(repos):
    env[f'GIT_CONFIG_KEY_{i}']='safe.directory';env[f'GIT_CONFIG_VALUE_{i}']=d.as_posix()
for name,digest in manifest['modules'].items():
    src=root/'Mathlib'/name;dst=project/'Mathlib'/name
    assert hashlib.sha256(src.read_bytes()).hexdigest()==digest,name
    if dst.exists() and dst.read_bytes()!=src.read_bytes():
        raise SystemExit(f'Existing different file: {dst}. Use a separate clean mathlib checkout.')
    shutil.copy2(src,dst)
logs=[]
def run(args):
    q=subprocess.run([str(x) for x in args],cwd=project,env=env,capture_output=True,
        encoding='utf-8',errors='replace',timeout=600)
    logs.append({'command':[str(x) for x in args],'exit':q.returncode,
        'stdout':q.stdout,'stderr':q.stderr})
    (root/'verification/full-build.json').write_text(
        json.dumps(logs,ensure_ascii=False,indent=2),encoding='utf-8')
    if q.returncode:raise SystemExit(q.stdout+q.stderr)
    return q.stdout
version=run([a.lake,'env','lean','--version'])
assert '4.24.0' in version,version
run([a.lake,'build','Mathlib.GompertzAll'])
ax=run([a.lake,'env','lean',root/'ProofAudit.lean'])
blocks=re.findall(r'depends on axioms:\s*\[([^\]]*)\]',ax,re.S)
assert len(blocks)==manifest['theorem_count'],(len(blocks),manifest['theorem_count'])
allowed={'propext','Classical.choice','Quot.sound'}
assert all(set(re.findall(r'[\w.]+',b))<=allowed for b in blocks)
result={'date':datetime.datetime.now().isoformat(),'version':version.strip(),
    'theorem_count':len(blocks),'build_passed':True,'all_axioms_standard':True,
    'allowed_axioms':sorted(allowed),'source_scan':manifest['source_scan']}
(root/'verification/final-verification.json').write_text(
    json.dumps(result,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(result,ensure_ascii=False))
