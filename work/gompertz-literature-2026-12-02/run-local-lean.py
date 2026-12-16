"""Incremental compiler gate for the full-formalization modules."""
import datetime,hashlib,json,os,pathlib,re,shutil,subprocess,sys
sys.stdout.reconfigure(encoding='utf-8')
ROOT=pathlib.Path(__file__).resolve().parents[2]
OUT=ROOT/'outputs/gompertz-local-stability-2026-12-02'
BASE=ROOT/'work/lean-fpt';PROJECT=BASE/'mathlib4-4.24.0';BIN=BASE/'lean-4.24.0-windows/bin'
source=OUT/(sys.argv[1] if len(sys.argv)>1 and not sys.argv[1].startswith('--') else 'GompertzODE.lean')
env=dict(os.environ)
env['PATH']=str(BIN)+os.pathsep+r'C:\Users\Admin\.cache\codex-runtimes\codex-primary-runtime\dependencies\native\git\cmd'+os.pathsep+env.get('PATH','')
repos=[PROJECT,*[p for p in (PROJECT/'.lake/packages').iterdir() if p.is_dir()]]
env['GIT_CONFIG_COUNT']=str(len(repos))
for i,repo in enumerate(repos):
    env[f'GIT_CONFIG_KEY_{i}']='safe.directory';env[f'GIT_CONFIG_VALUE_{i}']=repo.as_posix()
log=[]
def run(args):
    p=subprocess.run([str(x) for x in args],cwd=PROJECT,env=env,capture_output=True,
        text=True,encoding='utf-8',errors='replace',timeout=300)
    log.extend(['COMMAND '+subprocess.list2cmdline([str(x) for x in args]),
                'EXIT '+str(p.returncode),p.stdout,p.stderr])
    (OUT/(source.stem+'-compile.log')).write_text('\n'.join(log),encoding='utf-8')
    print(p.stdout,flush=True);print(p.stderr,flush=True)
    if p.returncode:sys.exit(p.returncode)
    return p.stdout
if '--deps' in sys.argv:
    run([BIN/'lake.exe','build','Mathlib.Analysis.ODE.Gronwall',
         'Mathlib.Analysis.ODE.PicardLindelof','Mathlib.Analysis.Calculus.Deriv.Abs',
         'Mathlib.Analysis.SpecialFunctions.Sqrt'])
if '--poisson' in sys.argv:
    run([BIN/'lake.exe','build','Mathlib.Probability.Distributions.Poisson'])
for arg in sys.argv:
    if arg.startswith('--extra='):
        run([BIN/'lake.exe','build',arg.split('=',1)[1]])
run([BIN/'lake.exe','env','lean',source])
if '--build' in sys.argv:
    shutil.copy2(source,PROJECT/'Mathlib'/source.name)
    run([BIN/'lake.exe','build','Mathlib.'+source.stem])
    text=source.read_text(encoding='utf-8')
    names=re.findall(r'^(?:theorem|lemma)\s+(\w+)',text,re.M)
    audit=ROOT/'tmp'/(source.stem+'-axioms.lean')
    ns=source.stem
    audit.write_text('import Mathlib.'+source.stem+'\n'+
        '\n'.join('#print axioms '+ns+'.'+n for n in names)+'\n',encoding='utf-8')
    ax=run([BIN/'lake.exe','env','lean',audit])
    blocks=re.findall(r'depends on axioms:\s*\[([^\]]*)\]',ax,re.S)
    assert len(blocks)==len(names),(len(blocks),len(names))
    assert all(set(re.findall(r'[\w.]+',b))<={'propext','Classical.choice','Quot.sound'} for b in blocks)
    (OUT/(source.stem+'-verified.json')).write_text(json.dumps(dict(
        sha256=hashlib.sha256(source.read_bytes()).hexdigest(),theorems=names,count=len(names),
        all_axioms_standard=True,build_passed=True,date=datetime.datetime.now().isoformat()),indent=2),encoding='utf-8')

