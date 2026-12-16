"""Inspect every theorem in the three checked modules, not just representative roots."""
import hashlib,json,os,pathlib,re,subprocess,sys
sys.stdout.reconfigure(encoding='utf-8')
ROOT=pathlib.Path(__file__).resolve().parents[1]
OUT=ROOT/'outputs'/'gompertz-checked-report'/'formal'
BASE=ROOT/'work'/'lean-fpt';PROJECT=BASE/'mathlib4-4.24.0';BIN=BASE/'lean-4.24.0-windows'/'bin'
names=[]
for filename in ['FirstPassageGompertz.lean','GompertzUniversality.lean','GompertzAudit.lean']:
    namespace=[]
    source=(OUT/filename).read_text(encoding='utf-8')
    assert not re.search(r'\b(sorry|admit|axiom)\s',re.sub(r'/-.*?-/', '',source,flags=re.S))
    for line in source.splitlines():
        ns=re.match(r'namespace\s+(\w+)\s*$',line)
        end=re.match(r'end\s+(\w+)\s*$',line)
        theorem=re.match(r'theorem\s+(\w+)',line)
        if ns:namespace.append(ns.group(1))
        elif end:
            if namespace and namespace[-1]==end.group(1):namespace.pop()
        elif theorem:names.append('.'.join(namespace+[theorem.group(1)]))
assert len(names)==61,len(names)
path=ROOT/'tmp'/'GompertzAllAxioms.lean'
path.write_text('import Mathlib.GompertzAudit\n'+'\n'.join('#print axioms '+n for n in names)+'\n',encoding='utf-8')
env=dict(os.environ);env['PATH']=str(BIN)+os.pathsep+env.get('PATH','')
p=subprocess.run([str(BIN/'lake.exe'),'env','lean',str(path)],cwd=PROJECT,env=env,
                 capture_output=True,text=True,encoding='utf-8',errors='replace')
(OUT/'all-axioms.log').write_text(p.stdout+'\n'+p.stderr,encoding='utf-8')
assert p.returncode==0,p.stdout+'\n'+p.stderr
assert 'sorryAx' not in p.stdout
allowed={'propext','Classical.choice','Quot.sound'}
axiom_blocks=re.findall(r'depends on axioms:\s*\[([^\]]*)\]',p.stdout,re.S)
assert len(axiom_blocks)==61,len(axiom_blocks)
for block in axiom_blocks:assert set(re.findall(r'[\w.]+',block))<=allowed,block
(OUT/'all-axioms.json').write_text(json.dumps({'theorems':names,'count':61,'allowed_axioms':sorted(allowed),'all_passed':True},indent=2),encoding='utf-8')
print('ALL 61 THEOREMS: ONLY STANDARD AXIOMS; NO SORRY OR CUSTOM AXIOMS')
