"""Package exact, kernel-checked source modules and a reproducible mathlib build overlay."""
import hashlib,json,pathlib,re,shutil,zipfile
ROOT=pathlib.Path(__file__).resolve().parents[2]
OUT=ROOT/'outputs/gompertz-full-lean-2026-12-02'
PKG=OUT/'project'
(PKG/'Mathlib').mkdir(parents=True,exist_ok=True)
(PKG/'verification').mkdir(exist_ok=True)
old=ROOT/'outputs/gompertz-quantitative-2026-12-02/formal'
sources={p.name:p for p in old.glob('*.lean')}
sources.update({p.name:p for p in OUT.glob('*.lean') if p.stem!='GompertzAll'})
names=[]
for name,p in sorted(sources.items()):
    text=p.read_text(encoding='utf-8')
    # Nested Lean comments are removed for source checks and declaration indexing.
    clean=[];depth=0;i=0
    while i<len(text):
        if text[i:i+2]=='/-': depth+=1;i+=2
        elif depth and text[i:i+2]=='-/':depth-=1;i+=2
        elif not depth and text[i:i+2]=='--':
            j=text.find('\n',i);i=len(text) if j<0 else j
        else:
            if not depth or text[i]=='\n':clean.append(text[i] if not depth else '\n')
            i+=1
    code=''.join(clean)
    assert not re.search(r'\b(sorry|admit|sorryAx)\b',code),name
    assert not re.search(r'^\s*(axiom|opaque)\s',code,re.M),name
    stack=[]
    for line in code.splitlines():
        ns=re.match(r'^namespace\s+(\w+)',line)
        en=re.match(r'^end\s+(\w+)',line)
        th=re.match(r'^(?:theorem|lemma)\s+(\w+)',line)
        if ns:stack.append(ns[1])
        if th:names.append('.'.join([*stack,th[1]]))
        if en and stack and en[1]==stack[-1]:stack.pop()
    shutil.copy2(p,PKG/'Mathlib'/name)
    for suffix in ('-verified.json','-compile.log'):
        src=OUT/(p.stem+suffix)
        if src.exists():shutil.copy2(src,PKG/'verification'/src.name)
imports=''.join('import Mathlib.'+p[:-5]+'\n' for p in sorted(sources))
(OUT/'GompertzAll.lean').write_text(imports,encoding='utf-8')
(PKG/'Mathlib/GompertzAll.lean').write_text(imports,encoding='utf-8')
(PKG/'ProofAudit.lean').write_text('import Mathlib.GompertzAll\n'+
    '\n'.join('#print axioms '+n for n in names)+'\n',encoding='utf-8')
(PKG/'lean-toolchain').write_text('leanprover/lean4:v4.24.0\n',encoding='utf-8')
manifest={'lean':'4.24.0','mathlib':'v4.24.0','theorems':names,'theorem_count':len(names),
    'modules':{p.name:hashlib.sha256(p.read_bytes()).hexdigest()
               for p in sorted((PKG/'Mathlib').glob('*.lean'))},
    'source_scan':{'sorry':0,'admit':0,'custom_axiom_declarations':0}}
(PKG/'manifest.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps({'modules':len(sources),'theorems':len(names)},ensure_ascii=False))
