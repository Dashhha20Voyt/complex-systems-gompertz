"""Prepare the updated proof release while preserving the previous release."""
import hashlib,json,pathlib,re,shutil
ROOT=pathlib.Path(__file__).resolve().parents[2]
OUT=ROOT/'outputs/gompertz-local-stability-2026-12-02';P=OUT/'project'
OLD=ROOT/'outputs/gompertz-full-lean-2026-12-02/project'
MATHLIB=ROOT/'work/lean-fpt/mathlib4-4.24.0'
(P/'Mathlib').mkdir(parents=True,exist_ok=True);(P/'verification').mkdir(exist_ok=True)
sources={p.name:p for p in (OLD/'Mathlib').glob('*.lean') if p.stem!='GompertzAll'}
sources.update({p.name:p for p in OUT.glob('*.lean') if p.stem!='GompertzAll'})
names=[]
for name,p in sorted(sources.items()):
    text=p.read_text(encoding='utf-8');clean=[];depth=0;i=0
    while i<len(text):
        if text[i:i+2]=='/-':depth+=1;i+=2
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
        ns=re.match(r'^namespace\s+(\w+)',line);en=re.match(r'^end\s+(\w+)',line)
        th=re.match(r'^(?:theorem|lemma)\s+(\w+)',line)
        if ns:stack.append(ns[1])
        if th:names.append('.'.join([*stack,th[1]]))
        if en and stack and en[1]==stack[-1]:stack.pop()
    shutil.copy2(p,P/'Mathlib'/name)
    # This is the task-owned compiler checkout; no unrelated files are touched.
    shutil.copy2(p,MATHLIB/'Mathlib'/name)
assert len(names)==len(set(names))==218,len(names)
imports=''.join('import Mathlib.'+p[:-5]+'\n' for p in sorted(sources))
for dest in [P/'Mathlib/GompertzAll.lean',MATHLIB/'Mathlib/GompertzAll.lean']:
    dest.write_text(imports,encoding='utf-8')
(P/'ProofAudit.lean').write_text('import Mathlib.GompertzAll\n'+
    '\n'.join('#print axioms '+n for n in names)+'\n',encoding='utf-8')
for name in ['lean-toolchain','verify.py']:shutil.copy2(OLD/name,P/name)
manifest={'lean':'4.24.0','mathlib':'v4.24.0','theorems':names,'theorem_count':len(names),
    'modules':{p.name:hashlib.sha256(p.read_bytes()).hexdigest()
               for p in sorted((P/'Mathlib').glob('*.lean'))},
    'source_scan':{'sorry':0,'admit':0,'custom_axiom_declarations':0}}
(P/'manifest.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2),encoding='utf-8')
readme=(OLD/'README.ru.txt').read_text(encoding='utf-8')
old_note=('Обзорный критерий локальной нелинейной\n'
    'устойчивости для произвольного J не заменён отдельной формальной теоремой:\n'
    'для этого раздела включены прежние алгебраические леммы о якобиане и стационарности.')
assert old_note in readme
readme=readme.replace(old_note,'Критерий локальной экспоненциальной устойчивости для '
    'произвольного C1 восполнения J полностью формализован в '
    'GompertzC1RepairStability.c1_repair_local_stability. Он достаточен; '
    'случаи нулевого определителя или следа не классифицируются.')
readme=('ОБНОВЛЕНИЕ 2 декабря 2026 — 218 теорем, включая 25 новых.\n\n'
    'Закрытый пробел: Phi\'(xe)>0 и tr(A)<0 для произвольного C1 J дают локальную\n'
    'экспоненциальную устойчивость нелинейного равновесия. Явно доказаны существование\n'
    'и оценка каждого близкого решения, а не только устойчивость линейной матрицы.\n'
    'Новые модули: GompertzLocalQuadratic, GompertzLocalDissipation,\n'
    'GompertzLocalLinearization, GompertzLocalBootstrap, GompertzLocalStability,\n'
    'GompertzGeneralRepairStability, GompertzC1RepairStability.\n'
    'Новый отчёт DOCX и PDF находится в папке report.\n\n'+readme)
(P/'README.ru.txt').write_text(readme,encoding='utf-8')
(P/'verification/previous-release-summary.json').write_bytes(
    (OLD/'verification/final-verification.json').read_bytes())
print(json.dumps({'modules':len(sources),'theorems':len(names)},ensure_ascii=False))
