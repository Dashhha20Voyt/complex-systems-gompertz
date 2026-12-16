"""Audit dependency axioms, package sources, and bind report claims to proof records."""
import csv,hashlib,json,os,pathlib,re,shutil,subprocess,sys,zipfile
ROOT=pathlib.Path(__file__).resolve().parents[2]
OUT=ROOT/'outputs/gompertz-quantitative-2026-12-02'
FORMAL=OUT/'formal';REPRO=OUT/'reproduce';REPRO.mkdir(exist_ok=True)
PROJECT=ROOT/'work/lean-fpt/mathlib4-4.24.0'
BIN=ROOT/'work/lean-fpt/lean-4.24.0-windows/bin'
old=['FirstPassageGompertz.lean','GompertzUniversality.lean','GompertzAudit.lean']
all_names=[]
for name in old+['GompertzQuantitative.lean']:
    actual=PROJECT/'Mathlib'/name
    if name in old:
        prior=ROOT/'outputs/gompertz-checked-report/formal'/name
        assert actual.read_bytes()==prior.read_bytes(),name
        shutil.copy2(actual,FORMAL/name)
    text=(FORMAL/name).read_text(encoding='utf-8')
    clean=re.sub(r'/-.*?-/', '',text,flags=re.S)
    assert not re.search(r'\b(sorry|admit|axiom)\s',clean)
    ns=[]
    for line in text.splitlines():
        start=re.match(r'namespace\s+(\w+)\s*$',line)
        end=re.match(r'end\s+(\w+)\s*$',line)
        th=re.match(r'theorem\s+(\w+)',line)
        if start:ns.append(start[1])
        elif end and ns and ns[-1]==end[1]:ns.pop()
        elif th:all_names.append('.'.join(ns+[th[1]]))
assert len(all_names)==77,len(all_names)
audit=ROOT/'tmp/GompertzWholePackageAxioms.lean'
audit.write_text('import Mathlib.GompertzQuantitative\n'+
    '\n'.join('#print axioms '+n for n in all_names)+'\n',encoding='utf-8')
env=dict(os.environ)
env['LEAN_PATH']=os.pathsep.join(str(p) for p in
    [PROJECT/'.lake/build/lib/lean',*[(p/'.lake/build/lib/lean') for p in (PROJECT/'.lake/packages').iterdir() if p.is_dir()]])
p=subprocess.run([str(BIN/'lean.exe'),str(audit)],env=env,cwd=PROJECT,capture_output=True,
    text=True,encoding='utf-8',errors='replace',timeout=240)
(FORMAL/'all-77-axioms.log').write_text(p.stdout+'\n'+p.stderr,encoding='utf-8')
assert p.returncode==0,p.stdout+p.stderr
blocks=re.findall(r'depends on axioms:\s*\[([^\]]*)\]',p.stdout,re.S)
assert len(blocks)==77
allowed={'propext','Classical.choice','Quot.sound'}
assert all(set(re.findall(r'[\w.]+',x))<=allowed for x in blocks)
(FORMAL/'all-77-axioms.json').write_text(json.dumps(dict(count=77,new_theorems=16,
    previous_theorems=61,all_passed=True,allowed_axioms=sorted(allowed),theorems=all_names),indent=2),encoding='utf-8')
for name in ['check-quantitative.py','certify-window.py','verify-quantitative.py',
             'build-quantitative.py','quantitative-content.py','render-quantitative.ps1',
             'rasterize-quantitative.py','package-quantitative.py']:
    shutil.copy2(pathlib.Path(__file__).with_name(name),REPRO/name)
shutil.copy2(ROOT/'work/build_checked_docx.py',REPRO/'native-math-helpers-original.py')
(FORMAL/'lean-toolchain').write_text('leanprover/lean4:v4.24.0\n',encoding='utf-8')
(FORMAL/'README.txt').write_text('''Verification scope and reproduction

New module: GompertzQuantitative.lean (16 proved theorems).
Three unchanged modules contain the previous 61 theorems.
All 77 declarations passed a fresh #print axioms audit.
The new target passed both the file gate and lake build.
Only propext, Classical.choice and Quot.sound occur; no sorry or custom axioms.

Lean 4.24.0 and mathlib v4.24.0 are required. The import paths intentionally
preserve the existing project. In a TASK-LOCAL checkout of mathlib v4.24.0,
install its cached dependencies, then copy these four .lean files into Mathlib/.
Do not modify a shared mathlib installation.
Run from the root of that task-local mathlib checkout:
  lake env lean Mathlib/GompertzQuantitative.lean
  lake build Mathlib.GompertzQuantitative
The full commands, hashes and output actually used are in verification.log.

These are not formalized: global ODE existence, bounded-forcing amplitude
convergence, tracking lemma, planar global convergence, critical asymptotics,
and biological applicability. Their analytical proofs and hypotheses are in
the DOCX. A formal algebraic identity is not certification of a global ODE theorem.
''',encoding='utf-8')
proofs=[
 dict(result='Theorem 1',status='analytical proof; main error inequality and finite survival calculus Lean-checked',
      lean=['finite_gompertz_error','finite_survival_hasDerivAt','finite_hazard_quotient','normalized_hazard'],
      not_formalized='Poisson path construction and its probability-law identification'),
 dict(result='Theorem 2',status='analytical proof complete in report; budget identity Lean-checked',
      lean=['nonlinear_budget'],not_formalized='Global existence, invariant resource bound, improper integral defining C, exponential envelope'),
 dict(result='Theorem 3',status='analytical proof combining Theorem 2 and exact hazard; envelope multiplication Lean-checked',
      lean=['hazard_envelope'],not_formalized='End-to-end connection of ODE trajectories to the envelope inputs'),
 dict(result='Theorem 4',status='analytical proof of all three cases at q=c*beta; local identities checked',
      lean=['critical_shift','critical_budget','critical_curvature','critical_stationary_root'],
      not_formalized='Tracking lemma, unboundedness and asymptotic limits, invariant rectangle and Poincare-Bendixson argument'),
 dict(result='Example interval [6,12]',status='exact rational interval certificate',
      evidence='window-certificate.json',not_formalized='Rational Taylor-enclosure algorithm not formalized in Lean')]
(OUT/'proof-status.json').write_text(json.dumps(dict(results=proofs,human_independent_verification=False,
    priority_established=False,biological_validation=False),ensure_ascii=False,indent=2),encoding='utf-8')
# Structural claim checks are separate from human evidence verification.
records={r['claim_id']:r for r in csv.DictReader((OUT/'claims.csv').open(encoding='utf-8'))}
sources={r['evidence_id'] for r in json.loads((OUT/'source_manifest.json').read_text(encoding='utf-8'))['sources']}
tagged=0
for line in (OUT/'manuscript.md').read_text(encoding='utf-8').splitlines():
    match=re.search(r'\[claim:(C\d+)\]',line)
    if not match:continue
    raw=re.sub(r'\[(?:claim|evidence):[^\]]+\]','',line)
    assert hashlib.sha256(' '.join(raw.split()).encode()).hexdigest()==records[match[1]]['claim_text_sha256']
    assert set(re.split('[,;]',records[match[1]]['evidence_ids']))<=sources
    tagged+=1
assert tagged==len(records)
scripts=pathlib.Path('C:/Users/Admin/.agents/skills/scientific-writing/scripts')
results={}
for label,script,args in [
 ('reference_syntax','check_references.py',['source_manifest.json']),
 ('draft_manifest','validate_manifest.py',['manuscript_manifest.json','--kind','manuscript']),
 ('consistency','check_consistency.py',['consistency_manifest.json']),
 ('human_source_gate','validate_manifest.py',['source_manifest.json','--kind','source','--require-verified']),
 ('claim_audit','audit_claims.py',['manuscript.md','claims.csv','source_manifest.json'])]:
    pp=subprocess.run([sys.executable,str(scripts/script)]+[str(OUT/a) if (OUT/a).exists() else a for a in args],
        capture_output=True,text=True,encoding='utf-8')
    try:report=json.loads(pp.stdout)
    except Exception:report=dict(stdout=pp.stdout,stderr=pp.stderr)
    results[label]=dict(exit_code=pp.returncode,report=report,
        expected_human_gate_pending=label in ['human_source_gate','claim_audit'])
    if label in ['reference_syntax','draft_manifest','consistency']:assert pp.returncode==0,(label,report)
(OUT/'audit-results.json').write_text(json.dumps(dict(structural_claims_checked=tagged,audits=results),ensure_ascii=False,indent=2),encoding='utf-8')
print('77 theorems passed the axiom audit; claim hashes and source IDs checked:',tagged)
