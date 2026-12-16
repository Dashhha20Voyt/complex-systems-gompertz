"""Validate and package the revised report and both formally checked modules."""
import hashlib
import json
import pathlib
import re
import shutil
import sys
import zipfile

sys.stdout.reconfigure(encoding='utf-8')
root=pathlib.Path(__file__).resolve().parents[1]
out=root/'outputs'/'gompertz-universality-v2'
old=root/'outputs'/'gompertz-technical-report'
for name in ['technical-notes.ru.md','search-records.csv']:
    shutil.copy2(old/name,out/name)

search=json.loads((old/'search-log.json').read_text(encoding='utf-8'))
search['revision']='Structural universality expansion on 2026-11-25; targeted source additions, not a new systematic review.'
search['additional_queries']=[
    'Jones 2014 diversity ageing across tree life mortality decreasing Nature 505 169 173',
    'Gompertz law finite state Markov chain phase type distribution asymptotic hazard bounded',
    'positive linear systems Metzler irreducible Perron Frobenius exponential growth dominant eigenvalue repair aging',
    '"Diversity of ageing across the tree of life" pdf Jones 2014',
    '"Mortality modeling and regression with matrix distributions" "exponential" "phase-type"',
]
search['additional_primary_sources']=[
    'https://www.nature.com/articles/nature12789',
    'https://pubmed.ncbi.nlm.nih.gov/24317695/',
    'https://sontaglab.org/FTPDIR/2024_11_fragility_sontag_arxiv.pdf',
    'https://arxiv.org/abs/2410.17953',
    'https://arxiv.org/html/2011.03219v5',
]
search['new_access_limits']={
    'Jones2014':'Full primary publisher/institutional PDF retrieval failed; metadata and indexed primary abstract support only the general diversity claim.',
    'Sontag2024':'Primary author PDF, section 2, read. Used only for a spectral fact, not as evidence for aging mechanisms.',
    'Albrecher2022':'Full primary author HTML, relevant homogeneous/inhomogeneous definitions and introductory tail statement read.',
}
search['synthesis']['scientific_works']=17
search['synthesis']['formal_expansion']='16 additional Lean declarations in GompertzUniversality.lean; file and module build passed.'
(out/'search-log.json').write_text(json.dumps(search,ensure_ascii=False,indent=2),encoding='utf-8')

repro=out/'reproduce'
repro.mkdir(exist_ok=True)
for name in ['build_universality_report.py','prepare_universality_report.py','finalize_universality_report.py']:
    shutil.copy2(root/'work'/name,repro/name)
shutil.copy2(root/'work'/'lean-fpt'/'verify_universality.py',repro/'verify_universality.py')

formal=out/'formal'
module=formal/'GompertzUniversality.lean'
source=module.read_text(encoding='utf-8')
log=(formal/'verification.log').read_text(encoding='utf-8')
digest=hashlib.sha256(module.read_bytes()).hexdigest()
assert digest in log
assert re.findall(r'EXIT CODE: (\d+)',log)==['0','0','0']
assert 'Build completed successfully (3168 jobs).' in log
assert 'sorryAx' not in log
assert not re.search(r'\b(sorry|admit|axiom)\b',source)
assert max(map(len,source.splitlines()))<=100
assert len(re.findall(r'^theorem ',source,re.M))==16
original=formal/'FirstPassageGompertz.lean'
assert hashlib.sha256(original.read_bytes()).hexdigest() in log
assert original.read_bytes()==(root/'outputs'/'lean-fpt'/'FirstPassageGompertz.lean').read_bytes()

manifest=json.loads((out/'sources.json').read_text(encoding='utf-8'))
assert len(manifest['sources'])==17
assert len({s['doi'] for s in manifest['sources']})==17
text=(out/'gompertz-universality-report.ru.md').read_text(encoding='utf-8')
assert {int(x) for x in re.findall(r'\*\*\[(\d+)\]',text)}==set(range(1,18))
assert text.count(r'\[')==text.count(r'\]')
foundation=(out/'universality-foundation.ru.md').read_text(encoding='utf-8')
assert foundation.count(r'\[')==foundation.count(r'\]')
assert foundation.count(r'\(')==foundation.count(r'\)')

qa_path=out/'quality-check.json'
qa=json.loads(qa_path.read_text(encoding='utf-8'))
assert qa['pdf_pages']==8
qa.update(
    visual_review='All eight pages rendered and inspected, including the two new proofs and expanded bibliography.',
    new_lean_source_sha256=digest,
    new_lean_declarations=16,
    lean_file_gate_passed=True,
    lean_module_build_passed=True,
    only_standard_axioms=True,
    core_source_unchanged=True,
    signatures_of_existing_theorems_unchanged=True,
    formal_scope='Exact weighted linear-network dynamics, rare-marking composition, finite-rate obstruction, derivative-growth envelopes.',
    outside_formal_scope='Perron-Frobenius theorem, trajectory construction of CTMC, empirical model applicability, finite-window integrated bounds.',
)
qa_path.write_text(json.dumps(qa,ensure_ascii=False,indent=2),encoding='utf-8')
archive=root/'outputs'/'gompertz-universality-v2.zip'
with zipfile.ZipFile(archive,'w',zipfile.ZIP_DEFLATED) as bundle:
    for path in sorted(out.rglob('*')):
        if path.is_file():
            bundle.write(path,'gompertz-universality-v2/'+path.relative_to(out).as_posix())
with zipfile.ZipFile(archive) as bundle:
    assert bundle.testzip() is None
    assert bundle.read('gompertz-universality-v2/formal/GompertzUniversality.lean')==module.read_bytes()
    assert bundle.read('gompertz-universality-v2/gompertz-universality-report.ru.pdf')==(out/'gompertz-universality-report.ru.pdf').read_bytes()
print('Report pages:',qa['pdf_pages'])
print('New Lean declarations:',qa['new_lean_declarations'])
print('New Lean SHA256:',digest)
print('References:',len(manifest['sources']))
print('Archive:',archive)
print('Archive bytes:',archive.stat().st_size)
print('ALL FINAL CHECKS PASSED')
