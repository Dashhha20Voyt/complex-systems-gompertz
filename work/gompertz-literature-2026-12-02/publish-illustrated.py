import hashlib,json,pathlib,shutil,zipfile
ROOT=pathlib.Path(__file__).resolve().parents[2]
OUT=ROOT/'outputs/gompertz-local-stability-2026-12-02';P=OUT/'project'
digest=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
manifest=json.loads((P/'manifest.json').read_text(encoding='utf-8'))
proof=json.loads((P/'verification/final-verification.json').read_text(encoding='utf-8'))
assert proof['build_passed'] and proof['all_axioms_standard']
assert proof['theorem_count']==manifest['theorem_count']==218
for name,sha in manifest['modules'].items():assert digest(P/'Mathlib'/name)==sha,name
qa=json.loads((OUT/'report-validation/summary.json').read_text(encoding='utf-8'))
assert not qa['unexpected_errors'] and qa['native_equations']==92
assert len(json.loads((OUT/'rendered-illustrated/pagination.json').read_text(encoding='utf-8')))==4
docx=OUT/'gompertz-technical-report-illustrated.ru.docx'
pdf=OUT/'gompertz-technical-report-illustrated.ru.pdf'
assert digest(docx)==qa['docx_sha256']
shutil.copy2(OUT/'rendered-illustrated'/pdf.name,pdf)
report=P/'report'
shutil.copy2(docx,report/'gompertz-technical-report.ru.docx')
shutil.copy2(pdf,report/'gompertz-technical-report.ru.pdf')
for name in ['manuscript.md','claims.csv','source_manifest.json','manuscript_manifest.json',
             'consistency_manifest.json','authorship.json','reporting_coverage.json']:
    shutil.copy2(OUT/name,report/name)
shutil.copytree(OUT/'report-validation',report/'validation',dirs_exist_ok=True)
shutil.copytree(OUT/'illustrations',report/'illustrations',dirs_exist_ok=True)
shutil.copy2(ROOT/'work/gompertz-literature-2026-12-02/illustrate-local-report.py',
             report/'illustrations/generate.py')
quality={'pages':4,'figures':3,'native_equations':92,
 'visual_review':'all four final rendered pages inspected; no clipping or overlap',
 'proofs_changed':False,'lean_theorems':218,'human_scientific_review':'pending',
 'publication_ready':False,'artifacts':{p.name:digest(p) for p in [docx,pdf]},
 'illustrations':{'type':'mathematical examples; not empirical data',
    'parameters':'illustrations/parameters.json','source':'illustrations/generate.py',
    'formats':['PNG','SVG','PDF']}}
for path in [OUT/'report-quality-illustrated.json',report/'quality.json']:
    path.write_text(json.dumps(quality,ensure_ascii=False,indent=2),encoding='utf-8')
assets={str(p.relative_to(report)).replace('\\','/'):digest(p)
        for p in sorted(report.rglob('*')) if p.is_file() and p.name!='assets.json'}
(report/'assets.json').write_text(json.dumps(assets,ensure_ascii=False,indent=2),encoding='utf-8')
prior=OUT/'gompertz-lean-218-theorems.zip';prior_sha=digest(prior)
assert prior_sha=='c2fdb0cd4ec934dbcf9a2be4a4a0d3395fea928c8a89341234af4fd2ad42dd91'
archive=OUT/'gompertz-lean-218-theorems-illustrated.zip'
with zipfile.ZipFile(archive,'w',zipfile.ZIP_DEFLATED) as z:
    for path in sorted(P.rglob('*')):
        if path.is_file():z.write(path,pathlib.Path('gompertz-lean')/path.relative_to(P))
with zipfile.ZipFile(archive) as z:
    assert z.testzip() is None
    assert len([n for n in z.namelist() if n.startswith('gompertz-lean/Mathlib/') and n.endswith('.lean')])==53
assert digest(prior)==prior_sha
print(json.dumps({'archive':str(archive),'bytes':archive.stat().st_size,
    'sha256':digest(archive),**quality},ensure_ascii=False))
