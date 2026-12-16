import hashlib,json,pathlib,shutil,zipfile
ROOT=pathlib.Path(__file__).resolve().parents[2]
OUT=ROOT/'outputs/gompertz-local-stability-2026-12-02';P=OUT/'project'
result=json.loads((P/'verification/final-verification.json').read_text(encoding='utf-8'))
manifest=json.loads((P/'manifest.json').read_text(encoding='utf-8'))
qa=json.loads((OUT/'report-validation/summary.json').read_text(encoding='utf-8'))
assert result['build_passed'] and result['all_axioms_standard']
assert result['theorem_count']==manifest['theorem_count']==218
assert not qa['unexpected_errors'] and qa['theorem_count_consistent']
for name,digest in manifest['modules'].items():
    assert hashlib.sha256((P/'Mathlib'/name).read_bytes()).hexdigest()==digest,name
pages=json.loads((OUT/'rendered/pagination.json').read_text(encoding='utf-8'))
assert len(pages)==3
pdf=OUT/'gompertz-technical-report.ru.pdf'
shutil.copy2(OUT/'rendered'/pdf.name,pdf)
report=P/'report';report.mkdir(exist_ok=True)
for name in ['gompertz-technical-report.ru.docx','gompertz-technical-report.ru.pdf',
    'manuscript.md','claims.csv','source_manifest.json','manuscript_manifest.json',
    'consistency_manifest.json','authorship.json','reporting_coverage.json']:
    shutil.copy2(OUT/name,report/name)
shutil.copytree(OUT/'report-validation',report/'validation',dirs_exist_ok=True)
quality={'pages':3,'native_equations':qa['native_equations'],
    'visual_review':'all three rendered pages inspected by assistant',
    'human_scientific_review':'pending','publication_ready':False,
    'artifacts':{name:hashlib.sha256((OUT/name).read_bytes()).hexdigest() for name in
        ['gompertz-technical-report.ru.docx','gompertz-technical-report.ru.pdf']}}
(OUT/'report-quality.json').write_text(json.dumps(quality,ensure_ascii=False,indent=2),encoding='utf-8')
(report/'quality.json').write_text(json.dumps(quality,ensure_ascii=False,indent=2),encoding='utf-8')
coverage={'remaining_gap_closed':True,
 'public_theorem':'GompertzC1RepairStability.c1_repair_local_stability',
 'meaning':'nonlinear local exponential stability, including existence and every nearby solution',
 'assumptions':['J : R^2 -> R is C1','xe > 0','k > 0','both equilibrium equations',
    'deriv Phi(xe) > 0','-s/xe - mu - c*k*xe + partial_R J(xe,Re) < 0'],
 'conclusion':'exists delta,K,alpha>0: norm(z0)<delta implies global forward existence and '
    'norm(z(t))^2 <= K*norm(z0)^2*exp(-alpha*t) for every forward solution',
 'not_claimed':['necessity for nonlinear asymptotic stability','classification of marginal cases',
    'global basin of attraction','empirical universality or scientific priority'],
 'new_theorems':25,'total_theorems':218}
(P/'verification/formal-coverage.json').write_text(json.dumps(coverage,ensure_ascii=False,indent=2),encoding='utf-8')
z=OUT/'gompertz-lean-218-theorems.zip'
with zipfile.ZipFile(z,'w',zipfile.ZIP_DEFLATED) as f:
    for path in sorted(P.rglob('*')):
        if path.is_file():f.write(path,pathlib.Path('gompertz-lean')/path.relative_to(P))
with zipfile.ZipFile(z) as f:assert f.testzip() is None
assert (hashlib.sha256((ROOT/'outputs/gompertz-full-lean-2026-12-02/gompertz-lean-193-theorems.zip').read_bytes()).hexdigest()==
    '52aed1165dd979f6d043fa124025d40c9cac6164c7be0cd7369c41cbec2ade9b')
print(json.dumps({'archive':str(z),'bytes':z.stat().st_size,
    'sha256':hashlib.sha256(z.read_bytes()).hexdigest(),**quality},ensure_ascii=False))
