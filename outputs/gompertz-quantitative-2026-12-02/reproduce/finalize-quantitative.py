"""Refresh changed-manuscript checks, copy reproduction sources and seal verified artifacts."""
import ast,csv,hashlib,json,pathlib,re,shutil,subprocess,sys,zipfile
ROOT=pathlib.Path(__file__).resolve().parents[2]
OUT=ROOT/'outputs/gompertz-quantitative-2026-12-02'
REPRO=OUT/'reproduce';FORMAL=OUT/'formal'
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
verified=json.loads((FORMAL/'verification.json').read_text(encoding='utf-8'))
assert sha(FORMAL/'GompertzQuantitative.lean')==verified['source_sha256']
assert json.loads((FORMAL/'all-77-axioms.json').read_text(encoding='utf-8'))['all_passed']
for name in ['check-quantitative.py','certify-window.py','verify-quantitative.py',
             'build-quantitative.py','quantitative-content.py','render-quantitative.ps1',
             'rasterize-quantitative.py','package-quantitative.py','finalize-quantitative.py']:
    shutil.copy2(pathlib.Path(__file__).with_name(name),REPRO/name)
# Copy only the actually used generic native-math helpers, not the older report text.
helper_ast=ast.parse((ROOT/'work/build_checked_docx.py').read_text(encoding='utf-8'))
helper_nodes=[n for n in helper_ast.body if isinstance(n,ast.FunctionDef) and n.name in ['add_math','body','link']]
(REPRO/'native-math-helpers-original.py').write_text(ast.unparse(ast.Module(body=helper_nodes,type_ignores=[]))+'\n',encoding='utf-8')
scripts=pathlib.Path('C:/Users/Admin/.agents/skills/scientific-writing/scripts')
# CSV uses semicolon-delimited evidence IDs; Markdown markers use commas.
# Mathematical identities do not have a statistical uncertainty estimate.
with (OUT/'claims.csv').open(encoding='utf-8',newline='') as f:
    reader=csv.DictReader(f);fieldnames=reader.fieldnames;rows=list(reader)
for row in rows:
    row['evidence_ids']=row['evidence_ids'].replace(',',';')
    row['uncertainty']='not_applicable'
with (OUT/'claims.csv').open('w',encoding='utf-8',newline='') as f:
    writer=csv.DictWriter(f,fieldnames=fieldnames);writer.writeheader();writer.writerows(rows)
audits={}
for label,script,args in [
 ('reference_syntax','check_references.py',['source_manifest.json']),
 ('draft_manifest','validate_manifest.py',['manuscript_manifest.json','--kind','manuscript']),
 ('consistency','check_consistency.py',['consistency_manifest.json']),
 ('human_source_gate','validate_manifest.py',['source_manifest.json','--kind','source','--require-verified']),
 ('claim_audit','audit_claims.py',['manuscript.md','claims.csv','source_manifest.json'])]:
    p=subprocess.run([sys.executable,str(scripts/script)]+[str(OUT/a) if (OUT/a).exists() else a for a in args],
        capture_output=True,text=True,encoding='utf-8')
    try:report=json.loads(p.stdout)
    except Exception:report=dict(stdout=p.stdout,stderr=p.stderr)
    audits[label]=dict(exit_code=p.returncode,report=report,
        expected_human_gate_pending=label in ['human_source_gate','claim_audit'])
    if label in ['reference_syntax','draft_manifest','consistency']:assert p.returncode==0,(label,report)
    if label in ['human_source_gate','claim_audit']:
        allowed={'SOURCE_NOT_VERIFIED','CLAIM_NOT_VERIFIED','UNVERIFIED_CLAIM_EVIDENCE',
                 'UNVERIFIED_CITATION_MARKER'}
        assert all(issue['code'] in allowed for issue in report.get('issues',[])
                   if issue.get('severity')=='error'),(label,report)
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
(OUT/'audit-results.json').write_text(json.dumps(dict(structural_claims_checked=tagged,audits=audits),ensure_ascii=False,indent=2),encoding='utf-8')
quality=json.loads((OUT/'quality-check.json').read_text(encoding='utf-8'))
assert quality['output_sha256']==sha(OUT/'gompertz-quantitative-report.ru.docx')
pagination=json.loads((ROOT/'tmp/gomp-quantitative-2026-12-02/pagination.json').read_text(encoding='utf-8'))
assert len(pagination)==9
assert '--visual-reviewed' in sys.argv,'Seal only after all final page images have been inspected.'
quality.update(actual_pages=9,visual_qa='All nine final page images inspected; no clipping or overlap; critical square-root scope corrected.',
    new_lean_theorems=16,axiom_audit_total_theorems=77,symbolic_identities=25,
    illustrative_interval='Exact rational Taylor enclosures; [6,12], ratio in (0.9610,1.0185), survival >0.1061',
    global_ODE_proofs='Analytical; not fully Lean-formalized',priority='not established',claims=tagged)
(OUT/'quality-check.json').write_text(json.dumps(quality,ensure_ascii=False,indent=2),encoding='utf-8')
(OUT/'README.txt').write_text('''Состав комплекта

Основной отчёт: gompertz-quantitative-report.ru.docx, 9 страниц, редактируемые формулы.
Теорема 1: ошибка конечной пуассоновской FPT модели.
Теорема 2: экспоненциальная огибающая из бюджета ремонта с ограниченной нелинейностью;
           дополнительно ограниченность при усиленном восполнении.
Теорема 3: количественный интервал Гомпертца и нижняя граница выживаемости.
Теорема 4: полная классификация аффинного случая q=c*beta по знаку Delta.

Проверка
formal/verification.log и verification.json: компиляция и сборка 16 новых теорем.
formal/all-77-axioms.log: свежая проверка аксиом у всех 61 прежних и 16 новых теорем.
formal/README.txt: воспроизведение Lean проверки с mathlib v4.24.0.
mathematical-checks.json: 25 точных тождеств SymPy и синтетический контроль ОДУ.
window-certificate.json: точные рациональные границы для расчётного примера.
proof-status.json: какие части доказательств формализованы и какие аналитические.
claims.csv и source_manifest.json: 112 привязанных утверждений и источники.

Код в reproduce сохраняет исходные пути рабочего окружения из журнала проверки.
Для запуска на другой машине нужно настроить ROOT и пути к Lean, mathlib и
библиотекам. Численные проверки требуют Python, SymPy; рациональный сертификат
использует только стандартную библиотеку Python. Сборка DOCX дополнительно
использует python-docx, lxml, latex2mathml и mathml2omml.

Статус
Глобальные теоремы об ОДУ имеют аналитические доказательства в отчёте, но не
полную машинную формализацию. Биологическая универсальность и научный приоритет
не установлены. Независимая проверка человеком не выполнена; поэтому реестры
честно сохраняют unverified/human_verification_pending, submission_ready=false.
Это рабочая математическая редакция, не одобренная к журнальной подаче.
Исходный пользовательский gomp_rep.docx и прежний отчёт не изменялись.
''',encoding='utf-8')
files=sorted(p for p in OUT.rglob('*') if p.is_file() and p.suffix!='.zip' and
    p.name!='artifact-hashes.json' and '__pycache__' not in p.parts)
manifest={str(p.relative_to(OUT)):sha(p) for p in files}
(OUT/'artifact-hashes.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2),encoding='utf-8')
archive=OUT/'gompertz-proofs-and-checks.zip'
with zipfile.ZipFile(archive,'w',zipfile.ZIP_DEFLATED) as z:
    for p in files+[OUT/'artifact-hashes.json']:
        z.write(p,p.relative_to(OUT))
with zipfile.ZipFile(archive) as z:assert z.testzip() is None
print(json.dumps(dict(docx=str(OUT/'gompertz-quantitative-report.ru.docx'),archive=str(archive),
    pages=9,claims=tagged,new_lean_theorems=16,total_axiom_audit=77,
    audits={k:v['exit_code'] for k,v in audits.items()},human_verification=False),ensure_ascii=False,indent=2))
