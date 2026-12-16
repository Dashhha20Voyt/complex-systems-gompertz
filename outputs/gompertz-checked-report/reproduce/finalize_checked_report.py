"""Record reproducibility and final checks for the requested Word deliverable."""
import datetime,hashlib,json,pathlib,re,shutil,sys,zipfile
from lxml import etree
from pypdf import PdfReader
ROOT=pathlib.Path(__file__).resolve().parents[1]
OUT=ROOT/'outputs'/'gompertz-checked-report'
RENDER=ROOT/'tmp'/'gompertz-checked-docx-delivery'
sys.stdout.reconfigure(encoding='utf-8')
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
records=json.loads((OUT/'formal'/'source-manifest.json').read_text(encoding='utf-8'))
assert sum(x['theorems'] for x in records)==61
for r in records:assert digest(OUT/'formal'/r['file'])==r['sha256']
assert records[0]['sha256']=='7a902ee595c92b97e2f52ae44edcd4f14b03f62f60b1d823430d59eedffa7f21'
assert records[1]['sha256']=='dd2700fed8614f52ebbbe23e8b31c57ebef1540af65b19d29fdc5250bf13d950'
log=(OUT/'formal'/'verification.log').read_text(encoding='utf-8')
assert log.count('EXIT CODE: 0')==7
assert 'error:' not in log and 'sorryAx' not in log
axioms=json.loads((OUT/'formal'/'all-axioms.json').read_text(encoding='utf-8'))
assert axioms['count']==61 and axioms['all_passed']
symbolic=json.loads((OUT/'symbolic-checks.json').read_text(encoding='utf-8'))
assert len(symbolic['checks'])==36
citations=json.loads((OUT/'citation-checks.json').read_text(encoding='utf-8'))
assert citations['total_dois']==11 and len(citations['verified'])==11
assert not citations['failed']
pages=json.loads((OUT/'report-content.json').read_text(encoding='utf-8'))
refs=[b for p in pages for b in p['blocks'] if b['kind']=='ref']
assert len(refs)==11
access={1:'Supplied full PDF; model assumptions and equations rechecked.',
2:'Supplied full PDF; queue derivation and difference from absorbing first exit rechecked.',
3:'Supplied preprint full PDF; theory and vehicle figure caption rechecked.',
4:'Primary arXiv full text and published metadata; short-time theorem and rare-FPT limit.',
5:'Primary abstract and model passages; repair versus proliferation interpretation.',
6:'Primary arXiv full text v2; related critical-dynamics and FPT mechanism.',
7:'Primary PubMed abstract and university metadata only; journal full text not retrieved.',
8:'Primary article abstract and formal relationships; population heterogeneity.',
9:'Author PDF v2; Section 2 spectral projection for irreducible Metzler systems.',
10:'Publisher record and primary review; activated escape approximation; no full systematic review.',
11:'Primary arXiv metadata v2 checked 2026-11-26; procedural software citation.'}
registry={'date':'2026-11-26','review_type':'targeted narrative proof audit',
 'verification':'Agent source checks; not independent human verification or evidence of a unique biological mechanism.',
 'sources':[{'id':i,'reference':r['text'],'doi':r['doi'],'url':'https://doi.org/'+r['doi'],
             'access_scope':access[i],'doi_registration_confirmed':True}
            for i,r in enumerate(refs,1)]}
(OUT/'source-registry.json').write_text(json.dumps(registry,ensure_ascii=False,indent=2),encoding='utf-8')
attachments=json.loads((ROOT/'tmp/pdfs/gompertz-review/attachments.json').read_text(encoding='utf-8'))
input_check=[]
for item in attachments:
    p=pathlib.Path(item['path']);actual=digest(p)
    assert actual==item['sha256'],p
    input_check.append({'file':p.name,'sha256':actual,'unchanged':True,'pages':item['pages']})
(OUT/'input-checks.json').write_text(json.dumps(input_check,ensure_ascii=False,indent=2),encoding='utf-8')
search={'date':'2026-11-26','scope':'Targeted recheck of the three supplied PDFs and selected primary mathematical sources.',
 'queries':['site:arxiv.org 2008.04496 Extreme first-passage times random walks networks',
            'site:nature.com s41598-024-51669-5 Gompertz',
            'site:journals.plos.org 0233384 Ledberg Gompertz',
            '"How do we age? A decomposition of Gompertz law"'],
 'services':['web search','primary publisher and author pages','arXiv','PubMed','DOI Handle API','Crossref API'],
 'limits':['Narrative, not systematic or exhaustive.','No independent second reviewer.',
           'Source 7 compared only by primary abstract and metadata.',
           'Three arXiv DOIs have no Crossref metadata; metadata checked against arXiv.',
           'Source DOI registration does not establish claim support or causality.']}
(OUT/'search-log.json').write_text(json.dumps(search,ensure_ascii=False,indent=2),encoding='utf-8')
proofs=[
 ('1','Rare independent FPT product and hazard limits','Lean core plus short analytic proof'),
 ('2','Conditional minimum Gumbel; finite-state hazard bound','Lean analytic statements; CTMC interpretation analytic'),
 ('3','Birth-repair mean and exact linear-network projection','Network projection and growth bounds Lean; generator and Perron theory analytic'),
 ('4','Marked branching backward equation and rare marking','ODE solution and limit Lean; probabilistic ODE derivation analytic'),
 ('5','Nonrenewable reserve crosses repair threshold','Analytic comparison and integrating-factor proof'),
 ('6','General J local determinant and stability','Determinant Lean; linearization theorem analytic'),
 ('7','Affine J phase classification and threshold','Budget, discriminant identities Lean; phase-plane and asymptotics analytic'),
 ('8','Poisson m-hit FPT and rare-clock limit','Rare-clock limit and survival derivative Lean; Erlang integral proof analytic'),
 ('9','Exact versus asymptotic Gompertz and finite-n window','Analytic formulas and Bernoulli inequality; symbolic identity checks'),
 ('10','Inverse clock, resource limit, adaptive budget constraint','Integer-power exponent identity and algebraic constraints Lean; real powers and limits analytic'),
 ('11','Early-time obstruction and Weibull alternatives','Zero multihit hazard Lean; time asymptotics analytic'),
 ('12','Frailty counterexample and nonidentifiability','Frailty integral and counterexample Lean; inverse construction analytic')]
(OUT/'proof-ledger.json').write_text(json.dumps([{'id':a,'claim':b,'verification':c} for a,b,c in proofs],ensure_ascii=False,indent=2),encoding='utf-8')
repro=OUT/'reproduce';repro.mkdir(exist_ok=True)
for name in ['build_checked_docx.py','recheck_gompertz_proofs.py','audit_all_gompertz_axioms.py','audit_gompertz_math.py','finalize_checked_report.py']:
    shutil.copy2(ROOT/'work'/name,repro/name)
docx=OUT/'gompertz-checked-report.ru.docx'
pdf=RENDER/'gompertz-checked-report.ru.pdf'
reader=PdfReader(pdf);assert len(reader.pages)==7
texts=[p.extract_text() for p in reader.pages]
assert all(len(t)>1000 for t in texts)
(RENDER/'readback.txt').write_text('\n\n'.join(f'PAGE {i+1}\n{t}' for i,t in enumerate(texts)),encoding='utf-8')
for i in range(1,8):assert (RENDER/f'page-{i}.png').is_file()
with zipfile.ZipFile(docx) as z:
    assert z.testzip() is None
    xml=etree.fromstring(z.read('word/document.xml'))
    native_math=len(xml.findall('.//{http://schemas.openxmlformats.org/officeDocument/2006/math}oMath'))
    assert native_math==178,native_math
    assert not z.namelist().count('word/media/image1.png')
    assert not xml.findall('.//{http://schemas.openxmlformats.org/wordprocessingml/2006/main}pBdr')
qa={'deliverable':str(docx),'sha256':digest(docx),'pages':7,'native_word_math_objects':native_math,
 'lean_theorems':61,'new_audit_theorems':13,'all_file_and_module_gates_passed':True,
 'all_61_axiom_dependencies_checked':True,'only_standard_axioms':True,
 'old_source_bytes_unchanged':True,'symbolic_checks':36,'bibliography_sources':11,
 'doi_registrations_confirmed':11,'arxiv_metadata_checked_separately':3,
 'visual_qa':'All seven page images inspected; final unchanged pages matched by SHA256.',
 'scope_limit':'Global ODE classification, CTMC path construction, real-power inverse asymptotics, and empirical applicability are not all Lean-formalized.'}
(OUT/'quality-check.json').write_text(json.dumps(qa,ensure_ascii=False,indent=2),encoding='utf-8')
(OUT/'README.ru.md').write_text('''# Повторная проверка доказательств Гомпертца

Итоговый документ — gompertz-checked-report.ru.docx, 7 страниц с редактируемыми уравнениями Word.
Промежуточный PDF используется только для проверки вёрстки и не является отдельной выдачей.

В formal/ находятся три проверенных Lean-исходника, журнал файловых проверок и сборок,
полные SHA256 и проверка зависимостей от аксиом всех 61 утверждения. Новый модуль добавляет
13 утверждений. Старые файлы сохранены побайтово. Lean и mathlib — v4.24.0.
Для воспроизведения поместите исходники в Mathlib/ локального проекта этой версии,
последовательно выполните lake env lean и lake build Mathlib.<имя модуля>.
Порядок: FirstPassageGompertz, GompertzUniversality, GompertzAudit.

proof-ledger.json разделяет Lean-сертификацию, обычные аналитические доказательства
и дополнительные символические проверки. source-registry.json и search-log.json
фиксируют область проверки источников. citation-checks.json подтверждает регистрацию
11 DOI; это не автоматическая проверка того, что статьи поддерживают каждое утверждение.
Для трёх arXiv-источников метаданные сверены отдельно с первичными записями.
Hansen и Strulik сопоставлены по аннотации и метаданным; полный текст не получен.
Обзор нарративный, не систематический. Независимая внешняя рецензия не заявляется.

SymPy 1.14.0 выполнил 36 точных проверок. Примеры m от 1 до 6 не заменяют доказательство
для всех m; общее доказательство в отчёте использует интегральную оценку Эрланга.
Документ содержит ограничения на возрастное окно и порядок пределов n и t.

Процедурная поддержка Scientific Agent Skills (Kassis et al., 2026) указана в библиографии.
''',encoding='utf-8')
print('FINAL CHECKS PASSED:',json.dumps({k:qa[k] for k in ['pages','native_word_math_objects','lean_theorems','symbolic_checks','doi_registrations_confirmed','sha256']},ensure_ascii=False))
