import hashlib,json,pathlib,shutil,zipfile,xml.etree.ElementTree as ET
ROOT=pathlib.Path(__file__).resolve().parents[2]
OUT=ROOT/'outputs/gompertz-synthesis-2026-12-02'
PREV=ROOT/'outputs/gompertz-local-stability-2026-12-02';P=PREV/'project'
S=ROOT/'work/gompertz-literature-2026-12-02';A=S/'novelty-audit'
digest=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
qa=json.loads((OUT/'report-validation/summary.json').read_text(encoding='utf-8'))
assert not qa['unexpected_errors'] and qa['native_equations']==17
assert len(json.loads((OUT/'rendered/pagination.json').read_text(encoding='utf-8')))==5
docx=OUT/'gompertz-short-technical-report.ru.docx'
pdf=OUT/'gompertz-short-technical-report.ru.pdf'
assert qa['docx_sha256']==digest(docx)
shutil.copy2(OUT/'rendered'/pdf.name,pdf)
with zipfile.ZipFile(docx) as z:
    xml=z.read('word/document.xml').decode('utf-8')
    assert xml.count('<pic:pic>')==4
    assert 'нулклин' not in xml.lower()
    assert 'главную изоклину' in xml
    assert z.testzip() is None
manifest=json.loads((P/'manifest.json').read_text(encoding='utf-8'))
proof=json.loads((P/'verification/final-verification.json').read_text(encoding='utf-8'))
assert proof['build_passed'] and proof['all_axioms_standard'] and proof['theorem_count']==218
for name,sha in manifest['modules'].items():assert digest(P/'Mathlib'/name)==sha,name
# Reconcile book records in the bibliographic retrieval, retaining original raw exports.
records=json.loads((A/'pubmed-records.json').read_text(encoding='utf-8'))
known={r['pmid'] for r in records};books=[]
for path in sorted(A.glob('pubmed-records-*.xml')):
    root=ET.parse(path).getroot()
    for book in root.findall('.//PubmedBookArticle'):
        pmid=book.findtext('.//PMID')
        if pmid not in known:
            books.append(dict(pmid=pmid,record_type='PubmedBookArticle',
                title=''.join(book.find('.//ArticleTitle').itertext()) if book.find('.//ArticleTitle') is not None else '',
                abstract=' '.join(''.join(n.itertext()) for n in book.findall('.//AbstractText'))))
            known.add(pmid)
records.extend(books)
(A/'pubmed-records-reconciled.json').write_text(json.dumps(records,ensure_ascii=False,indent=2),encoding='utf-8')
log=json.loads((A/'retrieval-log.json').read_text(encoding='utf-8'))
log['record_reconciliation']=dict(article_records=512,book_records=len(books),
    total_records=len(records),all_requested_ids_returned=len(records)==log['unique_pmids_requested'])
(A/'retrieval-log-reconciled.json').write_text(json.dumps(log,ensure_ascii=False,indent=2),encoding='utf-8')
assert log['record_reconciliation']['all_requested_ids_returned']
notes='''Повествовательный обзор и научная новизна
2 декабря 2026 года

Обзор группирует выбранные линии вывода, не претендует на охват всех публикаций.
Четыре иллюстрации оригинальные, расчётные; экспериментальные данные не использованы.
Введена рабочая спецификация свойств системы: структура, динамические зависимости,
ресурсы ремонта, правило общего отказа, случайность и неоднородность.
Это схема сравнения моделей, не новая универсальная мера сложности.

Существенное уточнение новизны: при точной экспоненциальной экспозиции наш
предельный закон S=exp[-D^m(exp(bt)-1)^m/m!] совпадает с частным случаем
Weibull-Weibull в Bourguignon et al. (2014), раздел 3.2, с параметрами
alpha=D^m/m!, beta=m, lambda=b, gamma=1. Новое распределение не заявляется.
Точный риск пуассоновского порога следует из распределения Эрланга;
критерий устойчивости — применение классической теории линеаризации.
Бюджетная экспонента выводится интегрированием y'=by+g с ограниченным g.
Её объединение с количественными границами конечного FPT-риска — модельный
результат, но его математический приоритет не подтверждён.
Критическая классификация сохраняет собственную динамику ресурса. Показатель
sqrt(t) также предсказывает квазистационарное насыщение; его строгий вывод
для полной системы содержится в Lean-пакете. Общая идея насыщаемого ремонта известна.
Статья Flietner et al. (2025) сама содержит оценки решений и приближения риска;
наш результат не закрывает задачу об ошибках их сетевого приближения.
Заявление первой Lean-формализации Гомпертца вообще не обосновано: существует
препринт K-Lean (2026), DOI 10.21203/rs.3.rs-10086537/v1. Он описывает
положительность и монотонность заданного риска; его код нами не собирался.
Новый отчёт не делает заявлений о первом формальном доказательстве.

Для источников [2] и [8] прочитаны аннотации, не полные статьи; это обозначено
в отчёте. Метаданные [12] на нынешней платформе показывают дату загрузки 2022,
но PDF и выпуск 12(1) относятся к 2014 году; используется год выпуска.
PubMed: 6 целевых запросов, 514 уникальных возвращённых идентификаторов,
512 статей и 2 книжные записи. Широкий третий запрос возвращает 755 результатов,
из них выгружены 300; поиск не исчерпывающий. Не все выгруженные записи
релевантны и не все прочитаны в полном тексте. Эти числа не являются PRISMA-отбором.
API arXiv ответил HTTP 403; доступные страницы и тексты arXiv просмотрены через
веб-инструмент. Издержки поиска и ограничения не трактуются как отсутствие предшественников.
Полнота тематического обзора, научный приоритет и биологическая применимость
не удостоверяются Lean. Независимая человеческая научная проверка не выполнена.
'''
(OUT/'review-notes.ru.txt').write_text(notes,encoding='utf-8')
quality=dict(pages=5,figures=4,references=14,native_equations=17,
    visual_review='All final rendered pages inspected; no clipping or overlap',
    mathematical_proofs='unchanged sources; all 218 hashes match checked manifest',
    human_scientific_review='pending',publication_ready=False,
    artifacts={p.name:digest(p) for p in [docx,pdf]})
(OUT/'quality.json').write_text(json.dumps(quality,ensure_ascii=False,indent=2),encoding='utf-8')
archive=OUT/'gompertz-technical-report-materials.zip'
with zipfile.ZipFile(archive,'w',zipfile.ZIP_DEFLATED) as z:
    for name in [docx.name,pdf.name,'manuscript.md','claims.csv','source_manifest.json',
        'manuscript_manifest.json','consistency_manifest.json','authorship.json',
        'reporting_coverage.json','quality.json','review-notes.ru.txt','equations.json']:
        z.write(OUT/name,pathlib.Path('gompertz-technical-report/report')/name)
    for folder in ['illustrations','report-validation']:
        for path in sorted((OUT/folder).rglob('*')):
            if path.is_file():z.write(path,pathlib.Path('gompertz-technical-report/report')/path.relative_to(OUT))
    for path in sorted(P.rglob('*')):
        if path.is_file() and path.relative_to(P).parts[0]!='report':
            z.write(path,pathlib.Path('gompertz-technical-report/lean')/path.relative_to(P))
    for path in sorted(A.glob('*')):
        if path.is_file():z.write(path,pathlib.Path('gompertz-technical-report/search')/path.name)
    for name in ['build-synthesis-report.py','illustrate-local-report.py','search-novelty-databases.py']:
        z.write(S/name,pathlib.Path('gompertz-technical-report/build')/name)
with zipfile.ZipFile(archive) as z:assert z.testzip() is None
print(json.dumps({'archive':str(archive),'bytes':archive.stat().st_size,**quality},ensure_ascii=False))
