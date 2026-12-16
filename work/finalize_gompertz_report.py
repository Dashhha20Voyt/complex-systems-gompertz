"""Retain literature search provenance and package only authored deliverables."""
import csv
import hashlib
import json
import pathlib
import re
import shutil
import sys
import xml.etree.ElementTree as ET
import zipfile

sys.stdout.reconfigure(encoding='utf-8')
root = pathlib.Path(__file__).resolve().parents[1]
out = root/'outputs'/'gompertz-technical-report'
tmp = root/'tmp'/'pdfs'/'gompertz-review'

queries = [
    '"1301.6375" aging complex systems mortality',
    'Gompertz law derivation complex systems reliability first passage mortality review',
    'Gompertz law derivation reliability theory Gavrilov Gavrilova 2001 network Vural Morrison Mahadevan',
    '"Increased Network Interdependency Leads to Aging" publication 2014',
    '"Aging in complex interdependency networks" Vural 2014',
    '"derivation" "Gompertz" "law" stochastic model mortality 2025 2026',
    '"Strehler" "Mildvan" "General theory of mortality and aging" 1960',
    'Gompertz law derivation aging mortality theoretical model senescent cells Karin 2019',
    'Gompertz law derivation finite vitality first passage Weitz Fraser 2001 2002',
    'Gompertz law derivation reliability stochastic theoretical models review Olshansky Carnes 1997',
    '"A unifying theory of aging and mortality" 2025 doi',
    '"Senescent cell turnover slows with age" Karin Agrawal 2019 authors',
    '"Explaining mortality rate plateaus" Weitz Fraser 2001 15383',
    '"The Reliability Theory of Aging and Longevity" Gavrilov Gavrilova 2001 pdf aging',
    '"Senescent cell turnover slows" "Supplementary Note 2" Gompertz saturation',
    '"Karin" "Agrawal" "13192" pdf',
    '"Critical dynamics of gene networks" doi 2016',
    '"Gompertz law" "Penna" "computer model" 2001',
]

namespaces={'a':'http://www.w3.org/2005/Atom','o':'http://a9.com/-/spec/opensearch/1.1/'}
tree = ET.parse(tmp/'public'/'arxiv-atom.xml').getroot()
records = []
selected = {'2412.12815':'8','2608.14402':'9','q-bio/0411019':'5',
            '1502.04307':'13','1601.07063':'14'}
for entry in tree.findall('a:entry',namespaces):
    url = entry.findtext('a:id',namespaces=namespaces)
    ident = url.split('/abs/')[-1]
    base = re.sub(r'v\d+$','',ident)
    record = {
        'arxiv_id':ident,'title':' '.join(entry.findtext('a:title',namespaces=namespaces).split()),
        'url':url,'published':entry.findtext('a:published',namespaces=namespaces),
        'updated':entry.findtext('a:updated',namespaces=namespaces),
        'abstract':' '.join(entry.findtext('a:summary',namespaces=namespaces).split()),
        'report_source_id':selected.get(base,''),
        'assessment':'selected for targeted synthesis' if base in selected else
                     'retrieved discovery record; not independently full-text assessed for this short report',
    }
    records.append(record)

with (out/'search-records.csv').open('w',encoding='utf-8-sig',newline='') as stream:
    writer=csv.DictWriter(stream,fieldnames=list(records[0]))
    writer.writeheader()
    writer.writerows(records)

search_log = {
    'date':'2026-11-25',
    'type':'targeted narrative review; no systematic-review or exhaustive-coverage claim',
    'inclusion_focus':'Within-lifetime mechanistic derivations, applicable limits and counterexamples; all three user-supplied PDFs included.',
    'out_of_detailed_scope':'Evolutionary population selection models, pure parametric fitting and forecasting, tumor or epidemic Gompertz growth curves.',
    'web_search':{'queries':queries,'use':'discovery, primary-source metadata checks, citation chaining',
                  'total_hit_counts':'not supplied by web tool; no counts imputed'},
    'arxiv_api':{'query':'all:Gompertz AND (all:mortality OR all:aging OR all:ageing)',
                 'start':0,'max_results':60,'sortBy':'relevance','total_results':
                 int(tree.findtext('o:totalResults',namespaces=namespaces)),
                 'records_retrieved':len(records),'unretrieved_results':6,
                 'limitations':'Only the first 60 ranked records were retrieved; this query misses relevant seed papers and is not an exhaustive scholarly search.'},
    'pubmed_api':{'status':'failed; DNS resolution error',
                  'total_results':None,'export_available':False,
                  'fallback':'Individual primary PubMed and publisher records inspected via the web tool.'},
    'http_retrievals':json.loads((tmp/'public'/'retrieval-log.json').read_text(encoding='utf-8')),
    'user_attachments':json.loads((tmp/'attachments.json').read_text(encoding='utf-8')),
    'synthesis':{'scientific_works':14,'software_references':1,
                 'all_attached_pdfs_included':True,
                 'linked_versions_not_counted_as_independent_studies':True,
                 'independent_human_reviewer':False,
                 'all_supplementary_derivations_verified':False,
                 'simulations_replicated':False,'empirical_data_reanalysed':False},
}
(out/'search-log.json').write_text(json.dumps(search_log,ensure_ascii=False,indent=2),encoding='utf-8')

repro = out/'reproduce'
repro.mkdir(exist_ok=True)
for name in ['build_gompertz_report.py','finalize_gompertz_report.py']:
    shutil.copy2(root/'work'/name,repro/name)
for name in ['arxiv-atom.xml','retrieval-log.json']:
    shutil.copy2(tmp/'public'/name,repro/name)

sources = json.loads((out/'sources.json').read_text(encoding='utf-8'))['sources']
assert len(sources)==14
assert len(set(x['doi'] for x in sources))==14
assert all(x.get('locator') and x.get('qualification_ru') for x in sources)
assert len(records)==60
assert len(sources)==len({s['id'] for s in sources})
report_text=(out/'gompertz-short-technical-report.ru.md').read_text(encoding='utf-8')
assert {int(x) for x in re.findall(r'\*\*\[(\d+)\]',report_text)}==set(range(1,15))
assert report_text.count(r'\[')==report_text.count(r'\]')
assert report_text.count(r'\mathbb')>0
assert 'accompanying' not in report_text

qa_path=out/'quality-check.json'
qa=json.loads(qa_path.read_text(encoding='utf-8'))
assert qa['pdf_pages']==6
qa.update(visual_review='All six final pages inspected; formulas, Cyrillic fonts, table, figure and bibliography checked.',
          glyph_review='Missing Times New Roman symbols U+223C and U+226A embedded with STIX font fallback.',
          metadata_review='14 distinct scientific works, journal/preprint versions linked; 1 separately labelled software reference.',
          title_scope_review='Conditional universality; all-complex-systems claim rejected.',
          source_reading_limit='Source 7 supplementary mathematical derivation not independently inspected.')
qa['pdf_sha256']=hashlib.sha256((out/'gompertz-short-technical-report.ru.pdf').read_bytes()).hexdigest()
qa_path.write_text(json.dumps(qa,ensure_ascii=False,indent=2),encoding='utf-8')

archive=root/'outputs'/'gompertz-technical-report.zip'
with zipfile.ZipFile(archive,'w',zipfile.ZIP_DEFLATED) as bundle:
    for path in sorted(out.rglob('*')):
        if path.is_file():
            bundle.write(path,'gompertz-technical-report/'+path.relative_to(out).as_posix())
with zipfile.ZipFile(archive) as bundle:
    assert bundle.testzip() is None
    assert bundle.read('gompertz-technical-report/gompertz-short-technical-report.ru.pdf')==(out/'gompertz-short-technical-report.ru.pdf').read_bytes()
    assert not any(x.startswith('D:') for x in bundle.namelist())
print('Packaged:',archive)
print('Archive bytes:',archive.stat().st_size)
print('Scientific sources:',len(sources))
print('arXiv records retrieved:',len(records),'of',search_log['arxiv_api']['total_results'])
print('Report pages:',qa['pdf_pages'])
print('FINAL DOCUMENT AND ARCHIVE CHECKS PASSED')
