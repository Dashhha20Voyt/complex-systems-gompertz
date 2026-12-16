"""Public bibliographic snapshots and selected primary texts; no private documents uploaded."""
import datetime
import json
import pathlib
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET

root = pathlib.Path(__file__).resolve().parents[1]
out = root / 'tmp' / 'pdfs' / 'gompertz-review' / 'public'
out.mkdir(parents=True, exist_ok=True)
log = []

def fetch(name, url):
    item = {'name': name, 'url': url, 'date': '2026-11-25'}
    try:
        req = urllib.request.Request(url, headers={'User-Agent': 'GompertzTechnicalReport/1.0 (public literature review)'})
        with urllib.request.urlopen(req, timeout=25) as reply:
            data = reply.read()
            item.update(status=reply.status, bytes=len(data), content_type=reply.headers.get('Content-Type'))
        (out / name).write_bytes(data)
        if name.endswith('.xml'):
            tree = ET.fromstring(data)
            (out / (name+'.txt')).write_text('\n'.join(tree.itertext()), encoding='utf-8')
    except Exception as exc:
        item['error'] = str(exc)
    log.append(item)
    (out / 'retrieval-log.json').write_text(json.dumps(log, ensure_ascii=False, indent=2), encoding='utf-8')
    print(json.dumps(item, ensure_ascii=True), flush=True)

term = '("Gompertz"[Title/Abstract]) AND (derivation[Title/Abstract] OR mechanistic[Title/Abstract] OR reliability[Title/Abstract] OR "damage accumulation"[Title/Abstract] OR "network"[Title/Abstract]) AND ("1800/01/01"[Date - Publication] : "2026/11/25"[Date - Publication])'
fetch('pubmed-esearch.json', 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?' +
      urllib.parse.urlencode(dict(db='pubmed', term=term, retmode='json', retmax='80', sort='relevance')))
pubmed = out / 'pubmed-esearch.json'
if pubmed.exists():
    result = json.loads(pubmed.read_text())['esearchresult']
    print('PUBMED_COUNT', result['count'], 'RETRIEVED_IDS', len(result['idlist']), flush=True)
    if result['idlist']:
        fetch('pubmed-records.xml', 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?' +
              urllib.parse.urlencode(dict(db='pubmed', id=','.join(result['idlist']), retmode='xml')))
fetch('arxiv-atom.xml', 'https://export.arxiv.org/api/query?' + urllib.parse.urlencode({
    'search_query': 'all:Gompertz AND (all:mortality OR all:aging OR all:ageing)',
    'start': 0, 'max_results': 60, 'sortBy': 'relevance', 'sortOrder': 'descending'}))
fetch('karin2019.xml', 'https://www.ebi.ac.uk/europepmc/webservices/rest/PMC6889273/fullTextXML')
fetch('flietner2025.xml', 'https://www.ebi.ac.uk/europepmc/webservices/rest/PMC12328599/fullTextXML')
fetch('finkelstein2012.pdf', 'https://www.demographic-research.org/volumes/vol26/9/26-9.pdf')
fetch('gavrilov2001.pdf', 'https://www.kokkonuts.org/wp-content/uploads/Gavrilov_Gavrilova_2001.pdf')
fetch('weitz2001.pdf', 'https://pdodds.w3.uvm.edu/files/papers/others/2001/weitz2001a.pdf')
