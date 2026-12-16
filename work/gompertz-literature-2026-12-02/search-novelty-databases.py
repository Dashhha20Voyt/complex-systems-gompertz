"""Bounded reproducible bibliographic searches, no private document transmission."""
import datetime,json,pathlib,time,urllib.request,urllib.parse,xml.etree.ElementTree as ET
ROOT=pathlib.Path(__file__).resolve().parents[2]
OUT=ROOT/'work/gompertz-literature-2026-12-02/novelty-audit';OUT.mkdir(exist_ok=True)
NOW='2026-12-02'
logs=[];records={}
def get(url,name):
    t=time.monotonic()
    request=urllib.request.Request(url,headers={'User-Agent':'LiteratureNoveltyAudit/1.0'})
    try:
        with urllib.request.urlopen(request,timeout=22) as r:data=r.read()
        (OUT/name).write_bytes(data)
        logs.append({'date':NOW,'url':url,'file':name,'status':'ok','bytes':len(data)})
        return data
    except Exception as e:
        logs.append({'date':NOW,'url':url,'status':'error','error':str(e)})
        print(json.dumps(logs[-1]),flush=True)
        return None
    finally:
        time.sleep(max(0,1.05-(time.monotonic()-t)))
queries=[
 'Gompertz[Title/Abstract] AND ("first passage"[Title/Abstract] OR "first exit"[Title/Abstract] OR "extreme value"[Title/Abstract])',
 'Gompertz[Title/Abstract] AND (repair[Title/Abstract] OR replenishment[Title/Abstract] OR resource[Title/Abstract])',
 '(aging[Title/Abstract] OR ageing[Title/Abstract]) AND repair[Title/Abstract] AND (bifurcation[Title/Abstract] OR stability[Title/Abstract])',
 'Gompertz[Title/Abstract] AND (mechanistic[Title/Abstract] OR derivation[Title/Abstract] OR network[Title/Abstract])',
 '("saturating repair"[Title/Abstract] OR "saturating removal"[Title/Abstract]) AND (aging[Title/Abstract] OR ageing[Title/Abstract])',
 'antithetic[Title/Abstract] AND (boundedness[Title/Abstract] OR "positive feedback"[Title/Abstract] OR growth[Title/Abstract])']
allids=set()
for i,query in enumerate(queries,1):
    term='('+query+') AND ("1800/01/01"[Date - Publication] : "2026/12/02"[Date - Publication])'
    url='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?'+urllib.parse.urlencode(
        dict(db='pubmed',term=term,retmode='json',retmax=300,tool='literature_novelty_audit'))
    raw=get(url,f'pubmed-search-{i}.json')
    if raw:
        body=json.loads(raw)['esearchresult'];ids=body.get('idlist',[]);allids.update(ids)
        logs[-1].update(query=term,total=int(body['count']),retrieved=len(ids),complete=len(ids)==int(body['count']))
        print(json.dumps({'db':'PubMed','query':i,'total':body['count'],'retrieved':len(ids)}),flush=True)
for batch,start in enumerate(range(0,len(allids),150),1):
    ids=sorted(allids)[start:start+150]
    url='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?'+urllib.parse.urlencode(
        dict(db='pubmed',id=','.join(ids),retmode='xml',tool='literature_novelty_audit'))
    raw=get(url,f'pubmed-records-{batch}.xml')
    if raw:
        xml=ET.fromstring(raw)
        for article in xml.findall('.//PubmedArticle'):
            pmid=article.findtext('./MedlineCitation/PMID')
            text=lambda tag:' '.join(''.join(n.itertext()) for n in article.findall(tag))
            records[pmid]={'pmid':pmid,'title':text('.//ArticleTitle'),'abstract':text('.//AbstractText'),
                'doi':next((n.text for n in article.findall('.//ArticleId') if n.get('IdType')=='doi'),''),
                'year':article.findtext('.//PubDate/Year'),'journal':text('.//Journal/Title')}
        logs[-1].update(requested=len(ids),returned=len(xml.findall('.//PubmedArticle')))
axqueries=[
 'all:Gompertz AND (all:repair OR all:passage OR all:extreme)',
 'all:antithetic AND (all:boundedness OR all:unstable OR all:autocatalytic)',
 'ti:"aging" AND all:"repair" AND all:"resource"']
for i,query in enumerate(axqueries,1):
    time.sleep(3.1)
    url='https://export.arxiv.org/api/query?'+urllib.parse.urlencode(dict(
        search_query=query,start=0,max_results=200,sortBy='relevance',sortOrder='descending'))
    raw=get(url,f'arxiv-search-{i}.xml')
    if raw:
        xml=ET.fromstring(raw);ns={'a':'http://www.w3.org/2005/Atom','o':'http://a9.com/-/spec/opensearch/1.1/'}
        total=xml.findtext('o:totalResults',namespaces=ns)
        entries=[{k:n.findtext('a:'+k,namespaces=ns) for k in ['id','title','summary','published','updated']}
                 for n in xml.findall('a:entry',ns)]
        logs[-1].update(query=query,total=total,retrieved=len(entries),complete=total is not None and len(entries)==int(total))
        (OUT/f'arxiv-records-{i}.json').write_text(json.dumps(entries,ensure_ascii=False,indent=2),encoding='utf-8')
        print(json.dumps({'db':'arXiv','query':i,'total':total,'retrieved':len(entries)}),flush=True)
(OUT/'pubmed-records.json').write_text(json.dumps(list(records.values()),ensure_ascii=False,indent=2),encoding='utf-8')
(OUT/'retrieval-log.json').write_text(json.dumps({'date':NOW,'review':'targeted novelty search, single assessor',
    'unique_pmids_requested':len(allids),'unique_pmids_retrieved':len(records),'requests':logs},ensure_ascii=False,indent=2),encoding='utf-8')
(OUT/'titles.txt').write_text('\n'.join(f"{p['pmid']} | {p['year']} | {p['doi']} | {p['title']}" for p in records.values()),encoding='utf-8')
print(json.dumps({'pmids_requested':len(allids),'pmids_retrieved':len(records),'requests':len(logs)}),flush=True)
