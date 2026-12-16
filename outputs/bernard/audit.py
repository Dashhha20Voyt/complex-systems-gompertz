"""Forward citation audit. Local cache stores responses for inspection only."""
from pathlib import Path
import urllib.request as net,urllib.parse as u,csv,json,re,hashlib,concurrent.futures as cf,sys
D=Path(__file__).resolve().parent
cache=Path(sys.argv[1]) if len(sys.argv)>1 else D/'cache'
cache.mkdir(exist_ok=True,parents=True)
seed='10.1111/1365-2435.13486'
def read(n):
    with (D/(n+'.csv')).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def save(n,cols,records):
    with (D/(n+'.csv')).open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.writer(f);w.writerow(cols.split());w.writerows(records)
def fetch(url,fmt='json',timeout=35):
    p=cache/hashlib.sha256(url.encode()).hexdigest()
    if not p.exists():
        req=net.Request(url,headers={'User-Agent':'ComparativeSenescenceReview/1.0'})
        with net.urlopen(req,timeout=timeout) as f:raw=f.read()
        p.write_bytes(raw)
    b=p.read_bytes()
    return json.loads(b) if fmt=='json' else b
def plain(t):return ' '.join(re.sub('<[^>]+>',' ',str(t)).split())
def index(k):
    rows=[];total='';error='';url=''
    try:
        if k=='OpenAlex':
            url='https://api.openalex.org/works/https://doi.org/'+seed
            a=fetch(url);total=a['cited_by_count']
            url='https://api.openalex.org/works?filter=cites:'+a['id'].split('/')[-1]+'&per_page=200'
            for x in fetch(url)['results']:rows.append([(x.get('doi') or '').replace('https://doi.org/',''),x['title'],x['id']])
        elif k=='SemanticScholar':
            url='https://api.semanticscholar.org/graph/v1/paper/DOI:'+seed+'/citations?fields=title,year,externalIds,openAccessPdf,contexts&limit=100'
            a=fetch(url)
            for x in a['data']:
                y=x['citingPaper'];rows.append([y.get('externalIds',{}).get('DOI',''),y.get('title',''),y.get('paperId','')])
            total=len(rows)
        elif k=='OpenCitations':
            url='https://api.opencitations.net/index/v2/citations/doi:'+seed
            a=fetch(url);total=len(a)
            for x in a:rows.append([next((s[4:] for s in x['citing'].split() if s.startswith('doi:')),''),'',x['oci']])
        elif k=='Crossref':
            url='https://api.crossref.org/works/'+seed
            total=fetch(url)['message']['is-referenced-by-count']
        elif k=='EuropePMC':
            url='https://www.ebi.ac.uk/europepmc/webservices/rest/search?'+u.urlencode(dict(query='REF:"'+seed+'"',format='json',pageSize=100))
            a=fetch(url);total=a['hitCount']
            for x in a['resultList']['result']:rows.append([x.get('doi',''),x['title'],x['id']])
        elif k=='OpenAIRE':
            url='https://api.openaire.eu/search/publications?doi='+seed+'&format=json'
            total=len(fetch(url)['response']['results']['result'])
        else:
            url='https://'+k+'/action/downloadSupplement?doi=10.1111%2F1365-2435.13486&file=fec13486-sup-0002-TableS1-S5.docx'
            blob=fetch(url,'bytes')
            if not blob.startswith(b'PK'):raise ValueError('not DOCX')
            (cache/'tables.docx').write_bytes(blob);total=1
    except Exception as e:error=str(e)[:160]
    return [k,url,total,len(rows),error],[[k,d.lower(),plain(t),i] for d,t,i in rows]
def check(d):
    url='https://api.crossref.org/works/'+u.quote(d,safe='/')
    try:
        x=fetch(url)['message'];refs=x.get('reference',[])
        exact=[a for a in refs if (a.get('DOI') or '').lower()==seed]
        other=[a for a in refs if 'bernard' in str(a).lower() or '13486' in str(a)]
        r=(exact or other or [{}])[0]
        return [d,plain(x['title'][0]),', '.join(a.get('family','') for a in x.get('author',[])[:4]),len(refs),len(exact),str(r.get('key','')),str(r.get('author','')),str(r.get('article-title','')),str(r.get('journal-title','')),str(r.get('year','')),url,'']
    except Exception as e:return [d,'','','','','','','','','',url,str(e)[:130]]
if __name__=='__main__':
    with cf.ThreadPoolExecutor(4) as p:
        results=list(p.map(index,['OpenAlex','SemanticScholar','OpenCitations','Crossref','EuropePMC','OpenAIRE','besjournals.onlinelibrary.wiley.com','onlinelibrary.wiley.com']))
        save('indices','source url reported rows error',[x[0] for x in results])
        save('links','source doi title id',[y for x in results for y in x[1]])
        print([(a[0],a[2:]) for a,b in results],flush=True)
        ds=sorted({x['doi'] for x in read('baseline')+read('links') if x['doi']})
        save('audit','doi title authors nrefs exact key cited_author cited_title cited_journal cited_year url error',list(p.map(check,ds)))
