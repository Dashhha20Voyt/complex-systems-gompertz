"""One-hop backward and forward snowballing. DOI metadata fallback via Crossref and DataCite."""
from search import D,get,enc,save,cf,time
import sys,json,re,hashlib
from pathlib import Path
C=Path(sys.argv[1])
C.mkdir(parents=True,exist_ok=True)
def cached(url):
    f=C/(hashlib.sha256(url.encode()).hexdigest()+'.json')
    if f.exists():return json.loads(f.read_text(encoding='utf8'))
    data=get(url)
    f.write_text(json.dumps(data),encoding='utf8')
    return data
def meta(item):
    key,doi=item
    errors=[]
    for base in ['https://api.openalex.org/works/https://doi.org/','https://api.crossref.org/works/','https://api.datacite.org/dois/']:
        try:
            r=cached(base+enc.quote(doi,safe='/'))
            if 'openalex' in base:
                assert r['doi'].lower().endswith(doi.lower())
                a=', '.join(x['author']['display_name'] for x in r['authorships'][:3])
                return [key,doi,r['publication_year'],a,r['title'],r['id'],r.get('is_retracted'),r.get('type'),len(r.get('referenced_works',[])),r.get('cited_by_count')]
            if 'crossref' in base:
                r=r['message']
                assert r['DOI'].lower()==doi.lower()
                a=', '.join(x.get('family',x.get('name','')) for x in r.get('author',[])[:3])
                return [key,doi,r['issued']['date-parts'][0][0],a,r['title'][0],r['URL'],'',r.get('type'),'','']
            r=r['data']['attributes']
            assert r['doi'].lower()==doi.lower()
            return [key,doi,r['publicationYear'],', '.join(a['name'] for a in r['creators'][:3]),r['titles'][0]['title'],r['url'],'','DataCite','','']
        except Exception as e:errors.append(str(e))
    return [key,doi,'','','',' | '.join(errors),'','','','']
def chain(item):
    key,oid,rel=item
    out=[];log=[]
    pages=5 if key in 'raz fl cell gor black hamm carob gav gav24 vural capture stoch opt niel'.split() else 1
    if key in 'hime decomp intrinsic multi shake portrait egbert cell raz fl gor black carob gav24 niel'.split():
        pages=100
    if rel=='cited_by':pages=100
    for page in range(1,pages+1):
        url='https://api.openalex.org/works?'+enc.urlencode({'filter':rel+':'+oid,'page':page,'per_page':100,'select':'id,doi,title,publication_year'})
        try:
            r=cached(url)
            for x in r['results']:
                out.append(['OpenAlex',key+'_'+rel,x['title'],(x['doi'] or '').removeprefix('https://doi.org/'),x['publication_year'],x['id']])
            log.append([key,rel,url,r['meta']['count'],len(r['results']),''])
            if page*100>=r['meta']['count']:break
        except Exception as e:log.append([key,rel,url,'',0,str(e)]);break
    return out,log
if __name__=='__main__':
    items=[s.split() for s in (D/'seeds.txt').read_text().splitlines() if s.strip()]
    with cf.ThreadPoolExecutor(4) as pool:
        refs=list(pool.map(meta,items))
        save('references','key doi year authors_first_three title record retracted type backward forward',refs)
        print('Metadata',len(refs),[x[0] for x in refs if not x[4]],flush=True)
        if 'meta' in sys.argv:sys.exit()
        tasks=[(x[0],x[5].split('/')[-1],rel) for x in refs if x[5].startswith('https://openalex.org/W') for rel in ['cited_by','cites']]
        batches=[]
        for i,b in enumerate(pool.map(chain,tasks)):
            batches.append(b)
            if i%16==0 or i==len(tasks)-1:
                save('chains','database tag title doi year id',[r for a,_ in batches for r in a])
                save('chains_log','key relation url reported retrieved errors',[r for _,a in batches for r in a])
                print(i+1,sum(len(a) for a,_ in batches),flush=True)

