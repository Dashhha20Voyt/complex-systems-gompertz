from search import get,D,save,enc,cf
from horizons import search,collect
def meta(pair):
    k,d=pair
    if d.startswith('10.5061'):
        u='https://api.datacite.org/dois/'+d
        r=get(u)['data']['attributes']
        return [k,d,r['publicationYear'],', '.join(x['name'] for x in r['creators'][:3]),r['titles'][0]['title'],u,'','dataset','','']
    u='https://api.crossref.org/works/'+d
    try:
        r=get(u)['message']
        assert r['DOI'].lower()==d.lower()
        return [k,d,r['issued']['date-parts'][0][0],', '.join(x.get('family','') for x in r.get('author',[])[:3]),r['title'][0],u,'',r.get('type',''),'','']
    except Exception as e:
        try:
            u='https://www.ebi.ac.uk/europepmc/webservices/rest/search?'+enc.urlencode(dict(query='DOI:"'+d+'"',format='json'))
            r=next(x for x in get(u)['resultList']['result'] if x.get('doi','').lower()==d.lower())
            return [k,d,r['pubYear'],r.get('authorString',''),r['title'],u,'',r.get('pubType',''),'','']
        except Exception:return [k,d,'','','',str(e),'','','','']
if __name__=='__main__':
    items=[s.split() for s in (D/'more.txt').read_text().splitlines() if s]
    with cf.ThreadPoolExecutor(2) as p:refs=list(p.map(meta,items))
    save('more','key doi year authors_first_three title record retracted type backward forward',refs)
    print([x[0] for x in refs if not x[4]],flush=True)
    collect('next',search,[('OpenCitations',k,d,0) for k,d in items])
