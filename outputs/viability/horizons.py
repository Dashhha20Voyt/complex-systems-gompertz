"""Broad thematic search. No date, venue, language, or document filters."""
from supplement import collect,rows
from search import get,D,enc
import re,sys
def search(task):
    db,tag,q,page=task
    start=page*100
    url=''
    try:
        if db=='EuropePMC':
            fields=re.findall(r'[^\W_]+',q)
            q='TITLE_ABS:('+' AND '.join(fields[:3])+')'
            url='https://www.ebi.ac.uk/europepmc/webservices/rest/search?'+enc.urlencode(dict(query=q,format='json',pageSize=100))
            r=get(url);total=r['hitCount']
            data=[[x.get('title',''),x.get('doi',''),x.get('pubYear',''),x['source']+':'+x['id']] for x in r['resultList']['result']]
        elif db=='Crossref':
            url='https://api.crossref.org/works?'+enc.urlencode({'query.bibliographic':q,'rows':100,'offset':start,'select':'title,DOI,issued'})
            r=get(url)['message'];total=r['total-results']
            data=[[(x.get('title') or [''])[0],x.get('DOI',''),x.get('issued',{}).get('date-parts',[['']])[0][0],''] for x in r['items']]
        elif db=='DataCite':
            url='https://api.datacite.org/dois?'+enc.urlencode({'query':' AND '.join(q.split()[:3]),'page[size]':100})
            r=get(url);total=r['meta']['total']
            data=[[(x['attributes']['titles'] or [{}])[0].get('title',''),x['id'],x['attributes'].get('publicationYear',''),x['attributes'].get('url','')] for x in r['data']]
        elif db=='OpenCitations':
            url='https://api.opencitations.net/index/v2/citations/doi:'+enc.quote(q,safe='/')
            r=get(url);total=len(r)
            data=[['',m[4:],x.get('creation','')[:4],''] for x in r for m in x['citing'].split() if m.startswith('doi:')]
        return [db,tag,q,url,total,len(data),''],[[db,tag,*v] for v in data]
    except Exception as e:return [db,tag,q,url,'',0,str(e)[:160]],[]
if __name__=='__main__':
    items=[s.split('|') for s in (D/'horizons.txt').read_text(encoding='utf8').splitlines() if s]
    if 'citations' in sys.argv:
        collect('forward',search,[('OpenCitations',r['key'],r['doi'],0) for r in rows('references')])
    else:
        collect('horizons',search,[(db,k,q,0) for k,q in items for db in ['Crossref','EuropePMC','DataCite']])
