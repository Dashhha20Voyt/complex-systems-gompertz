"""Targeted bibliographic search. Store only identifiers and titles."""
from pathlib import Path
import urllib.request as u,urllib.parse as p,json,csv,concurrent.futures as cf,datetime
out=Path(__file__).resolve().parent
queries=[
('reliability','(aging OR ageing OR senescence) AND (reliability theory OR interdependence OR network topology) AND mortality','reliability network aging mortality Gompertz repair topology'),
('diversity','("negative senescence" OR "negligible senescence") AND (model OR growth OR allocation)','negative senescence mortality growth resource allocation model plants animals'),
('universal','(aging OR ageing) AND mortality AND (universal OR unifying) AND ("across species" OR "cross-species" OR interspecific)','universal mortality law aging across species prediction'),
('damage','mortality AND ("damage accumulation" OR "saturating removal" OR "vitality model") AND (aging OR ageing)','damage accumulation vitality model first passage aging mortality across species'),
('energy','mortality AND (senescence OR ageing) AND ("dynamic energy budget" OR "metabolic theory" OR allometry)','dynamic energy budget aging mortality Weibull allometry'),
('plants','(tree OR plant) AND mortality AND ("size-dependent" OR modularity OR "hydraulic failure") AND (model OR prediction)','tree plant age size mortality prediction mechanistic model hydraulic failure'),
('transfer','(aging OR ageing OR senescence) AND mortality AND ("unseen species" OR "leave-one-species-out" OR "cross-species prediction")','cross species prediction age specific mortality held out species animals plants'),
('feedback','mortality AND (aging OR ageing) AND (repair OR resilience) AND (network OR feedback) AND Gompertz','aging network damage repair resilience feedback Gompertz mortality')
]
def request(url):
    with u.urlopen(u.Request(url,headers={'User-Agent':'ComparativeDemographyReview/1.0'}),timeout=35) as f:return json.load(f)
def search(item):
    db,(tag,e,o)=item
    q='TITLE_ABS:('+e+') AND FIRST_PDATE:[1800-01-01 TO 2026-12-09]' if db=='EuropePMC' else o
    if db=='EuropePMC':
        url='https://www.ebi.ac.uk/europepmc/webservices/rest/search?'+p.urlencode(dict(query=q,format='json',pageSize=60))
    elif db=='OpenAlex':
        url='https://api.openalex.org/works?'+p.urlencode({'search':q,'per_page':60,'filter':'to_publication_date:2026-12-09','select':'title,doi,publication_year,id'})
    else:
        url='https://api.crossref.org/works?'+p.urlencode({'query.bibliographic':q,'rows':40,'filter':'until-pub-date:2026-12-09','select':'title,DOI,issued'})
    try:
        r=request(url)
        if db=='EuropePMC':
            total=r['hitCount']
            rows=[(x.get('title',''),x.get('doi',''),x.get('pubYear',''),x['source']+':'+x['id']) for x in r['resultList']['result']]
        elif db=='OpenAlex':
            total=r['meta']['count']
            rows=[(x['title'],(x['doi'] or '').removeprefix('https://doi.org/'),x['publication_year'],x['id']) for x in r['results']]
        else:
            total=r['message']['total-results']
            rows=[((x.get('title') or [''])[0],x.get('DOI',''),x.get('issued',{}).get('date-parts',[['']])[0][0],'') for x in r['message']['items']]
        return [db,tag,q,url,total,len(rows),''],[[db,tag,*x] for x in rows]
    except Exception as err:return [db,tag,q,url,'',0,str(err)],[]
if __name__=='__main__':
    with cf.ThreadPoolExecutor(4) as pool:
        results=list(pool.map(search,[(db,x) for db in ['EuropePMC','OpenAlex','Crossref'] for x in queries]))
    for fn,header,rows in [('search_log','database tag query url reported retrieved error',[x[0] for x in results]),('candidates','database tag title doi year id',[r for x in results for r in x[1]])]:
        with (out/(fn+'.csv')).open('w',encoding='utf-8-sig',newline='') as f:
            w=csv.writer(f);w.writerow(header.split());w.writerows(rows)
    print([(a[0],a[1],a[-2],a[-1]) for a,b in results])

