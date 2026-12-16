"""Additional citation sources independent of OpenAlex; retries of unsuccessful unrestricted searches."""
from search import get,save,D,enc,cf
from expand import terms,extra,search
import csv
def rows(s):
    with (D/(s+'.csv')).open(encoding='utf-8-sig') as f:return list(csv.DictReader(f))
def cites(task):
    db,r=task
    d=r['doi']
    tag=r['key']
    data=[]
    url=''
    err=''
    total=''
    try:
        if db=='CrossrefRefs':
            url='https://api.crossref.org/works/'+enc.quote(d,safe='/')
            refs=get(url)['message'].get('reference',[])
            total=len(refs)
            for x in refs:
                title=x.get('article-title','') or ('' if x.get('DOI') else x.get('unstructured','')[:360])
                if title or x.get('DOI'):data.append([db,tag,title,x.get('DOI',''),x.get('year',''),''])
        else:
            url='https://www.ebi.ac.uk/europepmc/webservices/rest/search?'+enc.urlencode(dict(query='DOI:"'+d+'"',format='json'))
            records=get(url)['resultList']['result']
            med=next((x for x in records if x['source']=='MED' and x.get('doi','').lower()==d.lower()),None)
            if med is None:raise ValueError('No matching MED record')
            url='https://www.ebi.ac.uk/europepmc/webservices/rest/MED/'+med['id']+'/citations?format=json&pageSize=1000'
            r=get(url)
            total=r.get('hitCount',0)
            for x in r.get('citationList',{}).get('citation',[]):
                data.append([db,tag,x.get('title',''),x.get('doi',''),x.get('pubYear',''),x.get('source','')+':'+x.get('id','')])
    except Exception as e:err=str(e)[:150]
    return [db,tag,d,url,total,len(data),err],data
def collect(name,f,jobs):
    log=[];data=[]
    with cf.ThreadPoolExecutor(5) as pool:
        for i,(l,v) in enumerate(pool.map(f,jobs)):
            log.append(l);data.extend(v)
            if i%20==0 or i+1==len(jobs):
                save(name+'_log','database tag query url reported retrieved errors',log)
                save(name,'database tag title doi year id',data)
                print(name,i+1,len(data),flush=True)
if __name__=='__main__':
    by={t[0]:t for t in terms+extra}
    collect('retry',search,[(r['database'],by[r['tag']]) for r in rows('expanded_log') if r['errors']])
    collect('extra_refs',cites,[(db,r) for r in rows('references') for db in ['CrossrefRefs','EuropePMCForward']])
