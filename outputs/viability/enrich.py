"""Try to identify titles of papers citing multiple seeds via Europe PMC."""
from supplement import rows
from search import get,D,enc,save,cf
from collections import defaultdict
import time
def pack(group):
    q=' OR '.join('DOI:"'+x+'"' for x in group)
    url='https://www.ebi.ac.uk/europepmc/webservices/rest/search?'+enc.urlencode(dict(query=q,format='json',pageSize=100))
    data=[];err='';total=''
    try:
        r=get(url);total=r['hitCount']
        for x in r['resultList']['result']:
            if x.get('doi','').lower() in group:
                data.append(['EuropePMCMeta','lookup',x.get('title',''),x['doi'],x.get('pubYear',''),x['source']+':'+x['id']])
    except Exception as e:err=str(e)[:100]
    return ['EuropePMCMeta','lookup',q,url,total,len(data),err],data
if __name__=='__main__':
    known=set();groups=defaultdict(set)
    for f in 'forward next records expanded retry chains references more horizons extra_refs metadata'.split():
        for r in rows(f):
            d=r['doi'].lower()
            if r['title']:known.add(d)
            if f in ['forward','next']:groups[d].add(r['tag'])
    priority=set('hime cell coral wave vine raz fl black niel ant gav carob exit gor far opt portrait fishcheck induced dogs'.split())
    ds=sorted([d for d,g in groups.items() if d not in known and (len(g)>1 or g&priority)],key=lambda d:(-len(groups[d]),d))
    with cf.ThreadPoolExecutor(3) as pool:
        logs=[];out=[]
        for i,(l,v) in enumerate(pool.map(pack,[ds[j:j+32] for j in range(0,len(ds),32)])):
            logs.append(l);out.extend(v)
            if i%10==0 or i+1==(len(ds)+31)//32:
                save('enrich_log','database tag query url reported retrieved errors',logs)
                save('enrich','database tag title doi year id',out)
                print(len(ds),i+1,len(out),flush=True)
