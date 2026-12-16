"""Enrich DOI-only citation links with Crossref titles in small batches."""
from supplement import rows,collect
from search import get,enc,D
from collections import Counter
import sys
def resolve(group):
    url='https://api.crossref.org/works?'+enc.urlencode({'filter':','.join('doi:'+d for d in group),'rows':len(group),'select':'title,DOI,issued'})
    total='';out=[];error=''
    try:
        r=get(url)['message'];total=r['total-results']
        for x in r['items']:
            if x['DOI'].lower() in group:
                out.append(['CrossrefMeta','resolve',(x.get('title') or [''])[0],x['DOI'],x.get('issued',{}).get('date-parts',[['']])[0][0],''])
    except Exception as e:error=str(e)[:140]
    return ['CrossrefMeta','resolve',' '.join(group),url,total,len(out),error],out
if __name__=='__main__':
    files=['forward','extra_refs','records','expanded','chains','references','horizons','more','next']
    known=set();missing=Counter()
    for f in files:
        if not (D/(f+'.csv')).exists():continue
        for r in rows(f):
            d=r['doi'].lower()
            if r['title']:known.add(d)
            elif d.startswith('10.'):missing[d]+=1
    ds=[d for d,n in missing.most_common() if d not in known]
    print('Missing',len(ds),flush=True)
    if 'check' in sys.argv:print(str(resolve(ds[:18]))[-450:])
    else:collect('metadata',resolve,[ds[i:i+18] for i in range(0,len(ds),18)])
