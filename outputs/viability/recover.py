"""Retry broken citation downloads. Resolve titles in shared citation paths first. Back off on rate limiting."""
from supplement import rows,collect
from search import D,save,time
from horizons import search
from resolve import resolve
from collections import defaultdict
collect('recovered',search,[('OpenCitations',r['tag'],r['query'],0) for r in rows('forward_log') if r['errors']])
known=set();groups=defaultdict(set)
for f in 'forward recovered next focus_cites follow_cites records expanded retry chains references more horizons extra_refs metadata enrich'.split():
    if not (D/(f+'.csv')).exists():continue
    for r in rows(f):
        d=r['doi'].lower()
        if r['title']:known.add(d)
        if f in ['forward','next','recovered','focus_cites','follow_cites']:groups[d].add(r['tag'])
ds=sorted([d for d,g in groups.items() if d not in known and len(g)>1],key=lambda d:(-len(groups[d]),d))
print(len(ds),flush=True)
logs=[];data=[]
for i in range(0,len(ds),32):
    l,v=resolve(ds[i:i+32]);logs.append(l);data.extend(v)
    save('bridges_log','database tag query url reported retrieved errors',logs)
    save('bridges','database tag title doi year id',data)
    if '429' in l[-1]:break
    time.sleep(1)
