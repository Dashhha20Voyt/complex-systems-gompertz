from extend_refs import meta,search,collect,D,save,cf
from supplement import rows
from resolve import resolve
import time
items=[s.split() for s in (D/'metrics.txt').read_text().splitlines() if s]
with cf.ThreadPoolExecutor(2) as p:refs=list(p.map(meta,items))
save('metrics','key doi year authors_first_three title record retracted type backward forward',refs)
print([r[0] for r in refs if not r[4]],flush=True)
collect('metric_cites',search,[('OpenCitations',k,d,0) for k,d in items])
ds=sorted(set(r['doi'].lower() for r in rows('metric_cites') if r['doi']))
log=[];data=[]
for i in range(0,len(ds),30):
    l,v=resolve(ds[i:i+30]);log.append(l);data.extend(v)
    time.sleep(1)
save('metric_meta_log','database tag query url reported retrieved errors',log)
save('metric_meta','database tag title doi year id',data)
