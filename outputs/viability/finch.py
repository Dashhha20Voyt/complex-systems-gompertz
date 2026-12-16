"""Forward and backward search around the cross-kingdom test of Finch's hypothesis."""
from extend_refs import meta,search,collect,D,save,get
from supplement import cites,rows
from resolve import resolve
import time
items=[('finch','10.1111/1365-2435.13486'),('dryfinch','10.5061/dryad.7pvmcvdpk'),('complexlife','10.1007/s13752-024-00487-z')]
refs=[meta(x) for x in items]
save('finch','key doi year authors_first_three title record retracted type backward forward',refs)
print([r[:3] for r in refs],flush=True)
collect('finch_cites',search,[('OpenCitations',k,d,0) for k,d in items])
collect('finch_refs',cites,[('CrossrefRefs',{'key':'finch','doi':items[0][1]})])
ds=sorted(set(r['doi'].lower() for f in ['finch_cites','finch_refs'] for r in rows(f) if r['doi']))
log=[];data=[]
for i in range(0,len(ds),30):
    l,v=resolve(ds[i:i+30]);log.append(l);data.extend(v)
    time.sleep(1)
save('finch_meta_log','database tag query url reported retrieved errors',log)
save('finch_meta','database tag title doi year id',data)
a=get('https://datadryad.org/api/v2/datasets/doi%3A10.5061%2Fdryad.7pvmcvdpk')
path=a['_links']['stash:version']['href']
r=get('https://datadryad.org'+path+'/files?per_page=100')
files=[[x['path'],x.get('size'),x.get('digest',''),path] for x in r['_embedded']['stash:files']]
save('finch_files','file bytes digest version',files)
print([x[0] for x in files][:20])
