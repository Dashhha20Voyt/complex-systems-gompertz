from supplement import rows
from search import save,time,D
from resolve import resolve
from collections import defaultdict
known=set();tags=defaultdict(set)
priority='raz fl niel vural hime cell carob black ant coral vine conduit leaf dogs far gav gav24 topology spread induced exit mole hamm wave hydro hydra stoch opt sapes tip fishcheck collateral heuristic'.split()
for f in 'forward recovered next focus_cites follow_cites records expanded retry chains references more horizons extra_refs metadata enrich bridges'.split():
    for r in rows(f):
        d=r['doi'].lower()
        if r['title']:known.add(d)
        if r.get('tag') in priority:tags[d].add(r['tag'])
ds=sorted([d for d in tags if d not in known and d.startswith('10.')],key=lambda d:(-len(tags[d]),min(priority.index(k) for k in tags[d]),d))
print(len(ds),flush=True)
logs=[];data=[]
for i in range(0,len(ds),32):
    l,v=resolve(ds[i:i+32]);logs.append(l);data.extend(v)
    save('priority_log','database tag query url reported retrieved errors',logs)
    save('priority','database tag title doi year id',data)
    if '429' in l[-1]:break
    time.sleep(1)
