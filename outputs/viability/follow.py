from extend_refs import meta,search,collect,D,save,cf
items=[s.split() for s in (D/'follow.txt').read_text().splitlines() if s]
with cf.ThreadPoolExecutor(2) as p:refs=list(p.map(meta,items))
save('follow','key doi year authors_first_three title record retracted type backward forward',refs)
print([r[0] for r in refs if not r[4]],flush=True)
collect('follow_cites',search,[('OpenCitations',k,d,0) for k,d in items])
