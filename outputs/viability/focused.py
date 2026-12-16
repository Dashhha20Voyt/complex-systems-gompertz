from extend_refs import meta,search,collect,D,save,cf
items=[s.split() for s in (D/'focused.txt').read_text().splitlines() if s]
with cf.ThreadPoolExecutor(2) as p:refs=list(p.map(meta,items))
save('focused','key doi year authors_first_three title record retracted type backward forward',refs)
print([r[0] for r in refs if not r[4]],flush=True)
collect('focus_cites',search,[('OpenCitations',k,d,0) for k,d in items[:-5]])
