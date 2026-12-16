from extend_refs import meta,search,collect,D,save,cf,get
def retrieve(item):
    k,d=item
    if k!='drycoral':return meta(item)
    return [k,d,2023,'Madin et al.','Six years of demography data for 11 reef coral species','https://zenodo.org/records/7517462','','dataset','','']
items=[s.split() for s in (D/'complexity.txt').read_text().splitlines() if s]
with cf.ThreadPoolExecutor(2) as p:refs=list(p.map(retrieve,items))
save('complexity','key doi year authors_first_three title record retracted type backward forward',refs)
print([r[0] for r in refs if not r[4]],flush=True)
collect('complex_cites',search,[('OpenCitations',k,d,0) for k,d in items])
