import urllib.request as U, urllib.parse as P,json,pathlib,concurrent.futures as C,time
out=pathlib.Path('work/reserve-search');out.mkdir(exist_ok=True)
def get(url):
    return json.load(U.urlopen(U.Request(url,headers={'User-Agent':'Research literature review/1.0'}),timeout=17))
def scan(seed):
    name,doi=seed
    try:
        k=get('https://api.openalex.org/works/https://doi.org/'+doi+'?select=id,cited_by_count')['id'].split('/')[-1]
        rec=[]
        for i in range(1,15):
            q='https://api.openalex.org/works?filter=cites:'+k+'&per_page=100&page='+str(i)+'&select=id,title,doi,publication_year,abstract_inverted_index'
            items=get(q)['results'];rec.extend(items)
            (out/(name+'.json')).write_text(json.dumps(rec),encoding='utf-8')
            if len(items)<100:break
        return name,len(rec)
    except Exception as e:return name,str(e)
def ep(q):
    name,query=q
    try:
        r=get('https://www.ebi.ac.uk/europepmc/webservices/rest/search?'+P.urlencode(dict(query=query,format='json',pageSize=1000)))
        (out/(name+'.ep.json')).write_text(json.dumps(dict(query=query,results=r)),encoding='utf-8')
        return name,r['hitCount']
    except Exception as e:return name,str(e)
if __name__=='__main__':
    with C.ThreadPoolExecutor(4) as pool:
        jobs=[pool.submit(scan,p) for p in [('gav','10.1006/jtbi.2001.2430'),('boon','10.1016/j.exger.2015.09.005'),('mod','10.1111/1365-2435.13486'),('laird','10.1016/j.biosystems.2009.10.008'),('vural','10.1103/PhysRevE.89.022811')]]
        jobs.extend(pool.submit(ep,p) for p in [('redundancy','TITLE_ABS:("reliability theory" OR "redundancy model" OR "redundancy exhaustion") AND TITLE_ABS:(aging OR ageing OR senescence)'),('vitality','TITLE_ABS:("vitality model" OR "Strehler-Mildvan") AND TITLE_ABS:mortality'),('modular','TITLE_ABS:(modularity OR modular OR regeneration) AND TITLE_ABS:("negative senescence" OR "actuarial senescence")'),('net','TITLE_ABS:(network OR redundancy) AND TITLE_ABS:(Gompertz AND (repair OR damage))')])
        print([j.result() for j in jobs])
