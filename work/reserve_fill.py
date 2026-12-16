from reserve_meta import *
refs.update(mc='10.1126/sciadv.aay3047',mair='10.1126/science.1086016',kesh='10.1016/j.mad.2023.111837')
def grab(url):
    return json.load(U.urlopen(url,timeout=55))
def pm():
    for i in range(0,len(refs),8):
        try:
            query=' OR '.join('DOI:"'+d+'"' for d in list(refs.values())[i:i+8])
            r=grab('https://www.ebi.ac.uk/europepmc/webservices/rest/search?'+P.urlencode(dict(query=query,format='json',resultType='core',pageSize=40)))
            (M/('pm'+str(i)+'.json')).write_text(json.dumps(r['resultList']['result']))
            print('pm',i,r['hitCount'],flush=True)
        except Exception as e:print(str(e))
def cross():
    for k,d in refs.items():
        if not (M/(k+'.json')).exists() and k!='glaser':
            print(fetch((k,d))[:2],flush=True);time.sleep(1.5)
def retry():
    qs=[('vitality','TITLE_ABS:("vitality model" OR "Strehler-Mildvan") AND TITLE_ABS:mortality'),('agegrowth','TITLE_ABS:("negative senescence" OR "negligible senescence") AND TITLE_ABS:(growth OR model OR maintenance)'),('renew','TITLE_ABS:(redundancy OR regeneration OR "functional reserve") AND TITLE_ABS:(Gompertz OR "mortality model" OR "aging model")'),('repair','TITLE_ABS:("damage and repair" OR "damage accumulation") AND TITLE_ABS:(mortality AND (model OR network))')]
    for n,q in qs:
        try:
            r=grab('https://www.ebi.ac.uk/europepmc/webservices/rest/search?'+P.urlencode(dict(query=q,format='json',pageSize=250)))
            (out/(n+'.ep.json')).write_text(json.dumps(dict(query=q,results=r)))
            print(n,r['hitCount'],flush=True)
        except Exception as e:print(str(e))
if __name__=='__main__':
    with C.ThreadPoolExecutor(3) as pool:
        for j in [pool.submit(f) for f in [pm,cross,retry]]:j.result()
