from search import *
# Retry failed queries, keeping the initial log. Simplify the Europe PMC title/abstract expression.
if __name__=='__main__':
    with (out/'search_log.csv').open(encoding='utf-8-sig') as f: old=list(csv.DictReader(f))
    jobs=[]
    for db in ['EuropePMC','Crossref']:
        for tag,e,o in queries:
            if not any(x['database']==db and x['tag']==tag and (x['error'] or x['retrieved']=='0') for x in old):continue
            if db=='EuropePMC':
                e={'reliability':'(aging OR ageing) AND mortality AND network','energy':'ageing AND "dynamic energy budget"','plants':'tree AND mortality AND "hydraulic failure"','transfer':'mortality AND "cross-species prediction"','feedback':'Gompertz AND repair'}[tag]
            jobs.append((db,(tag,e,o)))
    with cf.ThreadPoolExecutor(2) as pool:results=list(pool.map(search,jobs))
    for fn,header,rows in [('retry_log','database tag query url reported retrieved error',[x[0] for x in results]),('additional','database tag title doi year id',[r for x in results for r in x[1]])]:
        with (out/(fn+'.csv')).open('w',encoding='utf-8-sig',newline='') as f:
            w=csv.writer(f);w.writerow(header.split());w.writerows(rows)
    print([(a[0],a[1],a[-2],a[-1]) for a,b in results])

