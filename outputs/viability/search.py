"""Reproduce the ranked multi-database search. Store bibliographic fields only."""
from pathlib import Path
import urllib.parse as enc
import urllib.request as http
import json,csv,time,re,concurrent.futures as cf,datetime as dt
D=Path(__file__).resolve().parent
terms=[
('viability','"viability kernel" AND (resilience OR recovery OR physiology)','viability kernel recovery resilience constraints Aubin'),
('reach','("stochastic viability" OR "reach avoid" OR committor) AND (recovery OR survival OR probability)','stochastic viability reach avoid probability committor recovery'),
('death','("point of no return" OR irreversibility) AND (organism OR cell) AND (death OR recovery)','irreversibility point no return biological death dynamics separatrix'),
('aging','(aging OR ageing) AND (mortality OR death) AND (bifurcation OR instability OR "critical slowing down")','ageing mortality bifurcation resilience critical slowing down'),
('collapse','(aging OR ageing) AND (network OR interdependence) AND (collapse OR reliability) AND mortality','aging network reliability cascades repair mortality critical threshold'),
('unify','(aging OR ageing) AND mortality AND (universal OR unifying OR "across species") AND model','universal law aging mortality across species damage model'),
('predict','mortality AND ("cross-species prediction" OR "unseen species" OR "leave-one-species-out")','mortality prediction across unseen species leave one species out'),
('fpt','("first passage" OR "first exit" OR vitality) AND (Gompertz OR senescence) AND mortality','first passage vitality mortality aging self repair Gompertz'),
('damage','(mortality OR lifespan) AND ("damage accumulation" OR "saturating removal") AND model','damage accumulation model mortality regimes threshold aging'),
('reserve','("physiological reserve" OR "functional reserve" OR allostasis) AND (recovery OR resilience) AND mortality','physiological reserve stress recovery resilience survival aging'),
('energy','("dynamic energy budget" OR starvation) AND (survival OR mortality) AND (reserve OR energy) AND model','dynamic energy budget reserve starvation time to death model animals'),
('trees','(tree OR woody) AND drought AND ("point of no return" OR "lethal threshold" OR "hydraulic failure")','tree drought hydraulic failure lethal threshold recovery point no return'),
('desiccation','(tree OR plant) AND drought AND ("time to mortality" OR "time to death" OR "time to hydraulic failure" OR SurEau)','tree drought time to death prediction hydraulic recovery SurEau validation'),
('thermal','("thermal death time" OR "thermal tolerance landscape") AND (survival OR mortality OR recovery)','thermal tolerance landscape mortality prediction fluctuating temperatures validation'),
('guts','("general unified threshold" OR toxicokinetic-toxicodynamic) AND survival AND (validation OR prediction)','GUTS unified threshold model survival validation pulses'),
('exercise','"critical power" AND (reconstitution OR recovery) AND (prediction OR validation)','critical power W prime balance recovery exhaustion prediction'),
('ecology','("negative senescence" OR "negligible senescence") AND (growth OR modularity OR allocation)','negative senescence growth modularity allocation mortality species'),
('buffer','("cumulative damage" OR "shock model" OR "Parisian" OR "drawdown") AND (ruin OR reliability OR survival)','cumulative damage shock repair drawdown Parisian ruin reliability storage'),
('stability','("basin stability" OR survivability OR "rate-induced tipping") AND (resilience OR perturbation) AND dynamics','basin stability survivability rate induced tipping resilience perturbations'),
('prior','(Gompertz OR Weibull) AND (Gavrilov OR Strehler OR redundancy OR frailty) AND mortality','Gavrilov Gompertz Weibull reliability redundancy mortality Strehler'),
('identification','(mortality OR survival) AND (identifiability OR "informative dropout") AND ("multi-state" OR longitudinal OR "competing risks")','identifiability survival competing risks multistate illness death panel observation'),
('comparative','(mortality OR lifespan) AND (hydra OR "naked mole-rat" OR tortoises OR angiosperms) AND (aging OR senescence)','comparative demography tree of life mortality senescence animals plants')]
def get(url):
    with http.urlopen(http.Request(url,headers={'User-Agent':'ComparativeViabilityReview/1.0'}),timeout=28) as f:return json.load(f)
def save(file,header,rows):
    with (D/(file+'.csv')).open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.writer(f);w.writerow(header.split());w.writerows(rows)
def run(item):
    db,(tag,e,o)=item
    if db=='EuropePMC':
        q='TITLE_ABS:('+e+') AND FIRST_PDATE:[1800-01-01 TO 2026-12-09]'
        url='https://www.ebi.ac.uk/europepmc/webservices/rest/search?'+enc.urlencode(dict(query=q,format='json',pageSize=100))
    elif db=='OpenAlex':
        q=o
        url='https://api.openalex.org/works?'+enc.urlencode({'search':q,'per_page':80,'filter':'to_publication_date:2026-12-09','select':'title,doi,publication_year,id'})
    else:
        q=o
        url='https://api.crossref.org/works?'+enc.urlencode({'query.bibliographic':q,'rows':50,'filter':'until-pub-date:2026-12-09','select':'title,DOI,issued'})
    errors=[]
    for attempt in range(2):
        try:
            r=get(url)
            if db=='EuropePMC':
                total=r['hitCount']
                rows=[(x.get('title',''),x.get('doi',''),x.get('pubYear',''),x['source']+':'+x['id']) for x in r['resultList']['result']]
            elif db=='OpenAlex':
                total=r['meta']['count']
                rows=[(x['title'],(x['doi'] or '').removeprefix('https://doi.org/'),x['publication_year'],x['id']) for x in r['results']]
            else:
                total=r['message']['total-results']
                rows=[((x.get('title') or [''])[0],x.get('DOI',''),x.get('issued',{}).get('date-parts',[['']])[0][0],'') for x in r['message']['items']]
            return [db,tag,q,url,total,len(rows),' | '.join(errors)],[[db,tag,*x] for x in rows]
        except Exception as err:errors.append(str(err));time.sleep(1+attempt)
    return [db,tag,q,url,'',0,' | '.join(errors)],[]
if __name__=='__main__':
    with cf.ThreadPoolExecutor(4) as pool:
        results=list(pool.map(run,[(db,x) for x in terms for db in ['EuropePMC','OpenAlex','Crossref']]))
    rows=[r for _,batch in results for r in batch]
    save('search_log','database tag query url reported retrieved errors',[x[0] for x in results])
    save('records','database tag title doi year id',rows)
    unique={}
    for row in rows:
        key=(row[3] or '').lower().strip() or re.sub(r'[^\w]+','',str(row[2]).lower()) or row[-1]
        unique.setdefault(key,row)
    save('unique','database tag title doi year id',unique.values())
    print(len(rows),len(unique),sum(not a[5] for a,b in results))

