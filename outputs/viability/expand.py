"""Additional search with no publication date, language, outlet or field filters."""
from search import D,terms,save,get,enc,cf,time
import json,sys
extra=[
('historical','Gompertz OR Makeham','Gompertz force mortality Makeham life contingencies historical laws mortality'),
('age_theories','senescence AND evolution AND mortality','Medawar Hamilton Williams Kirkwood disposable soma age specific mortality evolution'),
('russian','старение AND смертность','старение теория надежности смертность жизнеспособность организмов Гаврилов'),
('russian2','жизнеспособность AND устойчивость','математические модели старения организма жизнеспособность теория надежности порог смерти'),
('french','vieillissement AND mortalité','théorie viabilité résilience vieillissement mortalité seuil irréversibilité noyau'),
('german','Altern AND Sterblichkeit','Alterung Sterblichkeit Zuverlässigkeit Lebensdauer Organismus Ausfall'),
('spanish','envejecimiento AND mortalidad','envejecimiento mortalidad teoría fiabilidad viabilidad supervivencia'),
('chinese','衰老 AND 死亡率','衰老 死亡率 可靠性理论 寿命 模型'),
('japanese','老化 AND 死亡率','老化 死亡率 信頼性 寿命 モデル'),
('portuguese','envelhecimento AND mortalidade','envelhecimento mortalidade teoria confiabilidade sobrevivência'),
('viab_econ','viability AND resilience','minimum time crisis resilience viability kernel sustainable renewable resources harvesting minimum capital'),
('storage','reservoir AND storage AND capacity','Rippl mass curve sequent peak reservoir storage sizing cumulative deficit drought'),
('finance','ruin AND reserves','risk theory ruin Gerber Shiu Parisian cumulative drawdown capital injection survival'),
('energygame','energy AND games AND credit','energy games minimal initial credit resource constrained reachability safety energy automata'),
('queue','queue AND workload AND reflection','Skorokhod reflection workload Lindley recursion storage finite dam ruin first passage'),
('network_calculus','network AND backlog','deterministic network calculus service curve backlog bound arrival curve storage'),
('energy_system','energy AND storage AND adequacy','energy storage sizing reliability cumulative energy deficit loss of load duration'),
('metabolism','metabolic AND viability AND networks','flux balance metabolic maintenance viability resource allocation growth feasible space maintenance ATP'),
('autopoiesis','autopoiesis OR "organizational closure"','biological autonomy viability death autopoiesis organizational closure maintenance constraints'),
('control','homeostasis AND control AND viability','homeostasis physiological control viability kernel organism stress homeodynamics adaptation energy'),
('adaptation','"adaptation energy" OR "adaptation resources"','Selye adaptation energy Gorban stress adaptation resources limiting factors mortality'),
('vitalism','(vitality OR vitality loss) AND mortality','vitality survival challenge distribution Strehler Mildvan Saks Anderson mortality stochastic'),
('gero','mortality AND "physiological dysregulation"','physiological dysregulation mortality across species homeostasis allostatic load'),
('organs','"organ age" AND mortality','organ age gaps cross organ interaction mortality longitudinal validation biological aging'),
('bifurcation','(bifurcation OR tipping) AND recovery','rate induced tipping basin instability point no return rescue critical transition hysteresis'),
('committor','"transition path theory" OR committor','transition path theory committor first passage transition states probability'),
('robust','reachability AND safety','Hamilton Jacobi reachability viability robust invariant set safety control barriers'),
('dependence','cascading AND recovery AND networks','interdependent networks recovery cascading failure finite repair resources resilience restoration'),
('systems','self-repair AND reliability','repairable systems reliability load sharing cascading failure phased mission k out n dynamic fault trees'),
('FPT','"first passage" AND mortality','first hitting time threshold regression health status mortality inverse Gaussian survival'),
('delays','"cumulative exposure" AND survival','cumulative exposure model accelerated failure time stress strength shock damage recovery reliability'),
('trees2','resprouting AND drought AND mortality','tree drought recovery resprouting meristem cambial viability carbon hydraulic failure point no return'),
('forest','tree AND mortality AND validation','process based tree mortality model independent evaluation drought tree hydraulic models validation'),
('plantage','(plant OR tree) AND senescence AND modular','trees modularity clonal plants senescence ramet genet mortality aging'),
('hydra','Hydra AND senescence','Hydra senescence regeneration mortality stem cells aging inducible'),
('nematodes','"point of no return" AND heat','C elegans heat shock organism death point no return recovery'),
('thermal2','thermal AND injury AND recovery','thermal injury repair cumulative damage recovery heat tolerance survival ramping'),
('starvation','starvation AND reserves AND survival','starvation mortality predictions fasting endurance body composition reserve animals fish birds'),
('ecotox','survival AND pulse AND recovery','toxicodynamic survival damage recovery multiple pulses GUTS independent validation species'),
('resuscitation','irreversibility AND recovery AND physiological','organism irreversible death recovery circulatory arrest permanence brain function physiological criteria'),
('ident','survival AND "quasi-stationary"','quasi stationary distribution killed process conditional survival identifiability Doob transform'),
('frailty','heterogeneity AND mortality AND selection','frailty heterogeneity mortality plateaus selection age trajectories population'),
('clocks','aging AND "cross-species" AND mortality','cross species longevity prediction clocks mortality leave species out mammals'),
('dissertation','aging AND mortality AND models','thesis dissertation mathematical model aging reliability viability kernel mortality'),
('preprints','aging AND mortality AND damage','preprint aging damage model mortality biological dynamics universality'),
('resource','"energy limited" AND survival','budget constrained repair ageing reserve loss maintenance threshold energy balance biological survival')]
def search(item):
    db,(tag,e,o)=item
    q='TITLE_ABS:('+e+')' if db=='EuropePMC' else o
    if db=='EuropePMC':
        url='https://www.ebi.ac.uk/europepmc/webservices/rest/search?'+enc.urlencode(dict(query=q,format='json',pageSize=100))
    elif db=='OpenAlex':
        url='https://api.openalex.org/works?'+enc.urlencode({'search':q,'per_page':100,'select':'title,doi,publication_year,id'})
    else:
        url='https://api.crossref.org/works?'+enc.urlencode({'query.bibliographic':q,'rows':60,'select':'title,DOI,issued'})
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
        return [db,tag,q,url,total,len(rows),''],[[db,tag,*x] for x in rows]
    except Exception as err:return [db,tag,q,url,'',0,str(err)],[]
if __name__=='__main__':
    items=[(db,x) for x in terms+extra for db in ['OpenAlex','Crossref','EuropePMC']]
    with cf.ThreadPoolExecutor(5) as pool:
        results=[]
        for i,r in enumerate(pool.map(search,items)):
            results.append(r)
            if i%15==0 or i+1==len(items):
                save('expanded_log','database tag query url reported retrieved errors',[x[0] for x in results])
                save('expanded','database tag title doi year id',[r for _,batch in results for r in batch])
                print(i+1,sum(len(batch) for _,batch in results),flush=True)

