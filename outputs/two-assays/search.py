"""Reproducible supplementary search; this is a targeted search, not an exhaustive review."""
from pathlib import Path
import json
import datetime
import urllib.request
import urllib.parse
from concurrent.futures import ThreadPoolExecutor
OUT=Path(__file__).resolve().parent
QUERIES=[
 '(dog OR dogs OR canine OR feline) AND (SDMA OR dimethylarginine) AND creatinine AND (necropsy OR histopathology)',
 'Doberman AND Holter AND echocardiography AND "sudden cardiac death"',
 '("Caenorhabditis elegans" AND pharynx AND necropsy AND ageing)',
 '(plant OR tree OR seedling) AND drought AND rewatering AND ("electrolyte leakage" OR "hydraulic failure") AND mortality',
 'NHANES AND "cystatin C" AND creatinine AND mortality']
def get(q):
    endpoint='https://www.ebi.ac.uk/europepmc/webservices/rest/search?'+urllib.parse.urlencode(dict(query=q,format='json',pageSize=30))
    try:
        result=json.loads(urllib.request.urlopen(endpoint,timeout=12).read())
        return dict(database='Europe PMC',query=q,total=result['hitCount'],first_page=[{'id':i['id'],'source':i['source'],'doi':i.get('doi'),'title':i['title']} for i in result['resultList']['result']])
    except (OSError,ValueError) as original:
        new='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?'+urllib.parse.urlencode(dict(db='pubmed',term=q,retmode='json',retmax=30))
        try:
            res=json.loads(urllib.request.urlopen(new,timeout=15).read())['esearchresult']
            return dict(database='PubMed',query=q,total=int(res['count']),ids=res['idlist'])
        except (OSError,ValueError) as second:
            return dict(query=q,unavailable=[str(original),str(second)])
if __name__=='__main__':
    with ThreadPoolExecutor(5) as pool: records=list(pool.map(get,QUERIES))
    (OUT/'search.json').write_text(json.dumps({'date_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'database':'Europe PMC','queries':records},ensure_ascii=False,indent=2),encoding='utf-8')
