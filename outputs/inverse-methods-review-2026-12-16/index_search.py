"""Reproduce the two index searches. Ranking is time-dependent."""
import json
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import requests

OUT = Path(__file__).parent
PUBMED = [
    '("surrogate endpoints"[Title] OR "surrogate end points"[Title]) AND (trials[Title] OR randomized[Title] OR meta-analyses[Title])',
    '("profile likelihood"[Title/Abstract] OR "prediction observability"[Title/Abstract]) AND identifiability[Title/Abstract] AND ("dynamic models"[Title/Abstract] OR "systems biology"[Title/Abstract])',
    '(healthspan[Title] AND lifespan[Title] AND Caenorhabditis[Title]) OR (transcriptomic[Title] AND mammalian[Title] AND mortality[Title])',
    '("toxicokinetic-toxicodynamic"[Title/Abstract] OR "general unified threshold"[Title/Abstract]) AND (pulse*[Title/Abstract] OR "delayed mortality"[Title/Abstract])',
    '(dormancy[Title] AND (demographic[Title] OR "mark-recapture"[Title] OR survival[Title])) OR ("masked"[Title] AND "system"[Title] AND failure[Title])'
]
CROSSREF = [
    'prediction and validation profile likelihood Kreutz Raue Timmer prediction intervals',
    'optimal experimental design model discrimination practical identifiability dynamic systems',
    'masked system life data partial cause of failure component reliabilities',
    'live recapture tag resight tag recovery Barker survival dormancy orchid Shefferson',
    'what Markov state models can and cannot do path based observables protein folding history',
    'predicting mortality common garden clone genotype environment survival coral maritime pine genomic offset'
]

def search(source):
    results = []
    queries = PUBMED if source == "PubMed" else CROSSREF
    for query in queries:
        entry = {"database": source, "query": query}
        try:
            if source == "PubMed":
                url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
                params = dict(db="pubmed",term=query,retmode="json",retmax=15,sort="relevance")
                response=requests.get(url,params=params,timeout=12)
                response.raise_for_status()
                data=response.json()["esearchresult"]
                entry.update(total=int(data["count"]),first_pmids=data["idlist"])
                time.sleep(.4)
            else:
                url="https://api.crossref.org/works"
                params={"query.bibliographic":query,"rows":10,"select":"DOI,title"}
                response=requests.get(url,params=params,timeout=12)
                response.raise_for_status()
                data=response.json()["message"]
                entry.update(total_query_matches=data["total-results"],first_records=data["items"])
            entry["url"]=response.url
        except (ValueError, KeyError, requests.RequestException) as exc:
            entry["error"]=str(exc)
        results.append(entry)
    return results

if __name__=="__main__":
    with ThreadPoolExecutor(2) as pool:
        result=sum(pool.map(search,["PubMed","Crossref"]),[])
    (OUT/"index-search.json").write_text(json.dumps(result,ensure_ascii=False,indent=2),encoding="utf-8")
    for x in result:
        print(x["database"],len(x.get("first_pmids",x.get("first_records",[]))),x.get("error",""))
