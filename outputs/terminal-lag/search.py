"""Record supplementary PubMed searches and the first page of publication IDs."""
import json
import urllib.parse
import urllib.request
from pathlib import Path
OUT=Path(__file__).resolve().parent
QUERIES=[
 '("chlorophyll fluorescence"[tiab] OR "hydraulic failure"[tiab] OR "membrane failure"[tiab]) AND ("plant mortality"[tiab] OR "drought survival"[tiab] OR "tree mortality"[tiab])',
 'intestinal[tiab] AND ("predicting death"[tiab] OR Smurf[tiab]) AND (Drosophila[tiab] OR flies[tiab])',
 '("movement cessation"[tiab] OR "behavioral aging"[tiab]) AND lifespan[tiab] AND elegans[tiab]',
]
def main():
    out=[]
    for query in QUERIES:
        params=urllib.parse.urlencode(dict(term=query,db='pubmed',retmode='json',retmax=60))
        meta=json.load(urllib.request.urlopen('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?'+params,timeout=25))['esearchresult']
        out.append(dict(query=query,hits=int(meta['count']),first_page=meta['idlist']))
    (OUT/'pubmed.json').write_text(json.dumps(out,ensure_ascii=False,indent=2),encoding='utf-8')
    print([(x['hits'],len(x['first_page'])) for x in out])
if __name__=='__main__':main()
