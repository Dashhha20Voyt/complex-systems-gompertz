from pathlib import Path
import urllib.request as u,concurrent.futures as cf
P=Path(__file__).parent/'g7src';P.mkdir(exist_ok=True)
def fetch(pair):
    fn,url=pair
    try:
        req=u.Request(url,headers={'User-Agent':'Research data retrieval for comparative mortality study'})
        with u.urlopen(req,timeout=32) as f:
            data=f.read(60000000)
            print(fn,f.status,len(data),data[:72],flush=True)
            (P/fn).write_bytes(data)
    except Exception as e:print(fn,e,flush=True)
if __name__=='__main__':
    with cf.ThreadPoolExecutor(5) as pool:list(pool.map(fetch,{
    'bern.csv':'https://datadryad.org/downloads/file_stream/191098',
    'trees.xlsx':'https://datadryad.org/downloads/file_stream/43313',
    'comp.html':'https://compadredb.org/Data/Compadre',
    'compgit.json':'https://api.github.com/repos/jonesor/compadreDB/contents',
    'rcomp.json':'https://api.github.com/repos/jonesor/Rcompadre/contents/data',
    'bern.pdf':'https://www.kokkonuts.org/wp-content/uploads/Bernard_et_al_2019.pdf',
    'compuser.html':'https://compadredb.org/Data/UserAgreement',
    'treepaper.xml':'https://www.ebi.ac.uk/europepmc/webservices/rest/PMC4983847/fullTextXML'
    }.items()))

