"""Download public research files for the linked-observation analysis."""
from pathlib import Path
import urllib.request as u,sys,hashlib,zipfile,json,concurrent.futures as cf
C=Path(sys.argv[1]);C.mkdir(parents=True,exist_ok=True)
urls={'ftm.html':'https://www.fs.usda.gov/rds/archive/catalog/RDS-2020-0001-2',
'ftm.zip':'https://www.fs.usda.gov/rds/archive/products/RDS-2020-0001-2/RDS-2020-0001-2.zip',
'worm.json':'https://api.github.com/repos/nstroustrup/2022_hierarchical_process_model/contents/',
'coral.json':'https://datadryad.org/api/v2/datasets/doi%3A10.5061%2Fdryad.37pvmcvxr'}
def get(item):
    key,url=item;dest=C/key
    try:
        if not dest.exists():
            with u.urlopen(u.Request(url,headers={'User-Agent':'ComparativeDemographyResearch/1.0'}),timeout=65) as f:
                data=f.read(85000001)
                if len(data)>85000000:raise ValueError('large file')
                dest.write_bytes(data)
        print(key,dest.stat().st_size,hashlib.sha256(dest.read_bytes()).hexdigest(),flush=True)
        if zipfile.is_zipfile(dest):print(zipfile.ZipFile(dest).namelist()[:15],flush=True)
        if key=='coral.json':get(('coral.zip','https://datadryad.org'+json.loads(dest.read_bytes())['_links']['stash:version']['href']+'/download'))
    except Exception as e:print(key,str(e),flush=True)
if __name__=='__main__':
    items=list(urls.items()) if len(sys.argv)==2 else [x.split('=',1) for x in sys.argv[2:]]
    with cf.ThreadPoolExecutor(4) as pool:list(pool.map(get,items))

