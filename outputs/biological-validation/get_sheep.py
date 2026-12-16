"""Download the public Soay sheep data, recording the exact Dryad version."""
from pathlib import Path
import urllib.request as web,json,sys,hashlib,zipfile
d=Path(sys.argv[1]);d.mkdir(parents=True,exist_ok=True)
def get(url):
    with web.urlopen(web.Request(url,headers={'User-Agent':'ComparativeDemographyResearch/1.0'}),timeout=75) as f:return f.read()
url='https://datadryad.org/api/v2/datasets/doi%3A10.5061%2Fdryad.bvq83bkq7'
meta=json.loads(get(url))
url='https://datadryad.org'+meta['_links']['stash:version']['href']+'/download'
print(url)
data=get(url)
(d/'sheep.zip').write_bytes(data)
print(hashlib.sha256(data).hexdigest())
print(zipfile.ZipFile(d/'sheep.zip').namelist())

