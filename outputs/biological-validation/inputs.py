"""Download exact inputs to private working directories, verify SHA-256, reduce plant data."""
from pathlib import Path
import pandas as pd
import zipfile,shutil,hashlib,sys,json,urllib.request
D=Path(__file__).resolve().parent
raw,cache=map(Path,sys.argv[1:3])
for d in (raw,cache):d.mkdir(parents=True,exist_ok=True)
def source(f,url,digest):
    if not f.exists():
        temp=f.with_suffix(f.suffix+'.partial')
        with urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':'ComparativeDemographyResearch/1.0'}),timeout=240) as a,temp.open('wb') as b:
            shutil.copyfileobj(a,b)
        temp.replace(f)
    with f.open('rb') as a:actual=hashlib.file_digest(a,'sha256').hexdigest()
    if actual!=digest:raise ValueError('Different archive bytes for '+f.name+' — verify version before repeating analysis')
    print(f.name,'OK')
for manifest in ['sources.json','geography_sources.json']:
    for n,(url,digest) in json.loads((D/manifest).read_text()).items():source(raw/n,url,digest)
url='https://datadryad.org/api/v2/versions/'
source(cache/'sheep.zip',url+'468299/download','76553c1810f6236fcba7e8594225077440d191d8c645048d04465eca17d4b5eb')
source(cache/'plant.zip',url+'7041/download','9625ef6ff1c51d5f40f0b83048ba81b2f98a817a3a6dde494dce8a6d1176d21d')
with zipfile.ZipFile(cache/'plant.zip') as archive:
    p=pd.read_csv(archive.open('Size and Physiology Data.csv'),sep='\t',encoding='latin1',na_values=['.','. '])
    p[['Block','Individual','Month','Age','Competition Treatment','# Rosettes','Total Leaf #','Fv/Fm','SPAD','Mortality']].to_csv(cache/'plant.csv',index=False)

