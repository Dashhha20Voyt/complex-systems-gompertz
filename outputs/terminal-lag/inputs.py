"""Rebuild the four small public input files from the exact published versions."""
from pathlib import Path
import hashlib
import io
import urllib.request
import zipfile
import pandas as pd

ROOT=Path(__file__).resolve().parents[2]
def get(url):
    with urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':'ComparativeAgingResearch/1.0'}),timeout=60) as response:
        return response.read()
def checked(data,digest):
    assert hashlib.sha256(data).hexdigest()==digest
    return data
def put(rel,data):
    path=ROOT/'work'/rel
    path.parent.mkdir(parents=True,exist_ok=True)
    if path.exists() and path.read_bytes()!=data:
        raise ValueError(f'Existing input differs: {path}')
    path.write_bytes(data)
if __name__=='__main__':
    base='https://raw.githubusercontent.com/nstroustrup/2022_hierarchical_process_model/ce9208276dc2fdaad860911da74a393b44d459ad/data/'
    for name,dest,digest in [
        ('all_spans.csv.gz','data28/all_spans.csv.gz','628bc048979e90d65bbde632604e10db9f8e8955ef7638054dce0cfb04ade98f'),
        ('by_hand_training_set_spans.csv.gz','terminal-lag/manual.csv.gz','a649f346de03fa7c892d2c8857396b5a539394adaa12d6a9dccfd5175e55fcd3')]:
        put(dest,checked(get(base+name),digest))
    with zipfile.ZipFile(io.BytesIO(get('https://datadryad.org/api/v2/versions/58779/download'))) as z:
        put('terminal-lag/fly.txt',checked(z.read('Smurf_Paper_Raw_Data.txt'),'1d7f45e8d6becd462956c9600580a3e1fcce44bc7cd9348ab282df98889b3866'))
    put('terminal-lag/trees.xlsx',checked(get('https://zenodo.org/records/5519572/files/BALI_Nottingham_Girdling_Data_2021_rev.xlsx?download=1'),'8baf60c456a51a541dadd9085196ce94293a1cd9e0fc31144a7f5f397be9ad06'))
    raw=get('https://datadryad.org/api/v2/versions/7041/download')
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        payload=checked(z.read('Size and Physiology Data.csv'),'f8977918dd0587e527b23f55a113845574908ebceb62188d0ccaed081fcc13fa')
        p=pd.read_csv(io.BytesIO(payload),sep='\t',encoding='latin1',na_values=['.','. '])
    data=p[['Block','Individual','Month','Age','Competition Treatment','# Rosettes','Total Leaf #','Fv/Fm','SPAD','Mortality']]
    path=ROOT/'work/data32/plant.csv';path.parent.mkdir(parents=True,exist_ok=True)
    if path.exists():pd.testing.assert_frame_equal(data.reset_index(drop=True),pd.read_csv(path))
    else:data.to_csv(path,index=False)
