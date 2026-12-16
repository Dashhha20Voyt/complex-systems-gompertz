"""python fetch.py RAW_SU_CSV CACHE OUTPUT -- SPEIbase v2.11 & NOAA ITRDB"""
import concurrent.futures
import hashlib
import json
import math
import struct
import sys
import zlib
from pathlib import Path
import numpy as np
import pandas as pd
import requests

def fetch(url,**kwargs):
    for i in range(3):
        try:
            response=requests.get(url,timeout=35,**kwargs)
            response.raise_for_status()
            return response
        except requests.RequestException:
            if i==2: raise

def distance(lat,lon,b,c):
    x=np.deg2rad(b-lat)
    y=np.deg2rad(c-lon)
    return 12742*np.arcsin(np.sqrt(np.sin(x/2)**2+np.cos(np.deg2rad(lat))*np.cos(np.deg2rad(b))*np.sin(y/2)**2))

def byte_range(url,start,size):
    end=start+size-1
    r=fetch(url+f'?pos={start}-{end}',headers={'Range':f'bytes={start}-{end}'})
    assert r.status_code==206 and r.headers['Content-Range'].startswith(f'bytes {start}-{end}/')
    assert len(r.content)==size
    return r.content

def main(raw,cache,out):
    cache.mkdir(exist_ok=True,parents=True);out.mkdir(exist_ok=True,parents=True)
    su=pd.read_csv(raw,usecols=['SiteID','Longitude','Latitude','HabitatType','Species']).drop_duplicates()
    allpoints=su[['Latitude','Longitude']].drop_duplicates()
    su=su[su.Species.isin(['Tsuga dumosa','Pinus fenzeliana subsp. kwangtungensis'])]
    sites=[dict(site=t.SiteID,name=t.SiteID,part='original' if t.Species=='Tsuga dumosa' else 'pine',
                lat=t.Latitude,lon=t.Longitude,local=t.HabitatType) for t in su.itertuples()]
    meta=cache/'noaa.txt'
    if not meta.exists():
        meta.write_bytes(fetch('https://www.ncei.noaa.gov/access/paleo-search/study/search.json?dataTypeId=18&searchText=TSDU&limit=200').content)
    data=json.loads(meta.read_text(encoding='utf-8-sig'))
    assert not data['page'][0]['next']
    manifest=[]
    def station(s):
        site=s['site'][0]
        geo=site['geo']['properties']
        lat=float(geo['northernmostLatitude']);lon=float(geo['easternmostLongitude'])
        files=[f['fileUrl'] for tab in site['paleoData'] if any(m['speciesCode']=='TSDU' for m in tab['species'])
               for f in tab['dataFile'] if f['fileUrl'].endswith('-rwl-noaa.txt')]
        assert len(files)==1
        url=files[0];code=s['studyCode']
        d=distance(lat,lon,allpoints.Latitude.values,allpoints.Longitude.values).min()
        path=cache/(code+'.txt')
        if not path.exists():path.write_bytes(fetch(url).content)
        return dict(site=code,name=site['siteName'],part='external',lat=lat,lon=lon,local='',
            distance_su_km=d,country=site['locationName'].split('>')[-1],
            investigators=s['investigators'],dataset_doi=s['doi'],url=url,
            sha256=hashlib.sha256(path.read_bytes()).hexdigest())
    with concurrent.futures.ThreadPoolExecutor(5) as pool:
        manifest=list(pool.map(station,data['study']))
    pd.DataFrame(manifest).to_csv(out/'noaa_sources.csv',index=False)
    sites.extend(manifest)
    s=pd.DataFrame(sites)
    s['ix']=np.floor((s.lon+180)*2).astype(int);s['iy']=np.floor((s.lat+90)*2).astype(int)
    s['cell_lon']=s.ix/2-179.75;s['cell_lat']=s.iy/2-89.75
    s.to_csv(cache/'sites.csv',index=False)
    base='https://spei.csic.es/spei_database_2_11/nc/spei03-t.'
    def series(pair):
        i,j=pair;dest=cache/f'spei03_{i}_{j}.bin'
        if not dest.exists():
            idx=byte_range(base+'bin',12*(i+720*j),12)
            offset,size=struct.unpack('<QI',idx)
            dest.write_bytes(zlib.decompress(byte_range(base+'nc',offset,size)))
        vals=np.frombuffer(dest.read_bytes(),dtype='<f4').copy().astype(float)
        assert len(vals)==1488
        vals[abs(vals)>1e20]=np.nan
        assert np.isfinite(vals[24:]).all()
        return pd.DataFrame({'ix':i,'iy':j,'month':pd.date_range('1901-01-01',periods=len(vals),freq='MS'),
                            'spei3':vals})
    with concurrent.futures.ThreadPoolExecutor(7) as pool:
        frames=list(pool.map(series,s[['ix','iy']].drop_duplicates().itertuples(index=False,name=None)))
    result=s[['site','cell_lon','cell_lat','ix','iy']].merge(pd.concat(frames),on=['ix','iy'])
    result.drop(columns=['ix','iy']).to_csv(out/'monthly_spei3.csv',index=False,float_format='%.8g')
    print('sites, climate cells, months:',len(s),len(frames),len(result))

if __name__=='__main__':main(*map(Path,sys.argv[1:4]))
