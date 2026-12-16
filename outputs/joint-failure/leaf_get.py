"""Download only small processed graph files from the public Zenodo archive."""
import urllib.request as u,zipfile,io,json,sys
from pathlib import Path
C=Path(sys.argv[1]);C.mkdir(parents=True,exist_ok=True)
key=sys.argv[2];root='https://zenodo.org/api/records/15049079/files/'+key+'.zip'
def get(url,headers={}):
    with u.urlopen(u.Request(url,headers=headers),timeout=45) as f:
        print(f.status,f.headers.get('Content-Range'),f.headers.get('Content-Length'),flush=True)
        return f.read(12000000)
if __name__=='__main__':
    for i,(url,h) in enumerate([(root+'/container',{}),(root+'/content',{'Range':'bytes=-65536'}),('https://zenodo.org/records/15049079/files/'+key+'.zip',{'Range':'bytes=-65536'})]):
        try:
            b=get(url,h);print(b[:120]);(C/(key+str(i))).write_bytes(b)
        except Exception as e:print(e)

