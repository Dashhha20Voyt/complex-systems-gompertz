"""Range-read only real_data.RData members, verifying ZIP CRC. Zenodo 15049079."""
import urllib.request as u,zipfile,io,json,sys,re,time,hashlib
from pathlib import Path
C=Path(sys.argv[1]);C.mkdir(parents=True,exist_ok=True)
class Remote:
    def __init__(self,k):
        self.k=k;self.url='https://zenodo.org/api/records/15049079/files/'+k+'.zip/content'
        self.pos=0;self.start=0;self.buf=b''
        self.size=self.request('-4194304')
    def request(self,span):
        for i in range(4):
            try:
                with u.urlopen(u.Request(self.url,headers={'Range':'bytes='+span}),timeout=75) as f:
                    assert f.status==206
                    start,end,size=map(int,re.findall(r'\d+',f.headers['Content-Range']))
                    buf=f.read(16000000);assert len(buf)==end-start+1
                    self.start,self.buf=start,buf
                    return size
            except Exception:
                if i==3:raise
                time.sleep(2**i)
    def seekable(self):return True
    def tell(self):return self.pos
    def seek(self,n,w=0):
        self.pos=[0,self.pos,self.size][w]+n
        return self.pos
    def read(self,n=-1):
        p=self.pos;end=self.size if n<0 else min(p+n,self.size)
        if p<self.start or end>self.start+len(self.buf):
            self.request(str(p)+'-'+str(min(self.size-1,max(end-1,p+262143))))
        assert self.start<=p and end<=self.start+len(self.buf),(p,end,self.start,len(self.buf))
        self.pos=end;return self.buf[p-self.start:end-self.start]
for k in sys.argv[2:]:
 try:
    with zipfile.ZipFile(Remote(k)) as z:
        names=[n for n in z.namelist() if n.lower().endswith('real_data.rdata') and '__MACOSX' not in n]
        print(k,names,flush=True)
        for n in names:
            dest=C/(k+'_'+Path(n).parent.name+'.rda')
            if not dest.exists():dest.write_bytes(z.read(n))
            print(dest,dest.stat().st_size,flush=True)
            with (C/'graph_sources.tsv').open('a') as f:print(k,n,dest.name,hashlib.sha256(dest.read_bytes()).hexdigest(),sep='\t',file=f)
 except Exception as e:print(k,repr(e),flush=True)

