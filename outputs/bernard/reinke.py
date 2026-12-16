from audit import *
import zipfile,io
def files():
    v='/api/v2/versions/470898'
    expected={r['file']:r['sha256'] for r in read('reinke_files')}
    print(v,flush=True)
    url='https://datadryad.org'+v+'/download'
    z=zipfile.ZipFile(io.BytesIO(fetch(url,'bytes',90)))
    out=[]
    for i,name in enumerate(z.namelist()):
        if name.lower().endswith(('.csv','.xlsx')):
            raw=z.read(name)
            assert hashlib.sha256(raw).hexdigest()==expected[name]
            dest=cache/(str(i)+'_'+Path(name).name)
            dest.write_bytes(raw)
            out.append([v,name,url,hashlib.sha256(raw).hexdigest(),dest.name])
            print(dest.name,len(raw),flush=True)
    save('reinke_files','version file url sha256 local',out)
if __name__=='__main__':files()
