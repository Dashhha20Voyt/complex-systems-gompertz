"""Inventory of the deposited files, without fitting any biological model."""
from search import get,D,http,save
from io import BytesIO
from zipfile import ZipFile
from hashlib import sha256
import pandas as pd
a=get('https://datadryad.org/api/v2/datasets/doi%3A10.5061%2Fdryad.7pvmcvdpk')
path=a['_links']['stash:version']['href']
print(path,flush=True)
url='https://datadryad.org'+path+'/download'
blob=http.urlopen(url,timeout=45).read()
out=[]
with ZipFile(BytesIO(blob)) as z:
    for name in z.namelist():
        if not name.lower().endswith('.csv'):continue
        raw=z.read(name)
        table=pd.read_csv(BytesIO(raw),encoding='latin1',sep=None,engine='python')
        print(name,table.shape,list(table),flush=True)
        for col in table:
            out.append([url,name,sha256(raw).hexdigest(),len(table),col,table[col].count(),table[col].nunique()])
save('finch_inventory','source file sha256 rows column nonempty distinct',out)
