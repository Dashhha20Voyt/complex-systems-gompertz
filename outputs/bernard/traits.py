"""Audit only the anatomical columns. No demographic data are joined."""
from audit import *
import zipfile,io,collections,itertools
url='https://datadryad.org/api/v2/versions/43438/download'
z=zipfile.ZipFile(io.BytesIO(fetch(url,'zip')))
data=z.read('Bernard.et.al_2019_05-24-19.csv')
assert hashlib.sha256(data).hexdigest()=='384cf5534dc3cb373c7296992a2587bf0cdc17e8c442798ca5e26a1f468ebbb0'
rows=list(csv.DictReader(io.StringIO(data.decode('latin1'))))
for k in ['Renal','Lymph']:print(k,collections.Counter(r[k] for r in rows))
joint=collections.Counter((r['Renal'],r['Lymph']) for r in rows)
save('categories','Renal Lymph rows',[[a,b,n] for (a,b),n in sorted(joint.items())])
dup={x for x,n in collections.Counter(r['SpeciesAccepted'] for r in rows).items() if n>1}
print('duplicate', [r for r in rows if r['SpeciesAccepted'] in dup])
print('examples',[r for r in rows if r['SpeciesAccepted'].lower().startswith(('homo sap','mus mus','canis','ursus','balaen','heteroceph','hydra '))][:18])
print('joint',joint)
