"""Download verified public inputs. Pass a new directory for the raw data."""
from pathlib import Path
import sys,hashlib,json,urllib.request as u,shutil,csv
O=Path(__file__).resolve().parent
D=Path(sys.argv[1])
D.mkdir(parents=True,exist_ok=True)
for name,(url,digest) in json.loads((O/'sources.json').read_text()).items():
    f=D/name
    if not f.exists():
        temp=f.with_suffix(f.suffix+'.partial')
        with u.urlopen(url,timeout=180) as src,temp.open('wb') as dst:shutil.copyfileobj(src,dst)
        temp.replace(f)
    with f.open('rb') as src:actual=hashlib.file_digest(src,'sha256').hexdigest()
    if digest!=actual:raise ValueError('Different version of '+name)
    print(name,'OK')
import openpyxl
book=openpyxl.load_workbook(D/'nmr4.xlsx',read_only=True,data_only=True)
with (D/'nmr4.csv').open('w',newline='') as f:
    w=csv.writer(f)
    w.writerow(['days','death'])
    for row in book.active.values:
        if row[5] in ['Y','N'] and isinstance(row[6],(float,int)):
            w.writerow([row[6],int(row[5]=='N')])

