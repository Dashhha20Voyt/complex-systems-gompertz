import openpyxl,csv,sys
from pathlib import Path
P=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent/'inputs'
for i in [4,6]:
 w=openpyxl.load_workbook(P/f'nmr{i}.xlsx',read_only=True,data_only=True)
 with (P/f'nmr{i}.csv').open('w',newline='') as f:
  c=csv.writer(f);c.writerow(['days','death'])
  for r in list(w.active.values)[1:]:
   if r[5] in ['Y','N'] and isinstance(r[6],(float,int)):c.writerow([r[6],int(r[5]=='N')])

