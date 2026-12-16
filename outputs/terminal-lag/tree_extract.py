"""Extract tree statuses and census dates from the original public workbook."""
import csv
import hashlib
from pathlib import Path
from openpyxl import load_workbook

ROOT=Path(__file__).resolve().parents[2]; dest=ROOT/'work/terminal-lag'
path=dest/'trees.xlsx'
assert hashlib.sha256(path.read_bytes()).hexdigest()=='8baf60c456a51a541dadd9085196ce94293a1cd9e0fc31144a7f5f397be9ad06'
wb=load_workbook(path,read_only=True,data_only=True)
rows=list(wb['Mortality_data'].values)
fields=['Subplot','TagNumber','Family','SpeciesName','mortality','GirdlingDeathDate']
with (dest/'trees.csv').open('w',encoding='utf-8',newline='') as f:
    w=csv.writer(f);w.writerow(fields)
    for row in rows[7:]:
        w.writerow([row[rows[6].index(k)] for k in fields])
wb.close()
