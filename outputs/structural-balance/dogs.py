"""Independent cohort. Read the supplementary XLSX directly using the standard library."""
from pathlib import Path
import re
import sys
import zipfile
import xml.etree.ElementTree as ET
import numpy as np
import pandas as pd
from evaluate import difference,direction,MIN_N,SETS

OUT = Path(__file__).resolve().parent
NS = {'s':'http://schemas.openxmlformats.org/spreadsheetml/2006/main'}

def read(cols):
    with zipfile.ZipFile(OUT/'dogs.xlsx') as z:
        strings = [''.join(node.itertext()) for node in ET.fromstring(z.read('xl/sharedStrings.xml'))]
        rows = ET.fromstring(z.read('xl/worksheets/sheet1.xml')).findall('.//s:row',NS)
    records = []
    for row in rows[1:]:
        r = {}
        for cell in row.findall('s:c',NS):
            col = re.sub(r'[0-9]','',cell.get('r'))
            if col not in cols:
                continue
            val = cell.findtext('s:v',namespaces=NS)
            if val is not None:
                r[col] = strings[int(val)] if cell.get('t')=='s' else val
        records.append(r)
    return pd.DataFrame(records).apply(pd.to_numeric,errors='coerce')

def baseline():
    d = read(['D','I','K','Y']).dropna().copy()
    d['A'],d['B'] = d.I.ge(1.6),d.K.ge(1.7)
    d['both'],d['either'] = d.A & d.B, d.A | d.B
    d['old'] = d.D.ge(12).astype(int)
    d['group'] = np.select([d.Y.le(10),d.Y.le(20)],['cold','intermediate'],default='hot')
    return d

def forecast():
    rows = []
    for group,g in baseline().groupby('group'):
        sizes = g.old.value_counts()
        r = {'group':group,'young':sizes.get(0,0),'old':sizes.get(1,0)}
        ds = [difference(g,c,c,4) for c in SETS]
        r.update({'delta_'+c:x[0] for c,x in zip(SETS,ds)})
        r['cardiac_structure'] = direction([x[0] for x in ds],[x[1] for x in ds])
        r['cardiac_structure_95'] = direction([x[2] for x in ds],[x[3] for x in ds])
        r['total_prediction']='undetermined'
        rows.append(r)
    pd.DataFrame(rows).to_csv(OUT/'dog-predictions.csv',index=False)

def check():
    d = read(['AB','AC','AF','AH'])
    dead,other = d.AB.notna(),d.AC.notna()
    assert (len(d),dead.sum(),other.sum(),d.AF.isna().sum())==(93,49,11,7)
    assert not (dead & other).any()
    assert not (d.AF.lt(0)).any()
    assert d[dead|other].AF.notna().all()
    unknown = ~(dead|other)&(d.AF.isna()|d.AF.lt(365))
    for cause,mask in [('focal',dead),('rest',other),('total',dead|other)]:
        d[cause+'_lo']=d.AF.le(365)&mask
        d[cause+'_hi']=d[cause+'_lo']|unknown
    b = baseline().join(d,validate='1:1')
    rows = []
    for group,g in b.groupby('group'):
        r={'group':group}
        for cause in ['focal','rest','total']:
            lo,hi = cause+'_lo',cause+'_hi'
            for a,label in enumerate(['young','old']):
                s=g[g.old.eq(a)]
                r[cause+'_'+label+'_certain'],r[cause+'_'+label+'_possible']=s[lo].sum(),s[hi].sum()
            vals = difference(g,lo,hi,3)
            for col,x in zip(['min','max','L95','U95'],vals):
                r[cause+'_'+col]=x
        rows.append(r)
    p = pd.read_csv(OUT/'dog-predictions.csv').merge(pd.DataFrame(rows),on='group',validate='1:1')
    p['eligible'] = p[['young','old']].min(axis=1)>=MIN_N
    p.to_csv(OUT/'dog-results.csv',index=False)
    print(p[['group','young','old','cardiac_structure','focal_min','focal_max','rest_min','rest_max','total_min','total_max']].round(3).to_string(index=False))

if __name__=='__main__':
    {'predict':forecast,'check':check}[sys.argv[1]]()
