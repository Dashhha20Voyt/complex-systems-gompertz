"""Published aggregate tables from the two reports of REVEAL (one cohort)."""
from pathlib import Path
import sys
import xml.etree.ElementTree as ET
import pandas as pd

src,out=map(Path,sys.argv[1:3])
def extract(id,label):
    doc=ET.parse(src/(id+'.xml'))
    table=next(a for a in doc.findall('.//table-wrap') if a.findtext('label')==label)
    return [[' '.join(''.join(i.itertext()).split()) for i in row] for row in table.findall('.//tbody/tr')]

values=[]
group=''
for row in extract('PMC5980443','Table 4'):
    if len(row)==6:
        group=row[0]
        row=row[1:]
    if len(row)==5:
        values.append([group,*row])
card=pd.DataFrame(values,columns=['group','cohort','CHF','ATE','sudden','CV']).replace('',pd.NA)
card['group']=card.group.ffill()
card=card.astype({c:float for c in card.columns[2:]})
card.to_csv(out/'cat_cardiac_rates.csv',index=False)
values=[]
for row in extract('PMC6872868','Table 3'):
    if len(row)==10:
        group=row[0]
        row=row[1:]
    if len(row)==9:
        values.append([group,*row])
allc=pd.DataFrame(values,columns=['group','cohort','nonCV','CV','all','cancer','renal','GI_syndrome','other','unknown']).replace('',pd.NA)
allc['group']=allc.group.ffill()
allc.to_csv(out/'cat_all_rates.csv',index=False)
assert len(allc)==10 and len(card)==20
cats=allc[allc.group.str.startswith('Age')].copy()
healthy=cats[cats.cohort.eq('Apparently healthy')]
affected=cats[cats.cohort.eq('HCM/HOCM')]
test=pd.DataFrame({'group':affected.group.to_numpy(),'healthy_nonCV':healthy.nonCV.to_numpy(dtype=float),
                   'healthy_all':healthy['all'].to_numpy(dtype=float),'target_all':affected['all'].to_numpy(dtype=float),
                   'target_CV':affected.CV.to_numpy(dtype=float)})
test.to_csv(out/'cat_rate_transfer.csv',index=False)
print(test.to_string(index=False))
import numpy as np
trans=[]
for c in ['cancer','renal','GI_syndrome','other','unknown','CV','nonCV','all']:
    h=healthy[c].to_numpy(dtype=float)
    a=affected[c].to_numpy(dtype=float)
    for j in range(3):
        trans.append(dict(cause=c,transition=j+1,source_difference=h[j+1]-h[j],
                          target_difference=a[j+1]-a[j],same_direction=np.sign(h[j+1]-h[j])==np.sign(a[j+1]-a[j])))
pd.DataFrame(trans).to_csv(out/'cat_cause_directions.csv',index=False)
# Diagnostic category rather than clinic hold-out. The source's subgroup counts
# sum to 305 incident cases, versus its pooled count 307. Allow both unallocated.
audit=[]
for train,n1,k1,test,n2,k2 in [('HCM',131,106,'HOCM',174,153),('HOCM',174,153,'HCM',131,106)]:
    audit.append(dict(train=train,test=test,training_fraction=k1/n1,forecast=n2*k1/n1,observed=k2,
                      sensitivity_min=n2*k1/(n1+2),sensitivity_max=(n2+2)*k1/n1))
pd.DataFrame(audit).to_csv(out/'cat_complication_transfer.csv',index=False)
print(pd.DataFrame(audit).round(2).to_string(index=False))
import re
deaths=[]
for row in extract('PMC6872868','Table 1'):
    if len(row)==5 and re.match(r'^\d+',row[-1]):
        n=int(re.match(r'^\d+',row[-1])[0])
        deaths.append(dict(reported_category=row[0],deaths=n,share_of_653=n/653))
pd.DataFrame(deaths).to_csv(out/'cat_cause_shares.csv',index=False)
groups={'CHF_only':188,'ATE_only':61,'both':56,'unallocated':2}
assert sum(groups.values())==307
bounds=[]
for name,n in groups.items():
    lo=max(0,259-(307-n))
    hi=min(259,n)
    bounds.append(dict(recorded_history=name,cases=n,cardiac_deaths_min=lo,cardiac_deaths_max=hi,
                       share_all_deaths_min=lo/653,share_all_deaths_max=hi/653))
pd.DataFrame(bounds).to_csv(out/'cat_history_bounds.csv',index=False)
