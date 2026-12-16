"""Clinical stage timings in the public BioSample records for Chu et al."""
from pathlib import Path
import re
import sys
import xml.etree.ElementTree as ET
import pandas as pd

src,out=map(Path,sys.argv[1:3])
rows=[]
for file in sorted(src.glob('SAMN*.xml')):
    sample=ET.parse(file).find('.//SAMPLE')
    a={r.findtext('TAG'):r.findtext('VALUE') for r in sample.findall('.//SAMPLE_ATTRIBUTE')}
    stage,dog=a['group'].split('.')
    if 'control' in dog:
        continue
    rows.append(dict(dog=dog,stage=stage,week=int(re.search(r'\d+',a['age'])[0]),accession=sample.get('accession')))
d=pd.DataFrame(rows)
d.to_csv(out/'dog_sources.csv',index=False)
q=d.pivot(index='dog',columns='stage',values='week')
assert q.notna().all().all() and len(q)==6
q['lag']=q.t3-q.t2
q['prediction']=[r.t2+q.drop(k).lag.median() for k,r in q.iterrows()]
q['baseline']=[q.drop(k).t3.median() for k in q.index]
print(q, (q.prediction-q.t3).abs().mean(),(q.baseline-q.t3).abs().mean())
q.to_csv(out/'dog_intervals.csv')
