from pathlib import Path
import re,csv,sys,xml.etree.ElementTree as ET
from pypdf import PdfReader
O=Path(__file__).resolve().parent
P=Path(sys.argv[1]) if len(sys.argv)>1 else O/'inputs'
def write(name,rows):
 with (O/name).open('w',newline='',encoding='utf8') as f:csv.writer(f).writerows(rows)
s='\n'.join(p.extract_text() for p in PdfReader(P/'dogs.pdf').pages[8:13])
out=[['size','age','year','e']]
k=-1
for line in s.splitlines():
 a=re.search(r'(\d+)(?:–\d+|\+)\s',line)
 if not a:continue
 age=int(a[1])
 if age==0:k+=1
 if k>=5:break
 if age>13:continue
 vals=re.findall(r'([0-9.]+)\s*\(',line)
 assert len(vals)==7,line
 for y,v in enumerate(vals,2013):out.append([['Toy','Small','Medium','Large','Giant'][k],age,y,v])
assert len(out)==491 and len(set(tuple(r[:3]) for r in out))==491
write('us_e.csv',out)
out=[['table','age','dead','alive']]
for r in ET.parse(P/'uk.xml').find(".//table-wrap[@id='Tab2']").iter('tr'):
 t=[c.text.replace(',','') for c in r.findall('td')[:3]]
 if t and re.match(r'\d+–',t[0]):out.append(['all',int(t[0].split('–')[0]),int(t[1]),int(t[2])])
for i,p in enumerate(PdfReader(P/'uk.pdf').pages,1):
 if i<15 or i==23:continue
 s=p.extract_text()
 for a,d,n in re.findall(r'(?m)^\s*(\d+)[−–-]\d+\s+(\d+)\s+(\d+)\s+',s):
  out.append(['S'+str(i),int(a),int(d),int(n)])
write('uk_counts.csv',out)


