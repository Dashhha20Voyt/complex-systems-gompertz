"""Exact-name match of two public releases. Results are descriptive, conditional on the published Gompertz fits."""
from audit import *
import xml.etree.ElementTree as ET
import io,zipfile,collections
def table(z,n):
    ss=[''.join(x.itertext()) for x in ET.fromstring(z.read('xl/sharedStrings.xml'))]
    for row in ET.fromstring(z.read('xl/worksheets/sheet'+str(n)+'.xml')).findall('.//{*}row')[1:]:
        data={}
        for c in row:
            v=c.findtext('{*}v')
            if v is not None:data[c.get('r').rstrip('0123456789')]=ss[int(v)] if c.get('t')=='s' else v
        if data.get('A'):yield data
def names():
    z=zipfile.ZipFile(io.BytesIO(fetch('https://datadryad.org/api/v2/versions/43438/download','zip')))
    rows=list(csv.DictReader(io.StringIO(z.read('Bernard.et.al_2019_05-24-19.csv').decode('latin1'))))
    count=collections.Counter(x['SpeciesAccepted'] for x in rows)
    return {x['SpeciesAccepted']:(x['Renal'],x['Lymph']) for x in rows if count[x['SpeciesAccepted']]==1}
def load():
    source=next(x for x in read('reinke_files') if x['file'].endswith('.xlsx'))
    file=cache/source['local']
    assert hashlib.sha256(file.read_bytes()).hexdigest()==source['sha256']
    z=zipfile.ZipFile(file)
    return list(table(z,1)),list(table(z,3))
def species(s):return re.sub(r'_?\d+$','',s.strip().replace(' ','_'))
def compare():
    ecto,endo=load()
    m=names()
    assert (len(ecto),len(endo))==(107,119)
    slopes=next(x for x in read('reinke_files') if x['file'].endswith('.csv'))
    with (cache/slopes['local']).open(encoding='latin1',newline='') as f:
        published={x['SpeciesNameInTree']:float(x['GompertzSlope']) for x in csv.DictReader(f)}
    data=[]
    for row in ecto:
        name=row['A']
        sp=species(name)
        if sp not in m:continue
        b=float(row['O'])
        interval=re.fullmatch(r'\s*(-?[\d.]+)\s*-\s*(-?[\d.]+)\s*',row['P'])
        lo,hi=map(float,interval.groups())
        assert lo<=b<=hi
        csv_id=re.sub(r'_(\d+)$',r'\1',name.replace(' ','_'))
        assert abs(b-published[csv_id])<1e-6
        total,known=int(row['E']),int(row['F'])
        assert 0<=known<=total
        sign='positive' if lo>0 else ('negative' if hi<0 else 'includes_zero')
        data.append([name,sp,*m[sp],b,lo,hi,total,known,known/total,sign,row['B']])
    save('matched','population species Renal Lymph slope lower95 upper95 individuals known_age fraction_known interval source',data)
    save('endotherms','record species Renal Lymph slope',[[x['A'],species(x['A']),*m[species(x['A'])],x['D']] for x in endo if species(x['A']) in m])
    group=[x for x in data if x[2:4]==['3','2']]
    rows=[]
    for label,part in [('all',data),('same_codes',group),('at_least_half_known',[x for x in group if x[9]>=0.5]),('exclude_lizard',[x for x in group if x[1]!='Zootoca_vivipara'])]:
        counts=collections.Counter(x[10] for x in part)
        rows.append([label,len(part),len(set(x[1] for x in part)),counts['positive'],counts['includes_zero'],counts['negative']])
    save('sensitivity','subset populations species positive includes_zero negative',rows)
    print(rows)
if __name__=='__main__':compare()
