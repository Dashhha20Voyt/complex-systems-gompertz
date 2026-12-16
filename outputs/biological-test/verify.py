from base import *
import xml.etree.ElementTree as ET
tr=list(ET.parse(P/'us3.xml').iter('table-wrap'))[2].iter('tr')
a=[[''.join(c.itertext()) for c in r.findall('td')] for r in tr][1:15]
q=np.array([float(r[4]) for r in a]);e=np.array([float(r[8]) for r in a])
low=1-(e[:-1]-.5+.005)/(e[1:]+.5-.005)
high=1-(e[:-1]-.5-.005)/(e[1:]+.5+.005)
assert np.all((low<=q[:-1]+.00005)&(high>=q[:-1]-.00005))
print('US Table 3, 13 intervals compatible with reconstruction at published precision')
s=pd.read_csv(O/'slopes.csv')
a=s[s.start==3].set_index(['size','year']);b=s[s.start==5].set_index(['size','year'])
for v in [a,b]:
 assert (v.loc['Giant'].q8>v.loc['Small'].q8).all()
 assert (v.loc['Giant'].absolute>v.loc['Small'].absolute).all()
assert (a.loc['Giant'].b>a.loc['Small'].b).all() and (b.loc['Giant'].hi<b.loc['Small'].lo).all()
assert (a.loc['Giant'].lo>b.loc['Giant'].hi).all()
print('Giant minimum early minus late slope after rounding',min(a.loc['Giant'].lo-b.loc['Giant'].hi))
print('Giant vs small, early years with separated rounding bounds',sum(a.loc['Giant'].lo>a.loc['Small'].hi))
assert np.isclose(pd.read_csv(O/'scores.csv').iloc[0].gain,-.892,atol=.001)
r=pd.read_csv(O/'convex.csv')
assert len(r)==38 and r[r['mode']=='simultaneous'].D.max()==0
assert np.isclose(r[(r.table=='all')&(r['mode']=='point')].factor.iloc[0],1.047094)
print('All checks passed')

