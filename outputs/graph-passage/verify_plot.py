"""Compare tab values exported by the browser against the linear forward equations."""
import json,sys,math
from graph_law import pair,exact
values=json.load(open(sys.argv[1],encoding='utf8'))
errors=[]
for kind,mode,r,points in values:
    edges=pair(0 if kind=='permanent' else r,.3 if kind=='cascade' else 0,.2 if kind=='shock' else 0)
    y={'flat':lambda t:.003,'linear':lambda t:.0003*(1+t),'exp':lambda t:.0001*math.exp(.14*t),'down':lambda t:.025*math.exp(-.12*t)}[mode]
    for t,mu,_ in points:
        expected,_=exact(3,edges,y,t)
        errors.append(abs(mu/expected-1))
assert len(errors)==192 and max(errors)<1.e-6
print('Comparisons',len(errors),'maximum relative numerical difference',max(errors))
