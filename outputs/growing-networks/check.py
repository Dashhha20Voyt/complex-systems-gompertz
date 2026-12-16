"""Python 3.10+ standard library. Regenerates all derived CSVs.
Observed data sources and interpretation are in the README. No fitted graph parameters.
"""
from pathlib import Path
import math as m,csv
P=Path(__file__).resolve().parent
def save(f,labels,rows):
    with (P/f).open('w',newline='') as out:
        w=csv.writer(out);w.writerow(labels.split());w.writerows(rows)
def empirical():
    raw=list(csv.DictReader((P/'observed.csv').open()))
    H=lambda q:-m.log1p(-q)
    res=[];hold=[]
    for group in ('men','women','dogs'):
        g=[row for row in raw if row['group']==group]
        assert len(g)==13
        t=[int(x['age']) for x in g];q=[float(x['q']) for x in g]
        w=float(g[0]['rounding_half_width'])
        h=list(map(H,q))
        trip=[]
        for d in range(1,7):
            for i in range(13-2*d):
                j=i+d;k=j+d
                assert t[i]+t[k]==2*t[j]
                R=h[j]**2/(h[i]*h[k])
                upper=H(q[j]+w)**2/(H(q[i]-w)*H(q[k]-w))
                trip.append([group,t[i],t[j],t[k],R,upper,max(1,R**(-.25)),max(1,upper**(-.25))])
        print(group, 'violations,robust,total',sum(v[4]<1 for v in trip),sum(v[5]<1 for v in trip),len(trip))
        print(next(v for v in trip if v[1]==t[0] and v[2]==t[4 if group=='dogs' else 6]))
        res.extend(trip)
        # Three-point Gompertz-Makeham interpolation on first, fifth and ninth point.
        # Compare with two-point Gompertz on same age span. Last 4 ages withheld.
        A,B,C=h[0],h[4],h[8];z=(C-B)/(B-A);b=(B-A)/(z-1);a=A-b
        assert min(a,b)>0 and z>1
        errs=[[],[]]
        for j in range(13):
            pred=[A*(C/A)**(j/8),a+b*z**(j/4)]
            if j in (0,4,8):assert m.isclose(pred[1],h[j])
            hold.append([group,t[j],h[j],*pred,int(j>8)])
            if j>8:
                for s in range(2):errs[s].append(abs(m.log(pred[s]/h[j])))
        print('extrapolation mean absolute log errors',*[sum(e)/4 for e in errs])
    save('triples.csv','group x y z ratio ratio_upper factor factor_rounding',res)
    save('extrapolation.csv','group age H Gompertz Makeham later',hold)
def V(a,mu,t):
    k=a+mu
    return m.exp(-mu*t)*(m.expm1(k*t)/k if k else t)
def lim(r,a,mu,t,L=1):return L*r*m.exp(a*t)*V(a,mu,t)**(r-1)
def repair(n):
    # N=n^2 independent copies of one network. Two minimal cuts AB, BC.
    # A,B,C denote bits 1,2,4 that are DOWN. Only the living masks are allowed.
    S=[0,1,2,4,5];e=1/n;mu=1.;N=n*n;rate=3.;dt=.01
    u={x:float(x==0) for x in S}
    jump=lambda x,b:mu if x&b else e
    for j in range(201):
        mass=sum(u.values())
        h=N*sum(u[x]*jump(x,b) for x in S for b in (1,2,4) if x^b not in S)/mass
        yield 'overlap_repair',n,j*dt,h,lim(2,0,mu,j*dt,2)
        w=m.exp(-rate*dt);v=u;u={x:w*v[x] for x in S}
        for l in range(1,18):
            y=v.copy()
            for x in S:
                for b in (1,2,4):
                    f=v[x]*jump(x,b)/rate
                    y[x]-=f
                    if x^b in y:y[x^b]+=f
            v=y;w*=rate*dt/l
            for x in S:u[x]+=w*v[x]
def growth(n,k):
    # n^2 independent two-channel parallel blocks, no repair.
    # Each live leaf replaced by k in series at rate 1/(k-1), so alpha=1.
    # u'=-e*u+(u^k-u)/(k-1). Substitution v=u^(-(k-1)) solves it exactly.
    e=1/n;z=k-1;d=1+z*e
    for j in range(201):
        t=j/100
        v=1+z*e*m.expm1(d*t)/d
        u=v**(-1/z);f=e*u+(u-u**k)/z
        h=n*n*2*(1-u)*f/(1-(1-u)**2)
        yield 'series_'+str(k),n,t,h,lim(2,1,0,t)
def models():
    data=[]
    for f in [lambda n:growth(n,2),lambda n:growth(n,3),repair]:
        prev=m.inf
        for n in (20,100,500,2500):
            rows=list(f(n));data.extend(rows)
            err=max(abs(x-y) for *_,x,y in rows)/max(y for *_,y in rows)
            print(rows[0][0],n,round(100*err,5))
            assert err<prev;prev=err
    save('convergence.csv','case n t finite limit',data)
    for j in range(101):
        t=j/10
        assert m.isclose(lim(2,-2,1,t),lim(2,-1.5,2.5,t),rel_tol=1e-12)
if __name__=='__main__':empirical();models()

