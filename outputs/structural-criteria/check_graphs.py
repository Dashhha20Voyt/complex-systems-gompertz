"""Python 3.10+ standard library. Run to regenerate counts, trajectories and checks.
Time unit fixed by a per-edge damage rate of 1. No empirical inputs.
"""
from fractions import Fraction as F
from collections import Counter,defaultdict
from itertools import combinations
from pathlib import Path
from math import exp,fsum
import csv
O=Path(__file__).resolve().parent
# Undirected, terminals 0 and 1. Edge order also used in GraphCheck.lean.
graphs={
'A':[(0,5),(5,1),(0,2),(2,6),(6,1),(6,3),(3,4),(4,1)],
'B':[(0,2),(2,5),(5,3),(3,1),(0,6),(6,1),(6,4),(4,1)]}
bits=[1<<i for i in range(8)]
def works(E,x):
    seen={0}
    for _ in range(7):
        for b,(i,j) in zip(bits,E):
            if x&b and (i in seen or j in seen):seen.update([i,j])
    return 1 in seen
def gates(tag,x):
    a,b,c,d,e,f,g,h=[bool(x&k) for k in bits]
    return (a and b or c and d and (e or f and g and h)) if tag=='A' else (
        a and b and c and d or e and (f or g and h))
def features(S,x):
    up=[b for b in bits if b&x]
    crit=[b for b in up if x^b not in S]
    singles=[b for b in up if x^b in S]
    D=sum((x^b^c) not in S for b,c in combinations(singles,2))
    R=sum((x^b^c) in S for b in crit for c in bits if not x&c)
    return len(crit),D,R
def gen(S,x,v,mu=1):
    return sum((1 if x&b else mu)*(v.get(x^b,0)-v[x]) for b in bits)
def groups(S,feat):
    # Strong lumpability refinement for rates 1. Count neighbours in each live class.
    def ids(tags):
        keys={};return {i:keys.setdefault(tags[i],len(keys)) for i in sorted(S)}
    c=ids({x:(feat[x][0],) for x in S})
    while True:
        t=ids({x:(c[x],tuple(sorted(c[x^b] for b in bits if x^b in S))) for x in S})
        if t==c:break
        c=t
    # Compare complete survival profiles via Cayley-Hamilton, exact integers.
    vec={i:1 for i in S};hist={i:[] for i in S}
    for _ in range(len(S)):
        for i in S:hist[i].append(vec[i])
        vec={i:gen(S,i,vec) for i in S}
    for x,y in combinations(sorted(S),2):
        if feat[x]==feat[y] and hist[x]!=hist[y]:
            print('same local features:',x,y,feat[x],hist[x][:5],hist[y][:5]);break
    print('local triples, survival profiles, stable partition:',
          len(set(feat.values())),len(set(tuple(t) for t in hist.values())),len(set(c.values())))
    return hist[255]
def start(S,f,p,mu):
    q=1-p;w={x:p**x.bit_count()*q**(8-x.bit_count()) for x in S}
    H=sum(w.values())
    def av(v):return sum(w[x]*v(x) for x in S)/H
    h,D,R=(av(lambda x:f[x][i]) for i in range(3))
    var=av(lambda x:f[x][0]**2)-h*h
    deriv=2*D-mu*R-var
    assert R==2*q/p*D
    # Independent generator check: h = -S'/S and h' = h^2-S''/S at 0.
    ones={x:1 for x in S}
    v={x:gen(S,x,ones,mu) for x in S}
    assert -av(v.get)==h
    assert h*h-av(lambda x:gen(S,x,v,mu))==deriv
    # Validate formula via derivative of the reliability polynomial.
    assert H==p**2+p**3-p**6-p**7+p**8
    Hp=2*p+3*p**2-6*p**5-7*p**6+8*p**7
    Hpp=2+6*p-30*p**4-42*p**5+56*p**6
    mp=Hp/H+p*Hpp/H-p*(Hp/H)**2
    assert h==p*Hp/H and p*mp==var-2*D
    assert deriv==(mu*q-p)*mp-mu*q/p*var
    return H,h,D,R,var,deriv,(2*D-var)/R
def curve(S,f,p=.65,mu=1.,dt=.0025,n=400):
    m=8*max(1.,mu);u={x:p**x.bit_count()*(1-p)**(8-x.bit_count()) for x in S}
    z=fsum(u.values());u={x:v/z for x,v in u.items()}
    incoming={x:[(x^b,(mu if x&b else 1.)/m) for b in bits if x^b in S]+
               [(x,1-(x.bit_count()+mu*(8-x.bit_count()))/m)] for x in S}
    out=[]
    for j in range(n+1):
        mass=fsum(u.values())
        def avg(k):return fsum(u[x]*f[x][k] for x in S)/mass
        h,D,R=map(avg,range(3));var=fsum(u[x]*f[x][0]**2 for x in S)/mass-h*h
        out.append([j*dt,mass,h,2*D-mu*R-var,D,R,var])
        if j==n:break
        w=exp(-m*dt);v=u;u={x:w*v[x] for x in S}
        for k in range(1,80):
            v={x:fsum(a*v[y] for y,a in incoming[x]) for x in S}
            w*=m*dt/k
            for x in S:u[x]+=w*v[x]
            if k>m*dt and w<1e-21:break
    return out
def run():
    data=[];hist=[];counts=[];stats=[]
    for tag,E in graphs.items():
        assert sorted(Counter(v for pair in E for v in pair).values())==[2]*5+[3]*2
        S={x for x in range(256) if works(E,x)}
        assert S=={x for x in range(256) if gates(tag,x)}
        f={x:features(S,x) for x in S}
        for x,(B,D,R) in f.items():
            for mu in [0,1,3]:
                assert sum((1 if x&b else mu)*(f[x^b][0]-B) for b in bits if x^b in S)==2*D-mu*R
        print(tag,'alive',len(S),'all up',f[255])
        hist.append(groups(S,f))
        for k in range(9):
            V=[v for x,v in f.items() if x.bit_count()==k]
            counts.append([tag,k,len(V),sum(b for b,d,r in V),sum(b*b for b,d,r in V),sum(d for b,d,r in V),sum(r for b,d,r in V)])
        for p in [F(1,2),F(13,20),F(3,4)]:
            for mu in [0,1,F(7,5)]:z=start(S,f,p,mu)
        z=start(S,f,F(13,20),1)
        print('H,h,D,R,V,hprime,mu_crit',z,list(map(float,z)))
        stats.append([tag,*map(str,z)])
        traj=curve(S,f)
        print('first 6',[(round(t,5),round(h,9),round(d,6)) for t,s,h,d,*_ in traj[:6]])
        print('min,max,end',min(row[2] for row in traj),max(row[2] for row in traj),traj[-1])
        for j in [1,3,7,10,20,40]:
            approx=(traj[j+1][2]-traj[j-1][2])/.005
            assert abs(approx-traj[j][3])<.0002,(j,approx,traj[j][3])
        for t,s,h,*_ in curve(S,f,mu=0.,dt=.01,n=50):
            y=.65*exp(-t);H=lambda y:y**2+y**3-y**6-y**7+y**8
            assert abs(s-H(y)/H(.65))<1e-12
        assert all(row[3]<1e-11 for row in curve(S,f,p=.5,dt=.01,n=100))
        data.extend([[tag,*row] for row in traj])
    print('first differing derivative of survival from all up:',next((j,x,y) for j,(x,y) in enumerate(zip(*hist)) if x!=y))
    for fn,labels,rows in [
        ('counts.csv','graph,k,alive,B_sum,B2_sum,D_sum,R_sum',counts),
        ('initial.csv','graph,H,h,E_D,E_R,var_B,h_prime,mu_critical',stats),
        ('curves.csv','graph,t,S,h,h_prime,E_D,E_R,var_B',data)]:
        with (O/fn).open('w',newline='') as f:
            w=csv.writer(f);w.writerow(labels.split(','));w.writerows(rows)
if __name__=='__main__':run()

