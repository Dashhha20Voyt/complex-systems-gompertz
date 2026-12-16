"""Python 3.10+ standard library. Exact rational checks of all bounds.
Search is separate and not needed. Rounded table entries are intervals, not confidence intervals.
"""
from pathlib import Path
from fractions import Fraction as Q
import csv,math as m,functools
P=Path(__file__).resolve().parent
def read(n):return list(csv.DictReader((P/n).open()))
def write(n,head,rows):
    with (P/n).open('w',newline='') as f:
        w=csv.writer(f);w.writerow(head.split());w.writerows(rows)
def log_bounds(q):
    assert 0<q<1
    s=sum(q**i/i for i in range(1,61))
    return s,s+q**61/(61*(1-q))
def box(z):
    q,w=Q(z['q']),Q(z['rounding_half_width'])
    return log_bounds(q-w)[0],log_bounds(q+w)[1]
scale=10**190
def down(x):return Q((x*scale)//1,scale)
def up(x):return -down(-x)
@functools.lru_cache(None)
def exp_bounds(x):
    if x<0:
        l,h=exp_bounds(-x);return 1/h,1/l
    if not x:return Q(1),Q(1)
    j=0
    while x>Q(1,2):x/=2;j+=1
    a=b=Q(1)
    for k in range(1,121):
        b*=x/k;a+=b
    l,h=down(a),up(a+2*b*x/121)
    for _ in range(j):l,h=down(l*l),up(h*h)
    return l,h
def endpoint(t,k,b):
    v=1/b
    for j in range(1,k+1):v=(t**j-j*v)/b
    return sorted(v*z for z in exp_bounds(t*b))
@functools.lru_cache(None)
def integral(t,k,b):
    if not b:
        v=Q((t+1)**(k+1)-t**(k+1),k+1)
        return v,v
    l,h=endpoint(t,k,b);a,d=endpoint(t+1,k,b)
    return a-h,d-l
def predict(zs,t):
    lo=hi=Q(0)
    for z in zs:
        k=int(z['k']);b=Q(z['beta']);w=Q(z['weight'])
        assert k>=0 and w>0 and (k==0 or b<=0)
        l,h=integral(t,k,b);assert 0<l<=h
        lo+=w*l;hi+=w*h
    assert hi-lo<lo*Q(1,10**18)
    return lo,hi
def certify(v,t,boxes,tol):
    R=int(v['R']);i=int(v['start_index']);d=int(v['stride'])
    c=list(map(Q,v['coefficients'].split()))
    assert R>=1 and len(c)>1
    plus=minus=Q(0)
    for j in range(2*len(c)-1):
        a=t[i+d*j];assert a==t[i]+j*(t[i+d]-t[i])
        weight=sum(x*c[j-k] for k,x in enumerate(c) if 0<=j-k<len(c))/a**(R-1)
        if weight>=0:plus+=weight*boxes[a][1]
        else:minus-=weight*boxes[a][0]
    assert 0<tol*tol*plus<minus
    return R+1,m.sqrt(float(minus/plus))
def main():
    raw=read('observed.csv');extra=read('additional.csv')
    upper=read('upper_witnesses.csv');lower=read('lower_witnesses.csv')
    bounds=[];spread=[];preds=[];scores=[]
    H=lambda z:-m.log1p(-float(z['q']))
    for g in ['men','women','dogs']:
        d={int(z['age']):z for z in raw if z['group']==g}
        e={int(z['age']):z for z in extra if z['group']==g}
        t=sorted(d);assert len(t)==13 and not set(t)&set(e)
        assert len(e)==(3 if g=='dogs' else 58)
        boxes={i:box(d[i]) for i in t}
        x,y,z=(2,6,10) if g=='dogs' else (20,50,80)
        R=boxes[y][1]**2/(boxes[x][0]*boxes[z][0])
        assert z-y==y-x and R<1
        D=2*m.acosh(1/m.sqrt(float(R)))/(y-x)
        spread.append([g,x,y,z,float(R),D])
        print('spread',spread[-1])
        for tol in ['1.01','1.02','1.05','1.1']:
            T=Q(tol)
            neg=[v for v in lower if v['group']==g and v['tolerance']==tol]
            assert len(neg)<=1
            rmin,kmin=certify(neg[0],t,boxes,T) if neg else (1,1.)
            terms=[v for v in upper if v['group']==g and v['tolerance']==tol]
            rmax=max(int(v['k']) for v in terms)+1
            assert rmax>=rmin
            worst=Q(1)
            for i in t:
                l,h=predict(terms,i);a,b=boxes[i]
                # Sufficient for existence of an allowed table value within factor T.
                worst=max(worst,h/b,a/l)
            assert worst<T
            bounds.append([g,tol,rmin,rmax,len(terms),kmin,float(worst)])
            print(bounds[-1])
            err={}
            for i in sorted([*d,*e]):
                v=float(predict(terms,i)[0]);obs=H(d[i] if i in d else e[i])
                part='fit' if i in d else 'between' if i<t[-1] else 'later'
                j=max([j for j in range(len(t)-1) if t[j]<=i])
                a,b=t[j:j+2]
                base=H(d[a])*(H(d[b])/H(d[a]))**((i-a)/(b-a))
                preds.append([g,tol,i,part,obs,v,base])
                if part!='fit':
                    for name,u in [('model',v),('local_log_line',base)]:
                        err.setdefault((part,name),[]).append(abs(m.log(u/obs)))
            for (part,name),v in err.items():
                scores.append([g,tol,part,name,len(v),m.exp(sum(v)/len(v)),m.exp(max(v))])
    write('bounds.csv','group tolerance lower_R upper_R terms rejection_factor feasible_factor',bounds)
    write('spread.csv','group x y z max_ratio minimum_slope_range',spread)
    write('predictions.csv','group tolerance age subset table_H model_H baseline_H',preds)
    write('checks_by_age.csv','group tolerance subset fit n geometric_error_factor max_error_factor',scores)
    anchored=[]
    for z in read('birth.csv'):
        g=z['group']
        fit=[z]+[r for r in raw if r['group']==g]
        for tol in ['1.02','1.05']:
            terms=[r for r in read('birth_witnesses.csv') if r['group']==g and r['tolerance']==tol]
            mx=Q(1)
            for r in fit:
                a,b=box(r);l,h=predict(terms,int(r['age']))
                mx=max(mx,h/b,a/l)
            assert mx<Q(tol)
            old=[r for r in upper if r['group']==g and r['tolerance']==tol]
            last=17 if g=='dogs' else 90
            anchored.append([g,tol,1+max(int(r['k']) for r in terms),float(mx),H(z),
                float(predict(old,0)[0]),float(predict(terms,0)[0]),last,
                float(predict(terms,last)[0]),float(predict(terms,1)[0])])
    write('birth_checks.csv','group tolerance upper_R feasible_factor observed_birth_H original_birth_H anchored_birth_H last_age anchored_last_H anchored_age_one_H',anchored)
if __name__=='__main__':main()

