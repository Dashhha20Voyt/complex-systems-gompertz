"""Matrix-exponential solution used for the network curves. Requires NumPy and SciPy."""
import itertools
import numpy as np
from scipy.linalg import expm
def S(t,B,m,c,p=1):
    return ((1-(1-p*np.exp(-c*t))**m)/(1-(1-p)**m))**B
def net(repair,priority):
    states=list(itertools.product(range(1,4),repeat=3))
    Q=np.zeros((27,27))
    for i,ns in enumerate(states):
        broken=[j for j in range(3) if ns[j]<3]
        chosen=[j for j in broken if ns[j]==min(ns)] if priority else broken
        for j,n in enumerate(ns):
            loss=.16*n
            Q[i,i]-=loss
            if n>1:
                nxt=list(ns);nxt[j]-=1;Q[i,states.index(tuple(nxt))]+=loss
            if j in chosen:
                rate=repair/len(chosen);nxt=list(ns);nxt[j]+=1
                Q[i,states.index(tuple(nxt))]+=rate;Q[i,i]-=rate
    step=expm(Q*.25);u=np.zeros(27);u[-1]=1;out=[]
    for i in range(65):
        out.append([round(i*.25,2),float(u.sum()),float(u@(-Q.sum(axis=1))/u.sum())]);u=u@step
    return out
curves=[net(0,False),net(.8,False),net(.8,True)]
assert max(abs(r[1]-S(r[0],3,3,.16)) for r in curves[0])<1e-12
assert all(0<=r[1]<=1.00000001 for a in curves for r in a)

if __name__=="__main__":
    for label, series in zip(["none","equal","priority"],curves):
        print(label, "survival at model time 8", series[32][1])
