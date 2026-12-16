"""Independent required blocks. Python 3.10+. Uniformization in s=n*t.
All figures are synthetic. For each n, M=2**n, p=1/2, delta=1.
The computation uses only the n live states of a single block.
"""
import math as m,csv
from pathlib import Path
out=Path(__file__).resolve().parent
def run(n,mu):
    M=2**n
    u=[0.]+[m.comb(n,k)/(M-1) for k in range(1,n+1)]
    ds=.01
    rate=max(1.,mu)
    for j in range(201):
        s=j*ds
        h=M*u[1]/(n*m.fsum(u))
        lim=m.exp((1-mu)*s)
        if not mu:
            p=.5*m.exp(-s/n)
            assert m.isclose(h,M*p*(1-p)**(n-1)/(1-(1-p)**n),rel_tol=1e-11)
        yield n,mu,s,h,lim,h/lim-1
        if j==200:break
        v=u
        w=m.exp(-rate*ds)
        u=[x*w for x in v]
        for l in range(1,19):
            v=[0.]+[(1-(k+mu*(n-k))/(n*rate))*v[k]
                +(mu*(n-k+1)*v[k-1]+((k+1)*v[k+1] if k<n else 0))/(n*rate)
                for k in range(1,n+1)]
            w*=rate*ds/l
            for k in range(1,n+1):u[k]+=w*v[k]
def main():
    with (out/'blocks.csv').open('w',newline='') as f:
        wr=csv.writer(f)
        wr.writerow(['n','mu','s','h_scaled','limit','relative_error'])
        for mu in [0,.5,1,1.5]:
            prev=float('inf')
            for n in [4,12,48,128]:
                rows=list(run(n,mu))
                err=max(abs(x[-1]) for x in rows)
                assert err<prev
                if mu==1:assert all(a[3]>=b[3]-1.e-12 for a,b in zip(rows,rows[1:]))
                print(mu,n,round(100*err,4),rows[-1][3])
                prev=err
                wr.writerows(rows)
if __name__=='__main__':main()
