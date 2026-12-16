"""Local mathematical checks for proposed additions; not a formal proof."""
import json
import math
from pathlib import Path

def rhs(x, r):
    # s=beta=k=c=mu=q=1, J0=2: critical replenishment.
    return 1+x-r*x, 2+x-r-r*x

x, r, t = 1.0, 2.0, 0.0
checks = []
for stop in (10.0, 100.0, 1000.0, 10000.0):
    while t < stop:
        dt = min(0.05, 0.5/(1+x+r), stop-t)
        a = rhs(x,r)
        b = rhs(x+dt*a[0]/2,r+dt*a[1]/2)
        cc = rhs(x+dt*b[0]/2,r+dt*b[1]/2)
        d = rhs(x+dt*cc[0],r+dt*cc[1])
        x += dt*(a[0]+2*b[0]+2*cc[0]+d[0])/6
        r += dt*(a[1]+2*b[1]+2*cc[1]+d[1])/6
        t += dt
    checks.append(dict(t=t,x=x,R=r,x_over_sqrt_2t=x/math.sqrt(2*t)))

max_violation = 0.0
for m in range(1,9):
    for n in (1,10,10000):
        for bt in (0.0,0.01,0.1,1.0,3.0,8.0):
            D=0.1
            u=n**(-1/m)*D*math.expm1(bt)
            series=sum(u**j/math.factorial(j) for j in range(m))
            ratio=(1-math.exp(-bt))**(m-1)/series
            upper=(m-1)*math.exp(-bt)+u
            max_violation=max(max_violation, - (1-ratio), 1-ratio-upper)

out={'critical_boundary_RK4':checks,
     'finite_n_bound_grid_max_violation':max_violation,
     'status':'Numerical consistency checks only; analytical derivations in novelty-notes.txt; no Lean verification.'}
Path(__file__).with_name('novelty-checks.json').write_text(json.dumps(out,indent=2),encoding='utf-8')
print(json.dumps(out,indent=2))
