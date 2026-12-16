import csv,math as m
from pathlib import Path
def h(t,L):
    u=m.exp(-.1*t);v=m.exp(-.1*L*t)
    return (100/L)*.1*(u*(1-v)+L*v*(1-u))/(1-(1-u)*(1-v))
with Path(__file__).with_name('example_curves.csv').open('w',newline='') as f:
    w=csv.writer(f);w.writerow(['t','L1','L10','L100'])
    for j in range(401):w.writerow([j/100,*[h(j/100,L) for L in (1,10,100)]])
