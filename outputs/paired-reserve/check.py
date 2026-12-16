"""Reproduce the two 365-day risks after feline SUB placement (Butty and Labato, Table 3)."""
import csv
from itertools import product
from fractions import Fraction
from pathlib import Path

OUT = Path(__file__).resolve().parent
data_file = OUT/'cats-table3.csv'

def extract_html(source):
    from bs4 import BeautifulSoup
    html = BeautifulSoup(source.read_bytes(),'html.parser')
    table = next(t for t in html.select('article table') if 'Alive on 25 June 2019' in t.get_text(' ',strip=True))
    rows = []
    for row in table.select('tr')[1:]:
        fields = [c.get_text(' ',strip=True) for c in row.select('td')]
        status = {'Y':'censored','N':'death','Lost to follow-up':'unknown'}[fields[3]]
        rows.append((int(fields[0]),float(fields[2]),status,int(fields[4]) if status!='unknown' else ''))
    assert len(rows)==len(set(r[0] for r in rows))==24
    with data_file.open('w',newline='',encoding='utf-8') as f:
        w=csv.writer(f);w.writerow(['cat','age_at_surgery_years','status','days']);w.writerows(rows)

def possible(status,t):
    if status=='death':
        return (0,) if t<=365 else (1,) if t<=730 else (2,)
    if status=='unknown' or t<365:
        return (0,1,2)
    if t<730:
        return (1,2)
    return (2,)

def main():
    with data_file.open(encoding='utf-8') as f:
        data=list(csv.DictReader(f))
    obs=[(r['status'],int(r['days']) if r['days'] else 0) for r in data]
    assert len(obs)==24 and sum(s=='unknown' for s,t in obs)==4
    # Enumerate reachable joint counts for both years, preserving individual histories.
    reachable={(0,0)}
    for s,t in obs:
        reachable={(x+int(k==0),y+int(k==1)) for (x,y),k in product(reachable,possible(s,t))}
    n=len(obs)
    diffs=[Fraction(y,n-x)-Fraction(x,n) for x,y in reachable if x<n]
    exact_obs=[(s,t) for s,t in obs if s!='unknown']
    surv=Fraction(1)
    surv365=Fraction(1)
    for t in sorted(set(t for s,t in exact_obs if s=='death' and t<=730)):
        at_risk=sum(u>=t for _,u in exact_obs)
        deaths=sum(s=='death' and u==t for s,u in exact_obs)
        surv*=1-Fraction(deaths,at_risk)
        if t<=365:
            surv365=surv
    q1,q2=1-surv365,1-surv/surv365
    rows=[('KM_first_year',q1),('KM_second_year',q2),('KM_difference',q2-q1),
          ('all24_first_lo',min(Fraction(x,n) for x,y in reachable)),
          ('all24_first_hi',max(Fraction(x,n) for x,y in reachable)),
          ('all24_second_lo',min(Fraction(y,n-x) for x,y in reachable if x<n)),
          ('all24_second_hi',max(Fraction(y,n-x) for x,y in reachable if x<n)),
          ('all24_difference_lo',min(diffs)),('all24_difference_hi',max(diffs))]
    assert q1==Fraction(1,20) and q2==Fraction(1,14)
    assert min(diffs)==Fraction(1,19)-Fraction(5,24)
    assert max(diffs)==Fraction(11,23)-Fraction(1,24)
    with (OUT/'annual-risks.csv').open('w',newline='',encoding='utf-8') as f:
        w=csv.writer(f);w.writerow(['measure','exact','probability']);w.writerows((k,str(v),float(v)) for k,v in rows)
    print([(k,round(float(v)*100,2)) for k,v in rows])

if __name__=='__main__':
    import sys
    if len(sys.argv)>1:
        extract_html(Path(sys.argv[1]))
    main()
