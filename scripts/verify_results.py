"""Reproduce the headline exhibits from the checked-in project tables. Python 3.10+."""
from pathlib import Path
from itertools import product, combinations
import csv, json, math, sys

ROOT=Path(__file__).resolve().parents[1]
DATA=ROOT/'outputs'
def rows(rel):
    with (DATA/rel).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def one(rel,**keys):
    records=[r for r in rows(rel) if all(r.get(k)==v for k,v in keys.items())]
    if len(records)!=1:raise ValueError((rel,keys,len(records)))
    return records[0]
def close(label,actual,expected,tol=.000001):
    if abs(float(actual)-expected)>tol:raise ValueError((label,actual,expected))
    print(f'{label:41s} {float(actual):.6f}')

def simulate(repair,priority):
    """Uniformization of the transient 27-state generator, over a horizon of eight."""
    states=list(product(range(1,4),repeat=3))
    index={s:i for i,s in enumerate(states)}
    nu=2.5
    P=[[0.0]*len(states) for s in states]
    for i,s in enumerate(states):
        broken=[j for j in range(3) if s[j]<3]
        chosen=[j for j in broken if s[j]==min(s)] if priority else broken
        out=0
        for j,val in enumerate(s):
            loss=.16*val;out+=loss
            if val>1:
                v=list(s);v[j]-=1;P[i][index[tuple(v)]]+=loss/nu
            if j in chosen:
                r=repair/len(chosen);v=list(s);v[j]+=1;P[i][index[tuple(v)]]+=r/nu;out+=r
        P[i][i]+=1-out/nu
        assert min(P[i])>=0
    w=math.exp(-nu*8);u=[0.0]*27;u[-1]=1;survival=w
    for k in range(1,110):
        u=[sum(u[i]*P[i][j] for i in range(27)) for j in range(27)]
        w*=8*nu/k;survival+=w*sum(u)
    return survival
def main():
    for (r,pr),exact in zip([(0,False),(.8,False),(.8,True)],[.2426,.5649,.6106]):
        v=simulate(r,pr);close('Network survival at 8 '+str((r,pr)),v,exact,.00006)
    close('Network analytical baseline',simulate(0,False),(1-(1-math.exp(-.16*8))**3)**3,1e-12)
    for odd,p in [(0,0),(1,.25)]:
        worlds=[w for w in product((0,1),repeat=3) if sum(w)%2==odd]
        for j in range(3):assert sum(w[j] for w in worlds)==2
        for j,k in combinations(range(3),2):assert sum(w[j]*w[k] for w in worlds)==1
        close('Probability of all three failures',sum(all(w) for w in worlds)/4,p)
    for group,clock,env in [('tree',.273353,.110740),('primate',.142845,.112133)]:
        r=one('whole-organism-clock/summary.csv',series=group)
        close(group+' mean absolute error',r['clock'],clock);close(group+' donor error',r['environment'],env)
    for diet,rate,surv in [('20',.226987,.286247),('40',.496089,.424700)]:
        close('Mouse relative FI slope '+diet,one('drido-frailty-clock/physiological_rates.csv',diet=diet)['c_all_fi'],rate)
        close('Mouse 900d survival '+diet,one('drido-frailty-clock/curves.csv',diet=diet,day='900')['observed'],surv)
    cases=[('ordinary-reserve/common_age_6_5.csv',dict(site='Jackson',offset='17',snow_group='all',years='2.0'),'pred','obs',.675349,.422019),
        ('diet-switch-clock/horizons.csv',dict(days='2'),'clock','observed',.153265,.481274),
        ('yeast-two-paths/forecast.csv',dict(setting='main',genotype='fob1D',divisions='20'),'forecast','observed',.155862,.833333),
        ('weight-aging/followup_external120.csv',dict(strain='AKRJ_F',landmark='300',horizon='60'),'predicted','observed',.102208,.555556)]
    for path,which,k,l,a,b in cases:
        r=one(path,**which);close(path.split('/')[0]+' forecast',r[k],a);close(path.split('/')[0]+' observed',r[l],b)
    g=one('early-site-transfer/year_decomposition.csv',species='Geum rivale',site='D',year='1993')
    close('Water avens: total change',float(g['stage_component'])+float(g['period_component']),float(g['observed']))
    for key,n in [('positive',11),('includes_zero',3),('negative',1)]:
        close('Anatomy: '+key,one('bernard/sensitivity.csv',subset='same_codes')[key],n)
    print('All headline checks passed. Probabilities are fractions.')
if __name__=='__main__':main()
