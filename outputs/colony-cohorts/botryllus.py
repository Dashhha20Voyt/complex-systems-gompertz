"""Reconstruct calendar-matched bounds using only labelled points of Fig. 3."""
from datetime import date,timedelta
from pathlib import Path
import csv,itertools

OUT=Path(__file__).resolve().parent
# (age in days at a labelled tick, estimated number alive). Counts are rounded
# from a log axis using N printed on each panel; the day ticks are not equidistant.
cohorts={
    "May":(date(1990,5,19),[(0,35),(32,28),(69,21),(103,0)],82),
    "July":(date(1990,7,3),[(0,26),(33,23),(64,22),(99,12),(141,0)],None),
    "October":(date(1990,10,15),[(0,33),(64,27),(107,17),(153,7),(198,7),(233,1),(261,0)],247),
    "January":(date(1991,1,25),[(0,28),(54,23),(96,23),(138,12),(173,0)],None),
}

def bound(name, age, tol):
    _, points, longest=cohorts[name]
    if longest is not None and age>longest:
        return 0,0
    lows,highs=[],[]
    for t,k in points:
        error=tol if t>0 and k>0 else 0
        if t>=age:
            lows.append(max(0,k-error))
        if t<=age:
            highs.append(min(points[0][1],k+error))
    if longest is not None and age<longest:
        lows.append(1)
    return max(lows,default=0),min(highs,default=points[0][1])

def risks(name,t1,t2,tol):
    lo,hi=bound(name,t1,tol)
    l2,h2=bound(name,t2,tol)
    options=[1-j/i for i in range(max(1,lo),hi+1) for j in range(l2,min(h2,i)+1)]
    return (lo,hi,l2,h2,min(options),max(options)) if lo>0 and options else (lo,hi,l2,h2,None,None)

def main():
    rows=[]
    for old,new in zip(list(cohorts)[:-1],list(cohorts)[1:]):
        birth,marks,_=cohorts[new]
        gap=(birth-cohorts[old][0]).days
        for (u,_),(v,_) in zip(marks[1:],marks[2:]):
            for tol in (0,1):
                a=risks(old,u+gap,v+gap,tol); b=risks(new,u,v,tol)
                diff=(a[4]-b[5],a[5]-b[4]) if a[4] is not None and b[4] is not None else (None,None)
                rows.append(dict(older=old,younger=new,start=birth+timedelta(days=u),end=birth+timedelta(days=v),
                                 age_old_start=u+gap,age_old_end=v+gap,age_young_start=u,age_young_end=v,
                                 count_tol=tol, old_start_min=a[0],old_start_max=a[1],old_end_min=a[2],old_end_max=a[3],
                                 old_risk_lo=a[4],old_risk_hi=a[5],young_start_min=b[0],young_start_max=b[1],
                                 young_end_min=b[2],young_end_max=b[3],young_risk_lo=b[4],young_risk_hi=b[5],
                                 diff_lo=diff[0],diff_hi=diff[1]))
    with (OUT/"calendar_bounds.csv").open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
    for r in rows:
        if r["count_tol"]==0 and r["diff_lo"] is not None:
            print(r["start"],r["end"],r["old_start_min"],r["old_start_max"],r["old_end_min"],r["old_end_max"],
                  r["young_start_min"],r["young_end_min"],round(r["diff_lo"],3),round(r["diff_hi"],3))

if __name__=="__main__":
    main()
