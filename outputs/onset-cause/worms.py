"""Digitize the 29 vector trajectories in Zhao et al., Fig. 1e. No imputed deaths."""
from pathlib import Path
import sys
import csv
from statistics import median
import pdfplumber

file,out=map(Path,sys.argv[1:3])
with pdfplumber.open(file) as art:
    page=art.pages[2]
    paths=[a for a in page.curves if 173<a['x0']<296 and 308<=a['top']<=389 and a['bottom']<391]
    assert len(paths)==29
    observations=[]
    counts=[]
    for i,c in enumerate(paths):
        red=c['stroking_color'][0]>.9
        pts=[(round(4+(x-176.792)*32/(291.45-176.792)), (386.716-y)*4000/(386.716-310.374)) for cmd,(x,y) in c['path']]
        assert all(a[0]<b[0] for a,b in zip(pts,pts[1:]))
        for day,area in pts:
            observations.append(dict(trace=i+1,day=day,area_um2=round(area,1),necropsy='P' if red else 'p'))
        for cut in [1800,2000,2200]:
            if pts[0][1]>cut:
                status='prevalent'
                positive=None
            else:
                positive=next((k for k in range(1,len(pts)) if pts[k][1]>cut),None)
                status='crossed' if positive is not None else 'absent'
            counts.append(dict(trace=i+1,cut=cut,status=status,necropsy='P' if red else 'p',
                last_negative=pts[positive-1][0] if positive else '',first_above=pts[positive][0] if positive else '',
                final_image=pts[-1][0],days_to_final_image=pts[-1][0]-pts[positive][0] if positive else '',
                later_below=any(v<=cut for _,v in pts[positive+1:]) if positive else ''))
for name,rows in [('worm_trajectories',observations),('worm_crossings',counts)]:
    with (out/(name+'.csv')).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
for cut in [1800,2000,2200]:
    sub=[r for r in counts if r['cut']==cut and r['status']=='crossed']
    print(cut,len(sub),sum(r['necropsy']=='P' for r in sub),sum(r['later_below'] for r in sub),
          median([r['days_to_final_image'] for r in sub]),sum(r['status']=='prevalent' for r in counts if r['cut']==cut))
