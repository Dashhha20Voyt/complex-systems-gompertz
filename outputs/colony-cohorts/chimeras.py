"""Reproduce the geometry and timing contrast, Rinkevich et al., PNAS 1992,
Table 2 on page 3550, including its footnote and Results on pages 3548-3549.
Rows are source transcriptions; no individual times inferred between visits.
"""
import csv
from pathlib import Path

out=Path(__file__).resolve().parent
# pair, ages at fusion in weeks, early parent, control death week, late control
# lower bound, early/late control counts, observed week of first death, repeats, separations
rows=[
    ("1+2",40,16,1,4.5,16.5,4,5,4.5,5,0),
    ("3+4",36,16,4,17.5,26,3,3,17.5,4,2),
    ("5+6",10,36,6,5,13,4,4,5,4,0),
    ("7+8",12,28,8,3,11,2,2,3,2,0),
]
records=[]
for pair,age1,age2,early,t1,late,n1,n2,ob,n,split in rows:
    g1=int(pair.split("+")[0])
    assert late>t1 and ob==t1
    records.append(dict(pair=pair,age_left_weeks=age1,age_right_weeks=age2,earlier_parent=early,
        older_died_first=int((age1>age2)==(early==g1)),control_first_death_w=t1,
        other_control_survived_beyond_w=late,n_early_controls=n1,n_late_controls=n2,
        time_first_death_in_pair_w=ob,connected_both_died=n-split,
        disconnected_one_survived=split,initiated_pairs=n))
with (out/"chimeras.csv").open("w",newline="") as f:
    w=csv.DictWriter(f,fieldnames=records[0]);w.writeheader();w.writerows(records)
assert sum(v["initiated_pairs"] for v in records)==15
assert sum(v["connected_both_died"] for v in records)==13
assert sum(v["disconnected_one_survived"] for v in records)==2
assert sum(v["older_died_first"] for v in records)==3
print("4 genetic pairs, 15 fusions, 13 still connected; 2 prior separations; 3/4 older parent failed first.")
