"""Feasible allocations of the 31 recorded boar deaths in the published Doñana cohort."""
import csv
from pathlib import Path

OUT = Path(__file__).resolve().parent
rows = []
for label, young_min, old_min in [("published_spring_as_counts",20,9),
                                   ("one_fewer_each_spring",19,8),("final_total_only",0,0)]:
    for young_boar in range(32):
        old_boar = 31-young_boar
        if young_boar>=young_min and old_boar>=old_min:
            young_other, old_other = 50-young_boar, 50-old_boar
            rows.append(dict(assumption=label,young_boar=young_boar,old_boar=old_boar,
                             young_other=young_other,old_other=old_other,
                             delta_other=(old_other-young_other)/50,delta_total=0))
with (OUT/"donana.csv").open("w",newline="",encoding="utf-8") as f:
    writer=csv.DictWriter(f,fieldnames=rows[0])
    writer.writeheader()
    writer.writerows(rows)
for label in dict.fromkeys(r["assumption"] for r in rows):
    vals=[r["delta_other"] for r in rows if r["assumption"]==label]
    print(label,min(vals),max(vals))
