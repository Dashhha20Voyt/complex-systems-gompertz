"""Compare independent day-seven fat stores with the published diet-switch outcomes.

Run with openpyxl. The only outcome input is the unchanged cage table from
diet-switch-clock/history.py. The fixed predictor uses no fitted coefficients.
"""
import csv
import hashlib
import math
from pathlib import Path
from statistics import mean

from openpyxl import load_workbook


folder = Path(__file__).resolve().parent
workbook = folder.parents[1] / "work/dataset-choices/Hilsabeck-S2.xlsx"
source = folder.parent / "diet-switch-clock/history_cages.csv"
assert hashlib.sha256(workbook.read_bytes()).hexdigest() == "9b9624a0b192a971599f00d8085cd39bb021d154d3327680b79ffb514bf90624"
# DGRPool release 1.0.0, dgrp_lines.tsv, fields dgrp and bloomington_id.
stocks = {105:28139, 136:28142, 195:28153, 217:28154, 239:28161, 335:25183,
          362:25187, 441:28198, 705:25744, 707:25200, 853:28250}
wb = load_workbook(workbook, read_only=True, data_only=True)
reserves = {}
for diet in ("DR", "AL"):
    entries = iter(wb["Phenotype Data - " + diet].values)
    header = next(entries)
    assert header[0] == "DGRP Strain" and "weight" in header[1].lower() and "TG" in header[2]
    for row in entries:
        stock, weight, density = row[:3]
        if stock in stocks.values() and all(isinstance(v, (float, int)) and v > 0 for v in (weight, density)):
            assert (stock, diet) not in reserves
            reserves[stock, diet] = (weight, density)

with source.open(encoding="utf-8-sig", newline="") as stream:
    cages = list(csv.DictReader(stream))
rows = []
for line, stock in stocks.items():
    if (stock, "AL") not in reserves or (stock, "DR") not in reserves:
        print("No paired TG and weight:", line, stock)
        continue
    c = [x for x in cages if int(x["Genotype"]) == line]
    assert c
    weight_a, density_a = reserves[stock,"AL"]
    weight_d, density_d = reserves[stock,"DR"]
    q = mean(float(x["q"]) for x in c)
    ref = [float(x["q_ref"]) for x in c]
    for marker, ratio in (("TG_per_fly",weight_a*density_a/(weight_d*density_d)),
                          ("TG_per_mass",density_a/density_d)):
        # Delta(H) = exp(-H) - exp(-ratio*H). Its only interior extremum:
        hstar = math.log(ratio)/(ratio-1) if ratio != 1 else 1
        edge = math.exp(-hstar) - math.exp(-ratio*hstar)
        lo, hi = sorted((0., edge))
        forecast = mean(1-(1-x)**ratio for x in ref)
        actual_gap = q-mean(ref)
        rows.append(dict(line=line, stock=stock, marker=marker, n_cages=len(c),
                         age_min=min(float(x["last_dr"]) for x in c), age_max=max(float(x["last_dr"]) for x in c),
                         weight_AL=weight_a, weight_DR=weight_d, TG_per_mg_AL=density_a,TG_per_mg_DR=density_d,
                         hazard_ratio=ratio, low=lo, high=hi, obs_gap=actual_gap,
                         pred_gap=forecast-mean(ref), q_ref=mean(ref), q_switch=q,
                         sign_ok=(ratio-1)*actual_gap>0, inside=lo<=actual_gap<=hi))
with (folder/"per_line.csv").open("w",encoding="utf-8",newline="") as stream:
    writer=csv.DictWriter(stream, fieldnames=rows[0].keys()); writer.writeheader(); writer.writerows(rows)
for marker in ("TG_per_fly","TG_per_mass"):
    group = [r for r in rows if r["marker"]==marker]
    print(marker, "n",len(group), "correct sign",sum(r["sign_ok"] for r in group),
          "inside bounds",sum(r["inside"] for r in group))
    for key in ("obs_gap","pred_gap","low","high"):
        print(key,mean(r[key] for r in group))
    print("MAE, baseline MAE",mean(abs(r["obs_gap"]-r["pred_gap"]) for r in group),
          mean(abs(r["obs_gap"]) for r in group))
    complete_book = workbook.with_name("Hilsabeck-S1.xlsx")
    assert hashlib.sha256(complete_book.read_bytes()).hexdigest() == "d42835290d938ec07a2aebf7c4528fce4fa60575fe4b7fc472fff5771e7cf39d"
    flagged = {row[0] for row in load_workbook(complete_book, read_only=True, data_only=True).worksheets[1].values}
    complete = [r for r in group if r["stock"] not in flagged]
    print("Sensitivity dropping every line with any reported phenotype missing:",
          len(complete), "correct sign", sum(r["sign_ok"] for r in complete),
          "inside bounds", sum(r["inside"] for r in complete))
