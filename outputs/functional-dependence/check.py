"""Reproduce the contrasts from Zhao et al. Supplementary Data 1 and Yi et al. Table 1."""
import csv
import hashlib
import io
import sys
import zipfile
from pathlib import Path
from xml.etree import ElementTree as ET

import numpy as np

OUT = Path(__file__).resolve().parent
ROOT = OUT.parents[1]
BOOK = ROOT / "work/two-assays/ncomms15458-s2.xlsx"
CHECKSUM = "a55336f99e037630ed04b6b2e63c9b3a8c6a5001020c6aef21965cf39bc3410e"
NS = {"s": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
RID = "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id"
SERIES = ("Carbenicillin shift 1", "Carbenicillin shift 2", "UV 1 and UV shift")
# The four unambiguous columns of Table 1. Its last two headers disagree with Methods.
LENGTHS = (2, 4, 6, 8)
OAK = {
    "Q. rubra": (0, 0, 5, 10), "Q. palustris": (0, 0, 7, 7),
    "Q. velutina": (6, 9, 12, 12), "Q. alba": (8, 10, 11, 12),
    "Q. prinus": (5, 8, 10, 11), "Q. macrocarpa": (6, 8, 10, 11),
    "Q. acutissima": (5, 9, 12, 12),
}


def save(name, records):
    with (OUT / name).open("w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, fieldnames=records[0])
        writer.writeheader()
        writer.writerows(records)


def read_series(path):
    source = path.read_bytes()
    if hashlib.sha256(source).hexdigest() != CHECKSUM:
        raise ValueError("Unexpected workbook version")
    with zipfile.ZipFile(io.BytesIO(source)) as z:
        shared = ["".join(t.text or "" for t in s.iterfind(".//s:t", NS))
                  for s in ET.fromstring(z.read("xl/sharedStrings.xml"))]
        rel = {r.get("Id"): r.get("Target") for r in ET.fromstring(z.read("xl/_rels/workbook.xml.rels"))}
        sheets = {s.get("name"): rel[s.get(RID)] for s in
                  ET.fromstring(z.read("xl/workbook.xml")).findall(".//s:sheet", NS)}
        for name in SERIES:
            doc = ET.fromstring(z.read("xl/" + sheets[name]))
            cells = {}
            for c in doc.findall(".//s:sheetData/s:row/s:c", NS):
                val = c.findtext("s:v", "", NS)
                if val:
                    cells[c.get("r")] = shared[int(val)] if c.get("t") == "s" else val
            groups = {}
            for group, cols in {"early": ("E","F","G"), "late": ("U","V","W"),
                                "protected": ("AC","AD","AE"), "standard": ("A","B","C")}.items():
                age, count, reason = cols
                label = cells[count+"9"]
                expected = {"early": ["Day 1 shift"], "late": ["Day 11 shift"],
                            "protected": ["Carbenicillin", "UV"], "standard": ["Control"]}
                assert label in expected[group], (name, label)
                records = []
                last = max(int(r.get("r")) for r in doc.findall(".//s:sheetData/s:row", NS))
                for row in range(26, last+1):
                    key = str(row)
                    n = int(cells.get(count+key, "0"))
                    if n:
                        day = int(cells[age+key])
                        died = not cells.get(reason+key, "").strip()
                        records.extend([(day, died)] * n)
                assert len(records) == int(cells[count+"24"])
                groups[group] = np.asarray(records, dtype=int)
            yield name, groups


def interval(records, start, span, rng, reps):
    # One row per worm, one terminal observation. The same animal weights are
    # reused for overlapping windows of the protected group.
    days, death = records.T
    calendar = np.arange(1, days.max()+1)
    codes = (days-1)*2 + death
    counts = np.bincount(codes, minlength=2*len(calendar))
    weights = rng.multinomial(len(records), counts/len(records), size=reps)
    counts = np.vstack([counts, weights]).reshape(reps+1, len(calendar), 2)
    at_risk = counts.sum(axis=2)[:, ::-1].cumsum(axis=1)[:, ::-1]
    answer = {}
    for day in start:
        ix = (calendar >= day) & (calendar < day+span)
        n = at_risk[:, day-1]
        deaths = counts[:, ix, 1]
        denominators = at_risk[:, ix]
        hazard = np.divide(deaths, denominators, out=np.zeros(deaths.shape), where=denominators>0)
        risk = 1 - np.prod(1-hazard, axis=1)
        lost = counts[:, ix, 0].sum(axis=1)
        total_dead = deaths.sum(axis=1)
        assert n[0] >= total_dead[0]+lost[0] and calendar[-1] >= day+span-1
        risk[(denominators[:,-1] == 0) & (risk < 1-1e-12)] = np.nan
        assert np.isfinite(risk[0])
        answer[day] = (risk, dict(n=int(n[0]), dead=int(total_dead[0]), cens=int(lost[0]),
                                  km=risk[0], lower=total_dead[0]/n[0],
                                  upper=(total_dead[0]+lost[0])/n[0]))
    return answer


def main(path):
    rng = np.random.default_rng(14011)
    summary, groups_out, endpoints = [], [], []
    for series, arms in read_series(path):
        windows = {arm: interval(records, [1,11] if arm in ("protected","standard") else
                                 [1 if arm=="early" else 11], 14, rng, 6000)
                   for arm, records in arms.items()}
        for arm, by_day in windows.items():
            groups_out.extend(dict(series=series, arm=arm, day=day, **v[1]) for day,v in by_day.items())
        excess = []
        bounds = []
        for arm, day in [("early",1),("late",11)]:
            exposed, e = windows[arm][day]
            baseline, b = windows["protected"][day]
            excess.append(exposed-baseline)
            bounds.append((e["lower"]-b["upper"], e["upper"]-b["lower"]))
        contrast = excess[0] - excess[1]
        resamples = contrast[1:][np.isfinite(contrast[1:])]
        lo, hi = np.quantile(resamples, [0.025,0.975])
        summary.append(dict(series=series, excess_day1=excess[0][0], excess_day11=excess[1][0],
                            early_minus_late=contrast[0], bootstrap_lo95=lo, bootstrap_hi95=hi,
                            censor_outer_lo=bounds[0][0]-bounds[1][1],
                            censor_outer_hi=bounds[0][1]-bounds[1][0],
                            standard_age_difference=windows["standard"][11][0][0]-windows["standard"][1][0][0],
                            bootstrap_valid=len(resamples)))
        # Secondary contrast: cumulative risk by one attained age (exposure durations differ).
        common = {arm: interval(arms[arm], [1], 21, rng, 0)[1][1] for arm in ("early","late")}
        endpoints.append(dict(series=series, by_day21_early=common["early"]["km"],
                              by_day21_late=common["late"]["km"],
                              early_minus_late=common["early"]["km"]-common["late"]["km"]))
    save("worm_windows.csv", groups_out)
    save("worm_contrasts.csv", summary)
    save("worm_day21.csv", endpoints)
    save("oak.csv", [dict(species=species, shoot_cm=cm, alive=count, examined=12, dead=12-count)
                     for species, counts in OAK.items() for cm, count in zip(LENGTHS,counts)])
    # Doñana: 25 plants per acorn treatment per age (Pelaez Beato et al., §2.2, §3.2).
    field = []
    for age, attached, removed, boar_fraction in [(1,12,16,.40),(2,20,20,.18)]:
        mortality = 1-(attached+removed)/50
        field.append(dict(age_years=age, n=50, alive_acorn=attached, alive_removed=removed,
                          spring_risk=mortality, reported_boar_fraction=boar_fraction,
                          spring_residual=mortality-boar_fraction, late_summer_risk=1.0))
    save("field_oak.csv", field)
    for r in summary:
        print(r["series"], *[round(100*float(v),1) for k,v in r.items() if k not in ("series","bootstrap_valid")], r["bootstrap_valid"])
    print("Oak surviving at 2, 4, 6, 8 cm:", np.array(list(OAK.values())).sum(axis=0))


if __name__ == "__main__":
    main(Path(sys.argv[1]) if len(sys.argv)>1 else BOOK)
