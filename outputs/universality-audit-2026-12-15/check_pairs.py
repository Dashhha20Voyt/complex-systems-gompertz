"""Reproduce the linkage from two public supplementary PDFs. Requires pypdf."""
from pathlib import Path
import csv
import re
import sys
import hashlib
import statistics
from pypdf import PdfReader

out = Path(__file__).resolve().parent
source = Path(sys.argv[1]) if len(sys.argv)>1 else out.parents[1]/"work"/"botryllus-age-audit"
early = source/"41598_2022_18550_MOESM1_ESM.pdf"
late = source/"41598_2023_36923_MOESM2_ESM.pdf"
cohort = {}
for page in PdfReader(early).pages[3:5]:
    for line in page.extract_text().splitlines():
        fields = line.strip().split()
        if len(fields)==9 and re.fullmatch(r"F[AB]\d+",fields[0]):
            assert fields[0] not in cohort
            cohort[fields[0]] = int(fields[1]), int(fields[-1])
assert len(cohort)==46
entries = re.findall(r"(?m)^\s*\d+\s+(F[AB]\d+)\s+(\d+)\s+(\d+)\s*$",
                     PdfReader(late).pages[2].extract_text())
rows = []
for name, left, right in entries:
    first,last = sorted(map(int,[left,right]))
    lifespan,fission = cohort[name]
    assert fission <= first and fission <= lifespan
    rows.append([name,lifespan,fission,int(left),int(right),first,last,last-first,last-lifespan])
assert len(rows)==len(set(row[0] for row in rows))==14
lag=[row[-2] for row in rows]
assert (sum(d==0 for d in lag),sum(d==15 for d in lag),sum(d>15 for d in lag))==(5,2,7)
with (out/"botryllus_pairs.csv").open("w",encoding="utf-8",newline="") as stream:
    writer=csv.writer(stream)
    writer.writerow(["id","lifespan_2022","age_first_fission_2022","ramet1_2023",
        "ramet2_2023","earlier_record_2023","later_record_2023","gap_days_2023","later_minus_lifespan"])
    writer.writerows(rows)
print("Matched IDs",len(rows),"recorded gaps",sorted(lag),"median",statistics.median(lag))
print("Cross-publication absolute difference in end date",min(abs(r[-1]) for r in rows),max(abs(r[-1]) for r in rows))
for f in [early,late]:
    print(f.name,hashlib.sha256(f.read_bytes()).hexdigest())
