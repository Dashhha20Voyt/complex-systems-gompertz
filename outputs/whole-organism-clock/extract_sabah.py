"""Extract the intensive series of the Sabah Biodiversity Experiment."""
import csv
import hashlib
import urllib.request
from pathlib import Path
import openpyxl

ROOT = Path(__file__).resolve().parents[2]
CACHE = ROOT / "work" / "whole-clock-20261216"
CACHE.mkdir(exist_ok=True, parents=True)
FILE = "SBE_compiled_data_2002-2024.xlsx"
source = CACHE / FILE
if not source.exists():
    urllib.request.urlretrieve("https://zenodo.org/records/17567533/files/" + FILE,source)
digest=hashlib.sha256(source.read_bytes()).hexdigest()
if digest != "b774574eb785d6946ec296e421f4b14927e6cd3747172bb8f4038aaeb413540b":
    raise ValueError(f"Unexpected workbook version, SHA256 {digest}")
book = openpyxl.load_workbook(source, read_only=True, data_only=True)
rows = book["SBE_compiled_data"].iter_rows(min_row=11,values_only=True)
header = list(next(rows))
out = CACHE / "intensive.csv"
with out.open("w",encoding="utf-8",newline="") as stream:
    writer=csv.writer(stream)
    writer.writerow(header)
    idx=header.index("data_origin")
    for row in rows:
        if row[idx]=="intensive":
            writer.writerow(row)
book.close()
