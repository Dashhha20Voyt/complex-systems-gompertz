"""Audit only the design of Drury's data deposit, without using outcomes."""
import hashlib
import io
import json
import re
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path
import numpy as np
import pandas as pd
import requests

OUT = Path(__file__).parent
URL = "https://journals.plos.org/plosone/article/file?type=supplementary&id=10.1371/journal.pone.0174000.s003"
response = requests.get(URL,timeout=30)
response.raise_for_status()
with zipfile.ZipFile(io.BytesIO(response.content)) as archive:
    strings = ["".join(node.itertext()) for node in ET.fromstring(archive.read("xl/sharedStrings.xml"))]
    root = ET.fromstring(archive.read("xl/worksheets/sheet1.xml"))
    records=[]
    for row in root.findall(".//{*}row")[1:]:
        fields={}
        for cell in row.findall("{*}c"):
            col=re.sub(r"\d", "", cell.get("r"))
            if col not in ("A","B","C"):
                continue
            value=cell.findtext("{*}v")
            if value is not None:
                fields[col]=strings[int(value)] if cell.get("t")=="s" else value
        if all(fields.get(k,"").strip() for k in ("A","B","C")):
            records.append(tuple(fields[k].strip() for k in ("A","B","C")))
d=pd.DataFrame(records,columns=["site","genet","tag"])
tags=d[d.tag.str.fullmatch(r"[0-9]+[A-Za-z]*")].drop_duplicates()
core=tags[~tags.genet.isin(["Control1","Control2"])]
table=pd.crosstab(core.site,core.genet)
# One intercept and treatment contrasts for site and genotype. An interaction
# cell with no representatives cannot be estimated from this design alone.
design=pd.get_dummies(core[["site","genet"]],drop_first=True,dtype=float)
A=np.column_stack([np.ones(len(design)),design.to_numpy()])
audit=dict(url=URL,sha256=hashlib.sha256(response.content).hexdigest(),
   three_fields_nonblank=len(d), rows_with_numeric_tag=int(d.tag.str.fullmatch(r"[0-9]+").sum()),
   distinct_coded_keys=len(tags),core_keys=len(core),cells_present=int((table>0).sum().sum()),
   possible_cells=table.size,smallest_nonempty=int(table.where(table>0).stack().min()),
   largest_cell=int(table.max().max()), additive_design_rank=int(np.linalg.matrix_rank(A)),
   additive_columns=A.shape[1],excluded_control_labels=["Control1","Control2"],
   scope="Growth-Mortality sheet, A/B/C only, numeric tags with optional letters. Key count is not total published enrolment or number of known fates.")
table.to_csv(OUT/"coral-design.csv")
(OUT/"coral-design.json").write_text(json.dumps(audit,indent=2),encoding="utf-8")
print(json.dumps(audit))
