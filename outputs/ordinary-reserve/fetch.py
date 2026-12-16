from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import hashlib
import requests

RAW=Path(__file__).resolve().parents[2]/"work"/"ordinary-reserve-20261216"
RAW.mkdir(parents=True,exist_ok=True)
FOREST=[
    ("forest.csv","p30/hf308/hf308-01-nsc.csv","60fda3bca4ef9907da5ac75d0e2ac7c4fd5423ed73b373545f9138ab299c2ef2"),
    ("stems.csv","p17/hf176/hf176-01-TNC.csv","47d24716eaecdc360d5a9419109ee314fbf3c8fc97cab0ac414b11efa8bd0191"),
    ("census.csv","p45/hf453/hf453-01-tree-census-2021-2024.csv","0b5fd6072fc5a5b5a315dca4609e3023a85430e5e24a96a2cfa3307a0d431e74"),
    ("inventory.csv","p21/hf213/hf213-01-hf-inventory.csv","332483ddd9919774165bb3c88d818f6a53cebc107ec12548e7d4f69a5b0e0d16")]
RECORDS={11480729:["energeticcostsdata_20240514.csv","survivaldata.csv"],
         8357409:["nutritiondata.csv"],
         7986791:["nutritiondata_lasharr2023.csv","movementdata_lasharr2023.csv"],
         14218251:["data_Survival.rds","demographic.rds","data_Survival_Monthly.rds"]}

def fetch(item):
    dest,url,algo,expected=item
    path=RAW/dest
    if path.exists() and hashlib.new(algo,path.read_bytes()).hexdigest()==expected:return
    r=requests.get(url,timeout=60);r.raise_for_status()
    if hashlib.new(algo,r.content).hexdigest()!=expected:raise ValueError(dest)
    path.write_bytes(r.content)

if __name__=="__main__":
    jobs=[(n,"https://harvardforest.fas.harvard.edu/data/"+path,"sha256",h) for n,path,h in FOREST]
    for rec,names in RECORDS.items():
        response=requests.get(f"https://zenodo.org/api/records/{rec}",timeout=30)
        response.raise_for_status()
        members={x["key"]:x for x in response.json()["files"]}
        for name in names:
            f=members[name];dest=f"{rec}_{name}" if name!="movementdata_lasharr2023.csv" else "7986791_gps.csv"
            jobs.append((dest,f["links"]["self"],*f["checksum"].split(":")))
    with ThreadPoolExecutor(max_workers=6) as pool:list(pool.map(fetch,jobs))
