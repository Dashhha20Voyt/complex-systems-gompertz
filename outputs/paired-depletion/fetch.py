"""Fetch the two archived Centris workbooks and the original Trueba et al. tables."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import hashlib
import requests

RAW = Path(__file__).resolve().parents[2] / "work" / "paired-depletion-20261216"
RAW.mkdir(parents=True, exist_ok=True)


def json_at(url):
    response=requests.get(url,timeout=30)
    response.raise_for_status()
    return response.json()


def download(job):
    name,url,digest_type,digest=job
    response=requests.get(url,timeout=45)
    response.raise_for_status()
    if hashlib.new(digest_type,response.content).hexdigest()!=digest.lower():
        raise ValueError(f"Checksum mismatch: {name}")
    (RAW/name).write_bytes(response.content)


if __name__=="__main__":
    bees=json_at("https://zenodo.org/api/records/8306244")["files"]
    jobs=[(f["key"],f["links"]["self"],*f["checksum"].split(":"))
          for f in bees if "critical_water_content" in f["key"]]
    root="https://entrepot.recherche.data.gouv.fr"
    files=json_at(root+"/api/datasets/:persistentId/?persistentId=doi:10.57745/URI8QC")["data"]["latestVersion"]["files"]
    names={188413:"mort.csv",188414:"nsc.csv",188412:"psi.csv",
           188415:"mort.txt",188419:"nsc.txt",188417:"psi.txt"}
    for member in files:
        f=member["dataFile"]; ident=f["id"]
        if ident in names:
            checksum=f["checksum"]
            url=root+"/api/access/datafile/"+str(ident)
            if names[ident].endswith(".csv"): url+="?format=original"
            jobs.append(("trueba_"+names[ident],url,
                         checksum["type"].replace("-","").lower(),checksum["value"]))
    assert len(jobs)==8
    with ThreadPoolExecutor(max_workers=8) as pool:
        list(pool.map(download,jobs))
