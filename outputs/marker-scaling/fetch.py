"""Download the public, same-assay NHANES panel for 2005–10 and record hashes."""
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from pathlib import Path
import time
from urllib.request import Request,urlopen
import pandas as pd

OUT=Path(__file__).resolve().parent
RAW=OUT.parents[1]/"work"/"nhanes-marker-scaling"

def fetch(item):
    year,suffix,component=item
    name=f"{component}_{suffix}.xpt"
    url=f"https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/{year}/DataFiles/{name}"
    dest=RAW/name
    if not dest.exists():
        for attempt in range(3):
            try:
                with urlopen(Request(url,headers={"User-Agent":"Mozilla/5.0"}),timeout=30) as resp: raw=resp.read()
                assert raw.startswith(b"HEADER RECORD"),(url,raw[:50])
                dest.write_bytes(raw)
                break
            except Exception:
                if attempt==2:raise
                time.sleep(1)
    data=dest.read_bytes()
    assert data.startswith(b"HEADER RECORD")
    return dict(name=name,url=url,bytes=len(data),sha256=sha256(data).hexdigest())

if __name__=="__main__":
    RAW.mkdir(exist_ok=True,parents=True)
    tasks=[(y,s,c) for y,s in zip([2005,2007,2009],"DEF") for c in ("BIOPRO","GHB","BPX","CRP","MCQ","DIQ")]
    with ThreadPoolExecutor(5) as pool: rows=list(pool.map(fetch,tasks))
    pd.DataFrame(rows).to_csv(OUT/"sources.csv",index=False)
