"""Cache the six linked, public CDC survey cycles and verify the transport format."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.request import Request, urlopen
import hashlib
import time
import pandas as pd

OUT=Path(__file__).resolve().parent
RAW=OUT.parent.parent/"work/nhanes-age-blood"
CYCLES=dict(zip(range(2005,2017,2),"DEFGHI"))


def sources():
    for year,suffix in CYCLES.items():
        for component in ("DEMO","BMX","WHQ","CBC"):
            name=f"{component}_{suffix}.xpt"
            yield name,f"https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/{year}/DataFiles/{name}"
        name=f"NHANES_{year}_{year+1}_MORT_2019_PUBLIC.dat"
        yield name,"https://ftp.cdc.gov/pub/Health_Statistics/NCHS/datalinkage/linked_mortality/"+name


def get(entry):
    name,url=entry
    path=RAW/name
    if not path.exists():
        for attempt in range(3):
            try:
                loc=url if attempt==0 or not name.endswith(".xpt") else url[:-3]+"XPT"
                with urlopen(Request(loc,headers={"User-Agent":"Research analysis of public NHANES files"}),timeout=45) as res:
                    data=res.read()
                if name.endswith(".xpt"):
                    assert data.startswith(b"HEADER RECORD")
                else:
                    assert data.splitlines()[0][:6].strip().isdigit()
                path.write_bytes(data)
                break
            except Exception:
                if attempt==2:
                    raise
                time.sleep(1)
    return dict(name=name,url=url,sha256=hashlib.sha256(path.read_bytes()).hexdigest())


if __name__=="__main__":
    RAW.mkdir(exist_ok=True,parents=True)
    with ThreadPoolExecutor(max_workers=5) as pool:
        rows=list(pool.map(get,sources()))
    pd.DataFrame(rows).to_csv(OUT/"nhanes_sources.csv",index=False)
    print(len(rows),"files")
