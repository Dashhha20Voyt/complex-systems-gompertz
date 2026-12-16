"""Retrieve versioned author files and verify their published MD5."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import hashlib
import sys
import requests

OUT=Path(__file__).resolve().parent
FILES=[
    ("10821572","all_data_long_R3.csv","e72747c7c27429639347e4498641bebe"),
    ("10821572","alltraits_summary_R3.csv","89d85a90929b5f11f6df4832a2c70f4e"),
    ("19732616","Thermal_repair_ALLDATA.xlsx","c06b204a49de005e4d6f43d993ad5bec"),
]

def fetch(entry):
    record,name,md5=entry
    path=OUT/"raw"/name
    path.parent.mkdir(exist_ok=True)
    if path.exists() and hashlib.md5(path.read_bytes()).hexdigest()==md5:
        return
    for base in [f"https://zenodo.org/records/{record}/files/{name}",
                 f"https://zenodo.org/records/{record}/files/{name}?download=1",
                 f"https://zenodo.org/api/records/{record}/files/{name}/content"]:
        try:
            response=requests.get(base,timeout=30)
            response.raise_for_status()
            assert hashlib.md5(response.content).hexdigest()==md5
            path.write_bytes(response.content)
            return
        except (requests.RequestException,AssertionError) as err:
            print(name,str(err),file=sys.stderr)
    raise IOError(name)

if __name__=="__main__":
    with ThreadPoolExecutor(max_workers=6) as pool:
        list(pool.map(fetch,FILES))
