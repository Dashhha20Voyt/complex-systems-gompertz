"""Optionally reconstruct the two analysis inputs from the authors' archive."""
from pathlib import Path
import hashlib
import io
import sys
import warnings
import zipfile
from urllib.request import urlopen
import rdata

OUT = Path(__file__).resolve().parent

if __name__ == "__main__":
    data=(Path(sys.argv[1]).read_bytes() if len(sys.argv)>1 else
          urlopen("https://ndownloader.figshare.com/files/49028137",timeout=120).read())
    assert hashlib.md5(data).hexdigest()=="7cca2c8bf8683601e3e10fcf15ca1ab3"
    with zipfile.ZipFile(io.BytesIO(data)) as archive,warnings.catch_warnings():
        warnings.filterwarnings("ignore",message="Missing constructor for R class.*")
        wide=rdata.read_rds(io.BytesIO(archive.read("Data/AllData_20240509.RDS")))
    fields = [k for k in wide if "_Frailty_" in k]
    ids = ["MouseID", "Diet", "Cohort"]
    wide[ids+fields].to_csv(OUT/"items.csv.gz", index=False)
    endpoint=wide[["MouseID","Cohort","Generation","Diet","SurvDays","Died"]].copy()
    endpoint["missing"]=wide.COE.eq("Missing (MSG)")
    endpoint.to_csv(OUT/"endpoint.csv",index=False)
    print(wide.shape, len(fields), len(wide))
