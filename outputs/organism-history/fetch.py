"""Recreate just the required input files from the public study archives."""
from pathlib import Path
from io import BytesIO
from zipfile import ZipFile
from hashlib import md5, sha256
import requests

root = Path(__file__).resolve().parent / "inputs"
root.mkdir(exist_ok=True)
def download(urls):
    for url in urls:
        try:
            response = requests.get(url, timeout=(15, 45))
            response.raise_for_status()
            return response.content
        except requests.RequestException as error:
            last_error = error
    raise last_error


buf = download(["https://ndownloader.figshare.com/files/55071098",
                "https://figshare.com/ndownloader/files/55071098"])
assert md5(buf).hexdigest() == "b6e3750b3bca47c428703a444e01a2d8"
with ZipFile(BytesIO(buf)) as archive:
    for member in archive.namelist():
        if member.startswith("Data/") and member.endswith((".rtf", ".csv")):
            (root / Path(member).name).write_bytes(archive.read(member))
buf = download(["https://datadryad.org/api/v2/versions/7041/download"])
with ZipFile(BytesIO(buf)) as archive:
    member = "Size and Physiology Data.csv"
    buf = archive.read(member)
    assert sha256(buf).hexdigest() == "f8977918dd0587e527b23f55a113845574908ebceb62188d0ccaed081fcc13fa"
    (root / ("Quarles_" + member)).write_bytes(buf)
    member = "README_for_Size and Physiology Data.rtf"
    (root / ("Quarles_" + member)).write_bytes(archive.read(member))
