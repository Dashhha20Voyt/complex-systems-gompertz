"""Download public FIA archives. Existing local files are checked and reused."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import hashlib, json, os, shutil, sys, urllib.request, zipfile

HERE = Path(__file__).resolve().parent
TRAIN = 'AZ UT NV NM CO ID WY'.split()
TEST = 'MT SD NE ND OR WA'.split()
BASE = 'https://apps.fs.usda.gov/fia/datamart/CSV/'

def download(item):
    path, remote = item
    if not path.exists():
        temp = path.with_suffix('.partial')
        with urllib.request.urlopen(BASE + remote, timeout=100) as stream, temp.open('wb') as out:
            shutil.copyfileobj(stream, out)
        if path.suffix == '.zip' and not zipfile.is_zipfile(temp):
            raise ValueError(remote)
        os.replace(temp, path)
    with path.open('rb') as stream:
        digest = hashlib.file_digest(stream, 'sha256').hexdigest()
    print(remote, path.stat().st_size, flush=True)
    return path.name, [BASE + remote, digest]

if __name__ == '__main__':
    folder = Path(sys.argv[1])
    folder.mkdir(exist_ok=True, parents=True)
    files = [s + '_' + t + '.zip' for s in TRAIN + TEST for t in ('PLOT','TREE')]
    jobs = [(folder / f, f) for f in files] + [(folder / 'species13.csv','REF_SPECIES.csv')]
    with ThreadPoolExecutor(4) as pool:
        manifest = dict(pool.map(download, jobs))
    (HERE / 'downloads.json').write_text(json.dumps(manifest, indent=2))

