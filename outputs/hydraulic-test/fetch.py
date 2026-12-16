"""Download the public input versions when available. Stop on a changed hash."""
from pathlib import Path
import hashlib, json, shutil, sys, urllib.request

ROOT = Path(__file__).resolve().parent

HERE=ROOT
TRAIN='AZ UT NV NM CO ID WY'.split()
TEST=['MT']

def main(folder):
    folder.mkdir(exist_ok=True,parents=True)
    for filename,(url,digest) in json.loads((ROOT/'sources.json').read_text()).items():
        path = folder/filename
        if not path.exists():
            temp = path.with_suffix(path.suffix+'.partial')
            with urllib.request.urlopen(url,timeout=180) as stream,temp.open('wb') as out:
                shutil.copyfileobj(stream,out)
            temp.replace(path)
        with path.open('rb') as f:
            actual = hashlib.file_digest(f,'sha256').hexdigest()
        if actual!=digest:
            raise ValueError(f'Updated input {filename}. Expected {digest}, received {actual}.')
        print(filename,'OK',flush=True)

if __name__=='__main__':
    main(Path(sys.argv[1]))

