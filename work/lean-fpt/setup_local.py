import concurrent.futures
import pathlib
import sys
import tarfile
import urllib.request

root = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(root / "deps"))
import zstandard

items = [
    ("https://github.com/leanprover/lean4/releases/download/v4.24.0/lean-4.24.0-windows.tar.zst",
     root / "lean.tar.zst"),
    ("https://codeload.github.com/leanprover-community/mathlib4/tar.gz/refs/tags/v4.24.0",
     root / "mathlib.tar.gz"),
]

def download(item):
    url, dest = item
    if dest.exists():
        print("Already downloaded:", dest.name, flush=True)
        return
    print("Downloading:", dest.name, flush=True)
    with urllib.request.urlopen(url, timeout=60) as response, dest.open("wb") as out:
        size = 0
        last = 0
        while block := response.read(4 * 1024 * 1024):
            out.write(block)
            size += len(block)
            if size - last > 50 * 1024 * 1024:
                print(dest.name, size // 1024 // 1024, "MiB", flush=True)
                last = size
    print("Download finished:", dest.name, size, flush=True)

with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
    list(pool.map(download, items))
print("Extracting Lean", flush=True)
with (root / "lean.tar.zst").open("rb") as source:
    with zstandard.ZstdDecompressor().stream_reader(source) as reader:
        with tarfile.open(fileobj=reader, mode="r|") as archive:
            archive.extractall(root, filter="data")
print("Extracting mathlib", flush=True)
with tarfile.open(root / "mathlib.tar.gz") as archive:
    archive.extractall(root, filter="data")
print("Local sources and compiler ready", flush=True)
