import concurrent.futures
import pathlib
import tarfile
import urllib.request
import sys

root = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(root / "deps"))
import zstandard

url = "https://github.com/leanprover/lean4/releases/download/v4.24.0/lean-4.24.0-windows.tar.zst"
with urllib.request.urlopen(url, timeout=30) as response:
    final_url = response.geturl()
    total = int(response.headers["Content-Length"])
parts = root / "lean-parts"
parts.mkdir(exist_ok=True)
block = 4 * 1024 * 1024

def part(i):
    start, end = i * block, min(total, (i + 1) * block) - 1
    dest = parts / str(i)
    if dest.exists() and dest.stat().st_size == end - start + 1:
        return i
    request = urllib.request.Request(final_url, headers={"Range": f"bytes={start}-{end}"})
    with urllib.request.urlopen(request, timeout=90) as response:
        if response.status != 206:
            raise RuntimeError(f"Range request was not honored: {response.status}")
        data = response.read()
    if len(data) != end - start + 1:
        raise RuntimeError("Incomplete range response")
    dest.write_bytes(data)
    return i

count = (total + block - 1) // block
with concurrent.futures.ThreadPoolExecutor(max_workers=16) as pool:
    futures = [pool.submit(part, i) for i in range(count)]
    for n, future in enumerate(concurrent.futures.as_completed(futures), 1):
        future.result()
        if n % 10 == 0:
            print("Lean parts", n, "/", count, flush=True)
dest = root / "lean-fast.tar.zst"
with dest.open("wb") as output:
    for i in range(count):
        output.write((parts / str(i)).read_bytes())
print("Extracting Lean", flush=True)
with dest.open("rb") as source:
    with zstandard.ZstdDecompressor().stream_reader(source) as reader:
        with tarfile.open(fileobj=reader, mode="r|") as archive:
            archive.extractall(root, filter="data")
print("Portable Lean ready", flush=True)
