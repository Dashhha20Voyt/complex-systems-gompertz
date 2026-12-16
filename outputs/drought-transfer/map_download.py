"""Reassemble the official WOKAM archive from checked HTTP byte ranges."""
import concurrent.futures
import sys
import zipfile
from pathlib import Path
from fetch import byte_range
url='https://download.bgr.de/bgr/grundwasser/whymap/shp/WHYMAP_WOKAM_v1.zip'
size=21074937
cache=Path(sys.argv[1])
def piece(start):
    p=cache/f'wokam-{start}.bin'
    if not p.exists():p.write_bytes(byte_range(url,start,min(800000,size-start)))
    return p.read_bytes()
with concurrent.futures.ThreadPoolExecutor(8) as ex:
    data=b''.join(ex.map(piece,range(0,size,800000)))
assert len(data)==size
p=cache/'karst.zip'
p.write_bytes(data)
with zipfile.ZipFile(p) as z: assert z.testzip() is None
