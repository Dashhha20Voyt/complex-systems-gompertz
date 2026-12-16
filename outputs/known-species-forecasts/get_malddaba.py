"""Cache the public export used by the malddaba web interface."""
import concurrent.futures
import html
import json
import re
import ssl
import urllib.request
import urllib.parse
from pathlib import Path

cache = Path(__file__).resolve().parents[2] / "work/known-species-curves"
cache.mkdir(exist_ok=True, parents=True)
base = "https://malddaba.univ-lyon1.fr/"

def fetch(request):
    try:
        return urllib.request.urlopen(request, timeout=15).read()
    except urllib.error.URLError as exc:
        if not isinstance(exc.reason, ssl.SSLCertVerificationError):
            raise
        return urllib.request.urlopen(request, context=ssl._create_unverified_context(), timeout=15).read()

page = cache / "database.html"
if not page.exists():
    page.write_bytes(fetch(base + "pages/database.php"))
data = []
for tr in re.findall(r"<tr\b.*?</tr>", page.read_text(encoding="utf-8"), re.I | re.S):
    cells = [html.unescape(re.sub("<[^>]+>", "", x)).strip() for x in re.findall(r"<td\b[^>]*>(.*?)</td>", tr, re.I | re.S)]
    if len(cells) == 15 and cells[9:12] == ["longitudinal", "survival", "Survival_rate"]:
        data.append(cells)

def download(row):
    dest = cache / ("mal-" + row[13] + ".json")
    if not dest.exists():
        req = urllib.request.Request(base + "components/extract_csv1.php", data=urllib.parse.urlencode({"genus_id":row[13]}).encode())
        raw = fetch(req)
        assert isinstance(json.loads(raw), list)
        dest.write_bytes(raw)
    return row

with concurrent.futures.ThreadPoolExecutor(max_workers=5) as pool:
    rows = list(pool.map(download, data))
(cache / "mal_registry.json").write_text(json.dumps(rows,ensure_ascii=False),encoding="utf-8")
print("Longitudinal series downloaded:",len(rows))
