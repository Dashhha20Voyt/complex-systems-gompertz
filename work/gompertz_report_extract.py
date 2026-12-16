import hashlib
import json
import pathlib
from pypdf import PdfReader

root = pathlib.Path(__file__).resolve().parents[1]
out = root / 'tmp' / 'pdfs' / 'gompertz-review'
out.mkdir(parents=True, exist_ok=True)
items = []
for name in ['s41598-024-51669-5.pdf', 'file.pdf', '1301.6375v3.pdf']:
    path = pathlib.Path('D:/Загрузки2') / name
    reader = PdfReader(path)
    pages = [p.extract_text(extraction_mode='layout') for p in reader.pages]
    target = out / (path.stem + '.txt')
    target.write_text('\n\n'.join(f'===== PDF PAGE {i+1} =====\n{p}'
                                for i, p in enumerate(pages)), encoding='utf-8')
    item = dict(path=str(path), pages=len(pages), sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
                metadata={str(k):str(v) for k,v in (reader.metadata or {}).items()},
                text_file=str(target))
    items.append(item)
    print(json.dumps(item, ensure_ascii=True))
    print(pages[0][:10500].encode('ascii', errors='backslashreplace').decode())
(out / 'attachments.json').write_text(json.dumps(items, ensure_ascii=False, indent=2), encoding='utf-8')
