import json,pathlib
from pypdf import PdfReader
ROOT=pathlib.Path(__file__).resolve().parents[1]
OUT=ROOT/'work/gompertz-graph-2026-12-07';OUT.mkdir(exist_ok=True)
files=[
 ('keshavarz',pathlib.Path('D:/Загрузки2/maryam-keshavarz-aging-what-it-is-and-how-to-measure.pdf')),
 ('vaupel1994',pathlib.Path('D:/Загрузки2/Vaupel-MAD-74-1994-1-2.pdf')),
 ('reliability',pathlib.Path('D:/Загрузки2/gompertz_reliability_aging.pdf')),
 ('jones',pathlib.Path('D:/Загрузки2/jones2013.pdf'))]
summaries=[]
for name,path in files:
    reader=PdfReader(path)
    pages=[page.extract_text() or '' for page in reader.pages]
    (OUT/(name+'.txt')).write_text('\n\n'.join(f'PAGE {i+1}\n{t}' for i,t in enumerate(pages)),encoding='utf-8')
    (OUT/(name+'.pages.json')).write_text(json.dumps(pages,ensure_ascii=False),encoding='utf-8')
    summaries.append(dict(name=name,path=str(path),pages=len(pages),
        metadata={str(k):str(v) for k,v in (reader.metadata or {}).items()},
        first_page=pages[0][:6000],characters=sum(map(len,pages))))
(OUT/'source-files.json').write_text(json.dumps(summaries,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(summaries,ensure_ascii=True,indent=2))
