import importlib.util,pathlib,sys,json
sys.stdout.reconfigure(encoding='utf-8')
R=pathlib.Path(__file__).resolve().parents[2]
script=pathlib.Path('C:/Users/Admin/.codex/plugins/cache/openai-primary-runtime/documents/26.1119.11507/skills/documents/render_docx.py')
s=importlib.util.spec_from_file_location('packaged_docx_renderer',script);m=importlib.util.module_from_spec(s);s.loader.exec_module(m)
out=R/'tmp/gomp-short-2026-12-02';pdf=out/'gompertz-technical-report.ru.pdf'
m.convert_to_pdf=lambda *a,**k:(str(pdf),'Microsoft Word read-only ExportAsFixedFormat')
pages=m.rasterize(str(R/'outputs/gompertz-technical-report-2026-12-02/gompertz-technical-report.ru.docx'),str(out),140,False,False)
from pypdf import PdfReader
reader=PdfReader(pdf);texts=[p.extract_text() for p in reader.pages]
(out/'readback.txt').write_text('\n\n'.join(f'PAGE {i+1}\n{t}' for i,t in enumerate(texts)),encoding='utf-8')
print('Rendered pages',len(pages))
print(json.dumps([{'page':i+1,'characters':len(t),'start':t[:100].replace('\n',' '),'end':t[-100:].replace('\n',' ')} for i,t in enumerate(texts)],ensure_ascii=False,indent=2))
