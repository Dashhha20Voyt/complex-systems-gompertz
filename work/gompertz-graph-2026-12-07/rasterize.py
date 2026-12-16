import json,pathlib,subprocess,sys
from pypdf import PdfReader
R=pathlib.Path(__file__).resolve().parents[2];O=R/'outputs/gompertz-graph-review-2026-12-07'
pdf=O/'mortality-structure-literature-review.ru.pdf';out=O/'rendered';out.mkdir(exist_ok=True)
exe='C:/Users/Admin/.cache/codex-runtimes/codex-primary-runtime/dependencies/native/poppler/Library/bin/pdftoppm.exe'
subprocess.run([exe,'-r','130','-png',str(pdf),str(out/'page')],check=True,capture_output=True)
texts=[p.extract_text() for p in PdfReader(pdf).pages]
(out/'readback.txt').write_text('\n\n'.join(f'PAGE {i+1}\n{t}' for i,t in enumerate(texts)),encoding='utf-8')
summary=[dict(page=i+1,characters=len(t),start=t[:120].replace('\n',' '),end=t[-160:].replace('\n',' ')) for i,t in enumerate(texts)]
(out/'pagination.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2),encoding='utf-8')
sys.stdout.reconfigure(encoding='utf-8');print(json.dumps(summary,ensure_ascii=False,indent=2))
