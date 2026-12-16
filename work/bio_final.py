from pathlib import Path
import hashlib,json,subprocess,sys,zipfile
d=Path('outputs/biological-basis')
for f,a,b in [('biology-tab.html','У них есть три способа изменить эту долю.','Эта доля меняется по трём причинам.'),('biology-tab.html','Рост помогает, когда новые части функционально исправнее прежних.','Рост уменьшает долю повреждений, когда новые части в среднем исправнее прежних.'),('basis.md','в первом приближении при $R$ около устойчивого $R_0$',r'в первом приближении при $(a,x,R)\to(0,0,R_0)$ около устойчивого запаса $R_0$'),('basis.md','Тройка индикаторов равна $1$ соответственно при','Три индикатора принимают значение $1$ соответственно при'),('README.md','units — процентные пункты для всех разностей.','Все разности выражены в процентных пунктах.')]:
 p=d/f;p.write_text(p.read_text(encoding='utf8').replace(a,b),encoding='utf8')
m=json.loads((d/'input_hashes.json').read_text());m['external.csv']=hashlib.sha256(Path('work/data32/external.csv').read_bytes()).hexdigest()
(d/'used_hashes.json').write_text(json.dumps(m,indent=2))
subprocess.run([sys.executable,'-X','utf8',str(d/'make_report.py')],check=True)
l=d.parent/'mathematical-lectures'
files=[f for p in (d,d/'upstream') for f in p.iterdir() if f.is_file() and f.suffix!='.zip']+[l/'lectures.html',l/'aging-interactive.html']
with zipfile.ZipFile(d/'biology.zip','w',zipfile.ZIP_DEFLATED) as z:
 for f in files:z.write(f,f.relative_to(d.parent))
with zipfile.ZipFile(d/'biology.zip') as z:assert z.testzip() is None
print(len(files),[(x.name,x.stat().st_size) for x in [d/'biology.zip',d/'basis.html',l/'aging-interactive.html']])
