from pathlib import Path
import subprocess,re,json,shutil
d=Path(__file__).resolve().parent
def read(n):return (d/n).read_text(encoding='utf8')
r=subprocess.run(['pandoc','-f','markdown-smart','-t','html5','--mathml','--wrap=none'],input=read('criterion.md'),capture_output=True,encoding='utf8',check=True)
if r.stderr:print(r.stderr)
s=re.sub('<colgroup>.*?</colgroup>','',r.stdout,flags=re.S).replace('<table>','<div class="tablewrap"><table>').replace('</table>','</table></div>')
heads=re.findall('<h2 id="([^"]+)">(.*?)</h2>',s)
assert len(heads)==9
print('math',s.count('<math'),'fallback',s.count('class="math'))
css=""".tablewrap{overflow-x:auto}#lawPaper table,.lawdoc table{border-collapse:collapse;font-size:.92em;min-width:420px}#lawPaper td,#lawPaper th,.lawdoc td,.lawdoc th{padding:9px;text-align:left;border-bottom:1px solid #b5c5c6}#lawPaper h2,.lawdoc h2{margin-top:2em;padding-top:.45em;border-top:1px solid #bacac7}#lawPaper,.lawdoc{overflow-wrap:anywhere}#lawPaper math,.lawdoc math{font-family:'Cambria Math',math;overflow-wrap:normal}#lawPaper math[display=block],.lawdoc math[display=block]{display:block math;overflow-x:auto;padding:.6em 0;max-width:100%}menclose[notation=box]{border:1px solid #889d9c;padding:4px}math[display=inline],math:not([display]){display:inline-block math;max-width:100%;overflow-x:auto;vertical-align:middle}.lawdoc p,.lawdoc li,#lawPaper p,#lawPaper li{max-width:100%;overflow-x:auto}"""
toc='<nav>'+''.join('<a href="#'+i+'">'+v+'</a>' for i,v in heads)+'</nav>'
doc='''<!doctype html><html lang="ru"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>Структурный критерий закона смертности</title><style>body{margin:0 auto;max-width:880px;padding:4vw max(17px,4vw) 10vh;color:#192f34;font:19px/1.53 Cambria,Georgia,serif}h1,h2,h3,nav{font-family:system-ui,sans-serif;line-height:1.26}h1{font-size:clamp(29px,4vw,43px)}h3{margin-top:1.7em}nav{background:#edf5f2;padding:16px 21px;font-size:16px}nav a{display:block;padding:5px}a{color:#00675e;text-underline-offset:3px}li{margin-bottom:10px}@media print{body{font-size:11pt;padding:0}nav{display:none}h2,h3{break-after:avoid}math{break-inside:avoid}}'''+css+'</style><body class="lawdoc">'+s.replace('</h1>','</h1>'+toc,1)+'</body></html>'
(d/'criterion.html').write_text(doc,encoding='utf8')
if not (d/'panel.html').exists():quit()
out=d.parent/'mathematical-lectures'/'aging-interactive.html'
out.parent.mkdir(exist_ok=True)
if not (d/'previous.html').exists():shutil.copyfile(out,d/'previous.html')
base=read('previous.html')
base=re.sub('<p class="lead">.*?</p>','<p class="lead">Какая потеря станет последней? Ответ зависит от того, какие части заменяют друг друга, как они повреждаются и восстанавливаются и сколько функций может отказать одновременно. По этим условиям можно вычислить смертность или ограничить ошибку прогноза.</p>',base,count=1)
nav=[('general','Общий критерий'),('lab','Рост сети'),('proof','Повреждения'),('paths','Пути к гибели'),('limits','Границы'),('biology','25 видов'),('index','Теоремы')]
base=re.sub('(<nav class="nav"[^>]*>).*?</nav>',lambda m:m[1]+''.join('<button data-go="'+i+'">'+v+'</button>' for i,v in nav)+'</nav>',base,count=1,flags=re.S)
base=base.replace("return ['lab','proof'","return ['general','lab','proof'").replace(".includes(id)?id:'lab'",".includes(id)?id:'general'").replace('Полный конспект ↗','Исходный конспект ↗')
base=base.replace('<article id="lab">',read('panel.html')+'<article id="lab" hidden>',1)
base=base.replace('</head>','<style>'+css+read('panel.css')+'</style></head>',1)
dlg='<dialog id="lawReader" aria-label="Доказательства"><div class="readerbar"><select id="lawSection" aria-label="Раздел">'+''.join('<option value="'+str(j)+'">'+h[1]+'</option>' for j,h in enumerate(heads))+'</select><button id="lawClose">Закрыть ×</button></div><div class="paper" tabindex="-1" id="lawPaper"></div></dialog><template id="lawBook">'+s.replace('<a href=','<a target="_blank" rel="noopener" href=')+'</template>'
base=base.replace('<dialog id="reader"',dlg+'<dialog id="reader"',1)
data=json.loads(read('curves.json'))
for t in data['topology']:del t['chain'],t['star']
js=read('panel.js').replace('__DATA__',json.dumps(data))
base=base.replace('</script></body>','</script><script>'+js+'</script></body>')
assert 'id="general"' in base and 'const charts=' in base and '.includes(id)?id:\'general\'' in base
from id_build import extend
base=extend(base,d,read,doc)
if (d.parent/'protected-states/report.html').exists():
    entry='<p style="margin:15px 0"><a style="color:#00675e;font-weight:650" href="../protected-states/report.html">Проверка на растениях и животных · Данные, график и два совместимых закона →</a></p>'
    for tag in ['<article id="general">','<article id="identification" hidden>']:
        base=base.replace(tag,tag+entry,1)
out.write_text(base,encoding='utf8')
