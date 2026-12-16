from pathlib import Path
import pandas as pd,subprocess,re,shutil
d=Path(__file__).resolve().parent
l=d.parent/'mathematical-lectures'
src=d/'basis.md'
s=subprocess.run(['pandoc','-f','markdown-smart','-t','html5','--mathml','--wrap=none'],input=src.read_text(encoding='utf8'),encoding='utf8',capture_output=True,check=True)
if s.stderr:raise ValueError(s.stderr)
s=s.stdout
assert s.count('<h2')==9 and 'class="math' not in s
s=re.sub(r'<table[^>]*>','<div class="tablewrap"><table>',s).replace('</table>','</table></div>')
s=re.sub(r'<colgroup>.*?</colgroup>','',s,flags=re.S)
css="""
#bioReader .paper h1{font-size:1.75em}#bioReader .paper h2{margin-top:1.4em}
#bioReader .paper math[display=block],.stand math[display=block]{display:block math;overflow:auto;padding:.45em 0}
.tablewrap{overflow-x:auto}#biology table,.paper table,.stand table{font:15px/1.48 'Segoe UI',sans-serif;border-collapse:collapse;width:100%;margin:16px 0}
th,td{text-align:left;padding:7px 9px;border-bottom:1px solid #d5dddc}
.wide{display:block;width:100%;padding:8px;margin:4px 0 12px;border:1px solid #b4c7c7;border-radius:6px;background:white}
.brow{display:grid;grid-template-columns:78px 1fr 78px;align-items:center;font-size:15px;gap:7px;margin:12px 0}.brow b{text-align:right;font-variant-numeric:tabular-nums}.track{height:17px;background:#e8edec;border-radius:4px;overflow:hidden}
#biology .box p{margin:12px 0}#biology .row h3{margin:0}.stand{max-width:880px;margin:32px auto;padding:0 20px 50px;color:#192f3b;font:19px/1.56 Cambria,Georgia,serif}.stand a{color:#006a65}.stand h1,.stand h2,.stand h3{line-height:1.2}.stand h2{margin-top:1.5em}.stand math,.paper math{font-family:'Cambria Math',math}.stand nav a{display:block;padding:3px}.paper a,.stand a{overflow-wrap:anywhere}
@media(max-width:980px){.nav{gap:9px;flex-wrap:wrap}.nav .num{display:none}}
@media(max-width:735px){.nav button[data-go=biology]{grid-column:1/-1;grid-row:1}.brow{grid-template-columns:70px 1fr 65px;font-size:14px}.wide{font-size:14px}.paper math[display=inline],.stand math[display=inline]{max-width:100%;overflow-x:auto;vertical-align:middle}}
"""
toc='<nav>'+''.join('<a href="#'+i+'">'+v+'</a>' for i,v in re.findall('<h2 id="([^"]+)">(.*?)</h2>',s))+'</nav>'
note=s.replace('</h1>','</h1>'+toc,1)
(d/'basis.html').write_text('<!doctype html><html lang="ru"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>Биологические основания уравнений старения</title><style>'+css+'</style></head><body class="stand">'+note+'</body></html>',encoding='utf8')
orig=d/'base-template.html'
t=orig.read_text(encoding='utf8')
book=(l/'lectures.html').read_text(encoding='utf8').split('<body>')[1].split('</body>')[0]
t=t.replace('__BOOK__',book).replace('</style>',css+'</style>',1)
t=t.replace('<button data-go="index"><span class="num">04</span>', '<button data-go="biology"><span class="num">04</span>Проверка на организмах</button><button data-go="index"><span class="num">05</span>')
t=t.replace('<button class="primary" data-go="index">Все девять теорем →','<button class="primary" data-go="biology">Проверка на организмах →')
t=t.replace('Для распространения результата на все виды нужна биологическая проверка.', 'В разделе «Проверка на организмах» разобрано, какие предпосылки удалось проверить у 25 видов и где они расходятся с наблюдениями.')
t=t.replace("['lab','proof','limits','index']","['lab','proof','limits','biology','index']")
t=t.replace('<article id="index"',(d/'biology-tab.html').read_text(encoding='utf8')+'<article id="index"')
t=t.replace('<template id="book">','<dialog id="bioReader" aria-label="Биологические основания"><div class="readerbar"><button data-bio="1">К началу</button><button data-bio="8">К данным</button><button id="closeBio">Закрыть ×</button></div><div class="paper" tabindex="-1" id="bioPaper"></div></dialog><template id="bioBook"><section>'+s+'</section></template><template id="book">')
js=(d/'biology.js').read_text(encoding='utf8')
for key,f in [('__DATA__','contrasts'),('__GEO__','transfer')]:js=js.replace(key,pd.read_csv(d/(f+'.csv')).to_json(orient='records'))
t=t.replace('</script></body>',js+'</script></body>')
assert 'id="biology"' in t and 'id="bioReader"' in t
(l/'aging-interactive.html').write_text(t,encoding='utf8')
print('Built',len(t),len(s))
