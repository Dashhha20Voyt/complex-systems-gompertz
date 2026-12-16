from pathlib import Path
import re,subprocess,shutil
d=Path(__file__).resolve().parent
f=d.parent/'mathematical-lectures/aging-interactive.html'
backup=d/'previous.html'
if not backup.exists():shutil.copyfile(f,backup)
s=backup.read_text(encoding='utf8')
md=(d/'proof.md').read_text(encoding='utf8')
md=re.sub(r'\\tag\{(\d)\}',r'\\qquad (\1)',md)
r=subprocess.run(['pandoc','-f','markdown-smart','-t','html5','--mathml','--wrap=none'],input=md,encoding='utf8',capture_output=True,check=True)
if r.stderr:raise ValueError(r.stderr)
p=r.stdout
assert p.count('<h2')==9 and 'class="math' not in p
p=re.sub(r'<table[^>]*>','<div class="tablewrap"><table>',p).replace('</table>','</table></div>')
p=re.sub(r'<colgroup>.*?</colgroup>','',p,flags=re.S)
css="""
#pathReader .paper h1{font-size:1.75em}#pathReader .paper h2{margin-top:1.4em}
#pathReader .paper math[display=block],.proof math[display=block]{display:block math;overflow:auto;padding:.45em 0}
.tablewrap{overflow-x:auto}.proof table,.paper table{font:15px/1.48 'Segoe UI',sans-serif;border-collapse:collapse;width:100%;margin:16px 0}
th,td{text-align:left;padding:7px 9px;border-bottom:1px solid #d5dddc}
.proof{max-width:900px;margin:32px auto;padding:0 20px 50px;color:#192f3b;font:19px/1.56 Cambria,Georgia,serif}.proof a{color:#006a65}.proof h1,.proof h2,.proof h3{line-height:1.2}.proof h2{margin-top:1.5em}.proof math,.paper math{font-family:'Cambria Math',math}.proof nav a{display:block;padding:3px}.paper a,.proof a{overflow-wrap:anywhere}
#paths .text h3{margin-top:22px}#paths .panel{margin-top:20px}.nav{gap:14px;flex-wrap:wrap}.nav button{font-size:15px}.nav .num{display:none}.pathIntro{margin:12px 0}
@media(max-width:735px){.nav{gap:3px 8px}.nav button{font-size:14px}.nav button[data-go=biology]{grid-column:auto;grid-row:auto}.proof math[display=inline],#pathReader .paper math[display=inline]{max-width:100%;overflow-x:auto;vertical-align:middle}}
"""
toc='<nav>'+''.join('<a href="#'+i+'">'+v+'</a>' for i,v in re.findall('<h2 id="([^"]+)">(.*?)</h2>',p))+'</nav>'
(d/'proof.html').write_text('<!doctype html><html lang="ru"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>От повреждения отдельной части к гибели системы</title><style>'+css+'</style></head><body class="proof">'+p.replace('</h1>','</h1>'+toc,1)+'</body></html>',encoding='utf8')
s=s.replace('</style>',css+'</style>',1)
s=s.replace('<button data-go="proof"><span class="num">02</span>Как вывели закон</button>','<button data-go="proof">Динамика повреждений</button><button data-go="paths">Пути к гибели</button>')
s=s.replace("['lab','proof','limits','biology','index']","['lab','proof','paths','limits','biology','index']")
s=s.replace("if(id==='limits')drawQ();","if(id==='limits')drawQ();if(id==='paths'&&typeof expo!=='undefined')pathsPlot();").replace("if(id==='paths'&&typeof expo!=='undefined')pathsPlot();","if(id==='paths'&&$('pathPlot').values)pathsPlot();")
s=s.replace('<article id="limits"',(d/'path-tab.html').read_text(encoding='utf8')+'<article id="limits"')
s=s.replace('В разделе «Проверка на организмах» разобрано, какие предпосылки удалось проверить у 25 видов и где они расходятся с наблюдениями.', 'В разделе «Пути к гибели» показано, как зависимость между отказами меняет показатель роста смертности. Отдельно разобраны наблюдения у 25 видов.')
s=s.replace('<button class="primary" data-go="limits">Где вывод перестаёт действовать →</button>','<button class="primary" data-go="paths">Как учесть зависимые отказы →</button>')
s=s.replace('<div class="note"><strong>Опыт с одним изменением.', '<div class="note"><strong>Опыт с одним изменением.')
s=s.replace('<div class="note"><strong>Как сравнить графы.', '<div class="pathIntro"><button class="link" data-go="paths">Что изменится, если первое повреждение вызывает второе? →</button></div><div class="note"><strong>Как сравнить графы.')
s=s.replace('<template id="book">','<dialog id="pathReader" aria-label="Теорема о путях к первому отказу"><div class="readerbar"><button data-proof="1">Начало</button><button data-proof="3">Теорема</button><button data-proof="6">Границы</button><button id="closePath">Закрыть ×</button></div><div class="paper" tabindex="-1" id="pathPaper"></div></dialog><template id="pathBook">'+p+'</template><template id="book">')
s=s.replace('</script></body>','\n'+(d/'paths.js').read_text(encoding='utf8')+'\n</script></body>')
assert 'id="paths"' in s and 'data-go="paths"' in s and 'id="pathReader"' in s
f.write_text(s,encoding='utf8')
print(len(s),p.count('<math '))
