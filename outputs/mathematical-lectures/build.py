from pathlib import Path
import subprocess,re,html,base64
D=Path(__file__).resolve().parent
src=(D/'lectures.md').read_text(encoding='utf8')
r=subprocess.run(['pandoc','-f','markdown-smart','-t','html5','--mathml','--wrap=none'],input=src,capture_output=True,encoding='utf8',check=True)
if r.stderr:print(r.stderr[:2000])
parts=re.split(r'<hr\s*/?>',r.stdout)
assert len(parts)>30
style='''
@page{size:A4;margin:16mm 20mm 17mm}
*{box-sizing:border-box}
body{margin:0;color:#171c22;background:#e8ebee;font:18px/1.49 Cambria,"Times New Roman",serif}
section{max-width:865px;margin:20px auto;background:white;padding:44px 62px;break-after:page}
section:last-child{break-after:auto}
h1,h2,h3{font-weight:bold;line-height:1.13}
h1{font-size:2em;margin:.55em 0}
h2{font-size:1.45em;margin:.55em 0 .7em}
h3{font-size:1.12em;margin:1.1em 0 .45em}
p{margin:.51em 0;text-align:left;hyphens:auto}
.together{display:inline-block;white-space:nowrap;vertical-align:baseline}
ol,ul{margin:.5em 0;padding-left:1.7em}
li{margin:.38em 0}
a{color:#174c69;text-underline-offset:2px}
math{font-family:"Cambria Math",math;font-size:1.015em}
math[display=block]{display:block math;margin:.68em auto;overflow-x:auto;overflow-y:hidden;padding:.18em 0}
menclose[notation=box]{border:1px solid #4f6578;padding:4px 8px}
#p1 li a{display:block;color:#182a38;text-decoration:none}
#p1 li a span{float:right;padding-left:14px;font-variant-numeric:tabular-nums}
figure{margin:1.05em 0 .92em;break-inside:avoid}
figure img{display:block;width:100%;height:auto}
figcaption{font:0.87em/1.39 Arial,sans-serif;color:#314556;padding:.65em 0 .1em}
section>h2:first-child{margin-top:0}
section>h1:first-child{margin-top:0}
@media print{
body{background:white;font-size:12pt;line-height:1.41}
section{margin:0;padding:0;max-width:none}
math[display=block]{overflow:visible}
}
@media screen and (max-width:620px){
section{margin:8px 0;padding:18px 14px}body{font-size:17px}
p{text-align:left}h1{font-size:1.65em}
}
'''
pages=[]
for i,s in enumerate(parts,1):
    s=re.sub(r'(<math display="inline"[^>]*>(?:(?!</math>).)*</math>)([.,!?]+)',r'<span class="together">\1\2</span>',s,flags=re.S)
    if i==1:
        nums=iter([next(j for j,p in enumerate(parts,1) if ('>§ '+str(k)+'.') in p) for k in range(1,8)])
        def toc(m):
            j=next(nums)
            return f'<li><a href="#p{j}">{m[1]}</a></li>'
        s=re.sub('<li>(.*?)</li>',toc,s)
        j=next(j for j,p in enumerate(parts,1) if '>Заключение<' in p)
        s=s.replace('</ol>',f'</ol><p><a href="#p{j}">Заключение</a> · <a href="#p{len(parts)}">Сравнение двух организмов</a></p>')
    def embed(m):
        return 'src="data:image/svg+xml;base64,'+base64.b64encode((D/m[1]).read_bytes()).decode()+'"'
    s=re.sub(r'src="(figures/[^"]+)"',embed,s)
    pages.append(f'<section id="p{i}">{s}</section>')
result='<!doctype html><html lang="ru"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>О распределении времени жизни сложной системы</title><style>'+style+'</style></head><body>'+''.join(pages)+'</body></html>'
(D/'lectures.html').write_text(result,encoding='utf8')
print('Math',result.count('<math '),'display',result.count('display="block"'),'unconverted',result.count('class="math'))

