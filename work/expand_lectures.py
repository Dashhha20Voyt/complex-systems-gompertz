from pathlib import Path
import re
d=Path('outputs/mathematical-lectures')
base=Path('work/lecture-original')
sep='\n\n---\n\n'
s=(base/'lectures.md').read_text(encoding='utf8').split(sep)[:30]
s[0]=s[0].split('*Конспект')[0].strip().replace('### Содержание','### Содержание\n\n[Общий закон и условия его применения](#p2)')
s[1]=s[1].replace('на рассматриваемом промежутке. Действительно','на промежутке, начинающемся в нуле. Действительно')
s[4]=s[4].replace('произвольная непрерывная неотрицательная','произвольная непрерывно дифференцируемая неотрицательная')
s[5]=s[5].replace('в окрестности рассматриваемой точки','в окрестности первого квадранта')
s[5]+=r'''

Для проверки последней формулы обозначим правые части через $f$ и $h$. Из $f(x,\rho(x))=0$ следует $\rho'=-f_x/f_R$. Тогда $\Phi'=h_x-h_R f_x/f_R=-\det A/f_R$, а $f_R=-\alpha x_e$.'''
s[18]+=r'''

Множитель $W$ учитывает, что траектории с частыми опасными состояниями реже представлены среди доживших. Поэтому заменить отношение средних на $\mathsf E Q$ в общем случае нельзя.'''
extra=Path('work/lecture-extra.md').read_text(encoding='utf8')
pages=[]
for i,p in enumerate(s,1):
 pages.append(p.strip())
 pages.extend(x.strip() for j,x in re.findall(r'(?ms)^@@(\d+)\n(.*?)(?=^@@|\Z)',extra) if int(j)==i)
src=sep.join(pages).replace('0{,}133','0{,}133').replace('Левая ветвь при C = 1','Кривая слева при C = 1').replace('Справа её продолжению за этой точкой соответствует нулевая вероятность дожития.','На правом графике при C = 1 вероятность дожития с этого момента равна нулю.')
(d/'lectures.md').write_text(src+'\n',encoding='utf8')
print(len(pages),len(src),src.count('](figures/'))
b=(base/'build.py').read_text(encoding='utf8').replace('import subprocess,re,html','import subprocess,re,html,base64').replace('assert len(parts)==31','assert len(parts)>30')
b=re.sub(r'^header.*\n','',b,flags=re.M).replace('header{font-size:10px}','')
b=b.replace('@media print{','''figure{margin:1.05em 0 .92em;break-inside:avoid}
figure img{display:block;width:100%;height:auto}
figcaption{font:0.87em/1.39 Arial,sans-serif;color:#314556;padding:.65em 0 .1em}
section>h2:first-child{margin-top:0}
section>h1:first-child{margin-top:0}
@media print{''')
b=b[:b.index('    if i==1:')]+'''    if i==1:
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
'''+b[b.index("result='<!doctype"):]
(d/'build.py').write_text(b,encoding='utf8')
exec(compile(b,str(d/'build.py'),'exec'),{'__file__':str(d/'build.py')})

