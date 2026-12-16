import pathlib,json,math,html,re,csv,collections,zipfile,sys
from math import exp,expm1,log,log1p
W=pathlib.Path(__file__).resolve().parent
O=W.parent/'outputs'/'dynamic-reserve';O.mkdir(exist_ok=True)
e=html.escape
meta={}
for p in (W/'reserve-meta').glob('*.json'):
 if p.name.startswith('pm'):continue
 d=json.loads(p.read_text());au=[a.get('family','') for a in d.get('author',[])]
 names=' & '.join(au[:2]) if len(au)<=2 else au[0]+' et al.'
 names={'gav':'Gavrilov & Gavrilova','neg':'Vaupel et al.'}.get(p.stem,names)
 year=d.get('published-print',d['published'])['date-parts'][0][0]
 title=' '.join(re.sub('<[^>]*>','',d['title'][0]).split())
 meta[p.stem]=(names,year,title,d['DOI'])
meta.update(danko=('Dańko et al.',2015,'Unraveling the non-senescence phenomenon in Hydra','10.1016/j.jtbi.2015.06.043'),snake=('Tully et al.',2020,'Micro-geographic shift between negligible and actuarial senescence in a wild snake','10.1111/1365-2656.13317'),gap=('Wensink et al.',2012,'The maintenance gap: a new theoretical perspective on the evolution of aging','10.1007/s10522-011-9362-3'))
rows=[l.split('|') for l in (W/'reserve_catalog.tsv').read_text(encoding='utf8').splitlines() if l.strip()]
rows.append(['gap','Рост и модульность','Теоретическая постановка','Разрыв между необходимым и фактическим поддержанием предложен как объяснение старения. Отдельная задача состоит в выводе интенсивности смерти из этого разрыва.'])
groups=list(dict.fromkeys(r[1] for r in rows));rows.sort(key=lambda r:(groups.index(r[1]),meta[r[0]][1]))
meta.update(share=('Levitin',2011,'Reliability of multi-state systems with common bus performance sharing','10.1080/0740817X.2010.523770'),plant=('Thomas',2013,'Senescence, ageing and death of the whole plant','10.1111/nph.12047'))
rows.extend([['share','Перераспределение','Аннотация, инженерная модель','Излишек мощности одного блока может покрыть дефицит другого. Надёжность зависит от случайной пропускной способности канала. Это готовый способ описания ограниченного обмена.'],['plant','Рост и модульность','Обзор, раздел о размере и модульной структуре','Создание и потеря модулей влияют на долговечность растения. Рост дерева одновременно увеличивает гидравлическую нагрузку.']])
meta['misra']=('Misra et al.',2009,'Optimal allocation of active spares in series systems and comparison of component and system redundancies','10.1239/jap/1238592114')
rows.append(['misra','Перераспределение','Аннотация, теорема о распределении резерва','При независимости и определённом соотношении распределений времени отказа равномерное распределение активных дублёров оптимально по интенсивности отказа.'])
rows.sort(key=lambda r:(groups.index(r[1]),meta[r[0]][1]))
idx={r[0]:j+1 for j,r in enumerate(rows)}
def cite(s):return ' '.join('<a class="ref" href="#'+k+'">['+str(idx[k])+']</a>' for k in sorted(s.split(),key=idx.get))
def mark(t):return re.sub(r'\{([a-z ]+)\}',lambda m: cite(m[1]),t)
with (O/'sources.csv').open('w',encoding='utf-8-sig',newline='') as f:
 a=csv.writer(f);a.writerow(['№','Тема','Авторы','Год','Название','DOI','Проверенный материал или место в работе','Вывод и границы'])
 for k,g,loc,note in rows:
  au,y,t,d=meta[k];a.writerow([idx[k],g,au,y,t,'https://doi.org/'+d,loc,note])
seeds='gav boon mod laird vural sm neg control led taneja fink gav2'.split()
aliases=dict(mod='bern',control='sun')
raw=[];logrows=[]
for p in sorted((W/'reserve-search').glob('*.json')):
 data=json.loads(p.read_text())
 if p.stem in seeds:
  items=data;db='OpenAlex';q='cites DOI '+meta[aliases.get(p.stem,p.stem)][3]
 else:
  items=data['results']['resultList']['result'];db='Europe PMC';q=data['query']
 logrows.append([db,q,len(items)])
 for r in items:
  title=r.get('title') or '';doi=(r.get('doi') or '').lower().replace('https://doi.org/','')
  key=re.sub(r'[^a-z0-9]','',title.lower())
  words=' '.join((r.get('abstract_inverted_index') or {}).keys())
  matches=sorted(set(re.findall(r'redundan\w*|repair\w*|modular\w*|regenerat\w*|reliabil\w*|replenish\w*|vitality|gompertz\w*|senesc\w*|frailty|maintenance|branching|renewal|reallocation|mortality',title.lower()+' '+words.lower())))
  raw.append([db,p.stem,r.get('id'),doi,title,key,','.join(matches)])
for fn,head,rr in [('queries',['База','Запрос или работа для поиска цитирований','Число записей'],logrows),('records',['База','Выдача','ID','DOI','Заглавие','Ключ заглавия','Совпадения по заглавию и доступным ключам аннотации OpenAlex'],raw)]:
 with (O/(fn+'.csv')).open('w',encoding='utf-8-sig',newline='') as f:
  a=csv.writer(f);a.writerow(head);a.writerows(rr)
distinct=len(set(r[5] for r in raw if r[5]))
def s(t,b,d=1):
 z=d-b
 if abs(z)<1e-12:return 1/(1+d*t)
 return z/(d*exp(z*t)-b)
def h(t,b,n=4,q=.7,d=1,m=1):
 v=s(t,b,d);p=q*v
 return m*(d-b+b*v)*n*p*(1-p)**(n-1)/(-expm1(n*log1p(-p)))
def plot():
 a=['<svg viewBox="0 0 690 245" role="img" aria-label="Риск во времени для трёх скоростей создания копий при одинаковом исходном резерве">']
 for j in range(6):
  y=193-30*j;a.append(f'<path d="M50 {y}H655" stroke="#d6e1e5"/><text x="38" y="{y+4}" text-anchor="end">{j/5:g}</text>')
 for j in range(9):a.append(f'<text x="{50+75*j}" y="213" text-anchor="middle">{j}</text>')
 for b,c,lab,x,dash in [(0,'#155572','без копирования',52,''),(1,'#b04c20','создание = потеря',255,'8 3'),(1.5,'#167763','создание быстрее',465,'2 4')]:
  pts=' '.join(f'{50+75*t:.2f},{193-150*h(t,b):.3f}' for t in [j/100 for j in range(801)])
  a.append(f'<polyline points="{pts}" stroke="{c}" fill="none" stroke-width="3" stroke-dasharray="{dash}" stroke-linecap="round"/><path d="M{x} 15h24" stroke="{c}" stroke-width="3" stroke-dasharray="{dash}"/><text x="{x+31}" y="20">{lab}</text>')
 return ''.join(a)+'<text x="350" y="236" text-anchor="middle">Возраст в единицах 1/δ</text><text transform="translate(12,118) rotate(-90)" text-anchor="middle">Риск / δ</text></svg>'
def splitfig():
 a=['<svg viewBox="0 0 690 185" role="img" aria-label="Шесть элементов поддерживают две обязательные функции. Перенос одного резерва устраняет единственную точку отказа.">']
 for j,(n,m) in enumerate([(5,1),(4,2),(3,3)]):
  x=115+230*j
  a.append(f'<text x="{x}" y="20" text-anchor="middle" font-weight="bold">{n} + {m}</text>')
  for k,v in enumerate([n,m]):
   y=54+43*k;c=['#236281','#18836c'][k]
   a.append(f'<rect x="{x-89}" y="{y-18}" width="178" height="36" rx="6" fill="#f1f5f6"/><text x="{x-75}" y="{y+5}">{"АБ"[k]}</text>')
   for l in range(v):a.append(f'<circle cx="{x+12+(l-(v-1)/2)*25}" cy="{y}" r="9" fill="{c}"/>')
  a.append(f'<text x="{x}" y="144" text-anchor="middle">Порог отказа · {m}</text><text x="{x}" y="168" text-anchor="middle" fill="#155572">Ранний риск  {["≈ λ","≈ 2λ²t","≈ 6λ³t²"][j]}</text>')
 return ''.join(a)+'</svg>'
def catalog(k,g,loc,note):
 au,y,t,d=meta[k];status=' · препринт' if k in ('souk','bhat') else ''
 return f'<article id="{k}"><b>[{idx[k]}] {e(au)}, {y}{status}</b> <span class="tag">{g}</span><br><a href="https://doi.org/{d}">{e(t)}</a><br>{note}<br><small>{loc} · DOI {d}</small></article>'
style="""@page{size:A4;margin:16mm 16mm 17mm}*{box-sizing:border-box}body{margin:0;color:#172d38;background:#eef2f3;font:17px/1.46 Georgia,'Times New Roman',serif}main{max-width:880px;margin:auto}section{background:white;padding:46px 54px;margin:22px 0;break-after:page}section:last-child{break-after:auto}h1,h2,h3,.k,.tag,small,nav,svg{font-family:Arial,sans-serif}h1{font-size:2em;line-height:1.12;margin:.35em 0}h2{font-size:1.53em;line-height:1.16;margin:.45em 0}h3{font-size:1.06em;color:#175e68;margin:1em 0 .25em}p{margin:.55em 0}a{color:#095978;text-decoration-thickness:1px;text-underline-offset:2px;overflow-wrap:anywhere}.ref{font: .85em Arial;text-decoration:none;white-space:nowrap}.k,.tag,small{font-size:.79em;color:#45606c}.k{letter-spacing:.06em;text-transform:uppercase}.tag{margin-left:7px}article{margin:.85em 0;break-inside:avoid}article:target{outline:2px solid #16816d;outline-offset:5px}svg{font-size:14px;width:100%;max-width:710px;display:block;margin:auto}.eq{font:1.15em/1.55 Cambria,Georgia,serif;text-align:center;background:#f1f6f6;padding:.4em;margin:.6em 0}.cap{font-size:.88em;color:#425861}nav{font-size:.88em}table{border-collapse:collapse;width:100%;font-size:.94em}td,th{text-align:left;vertical-align:top;padding:.45em;border-bottom:1px solid #bdcbd0}th{background:#edf4f5}strong{color:#123e51}sup,sub{line-height:0} @media(max-width:620px){section{padding:23px 15px}body{font-size:16px}table{font-size:14px}}@media print{body{font-size:11.4pt;line-height:1.32;background:white}section{margin:0;padding:0}nav{display:none}article{font-size:10.7pt;line-height:1.28}a{color:#095978}svg{max-width:160mm}h1{font-size:23pt}h2{font-size:18pt}.eq,th{print-color-adjust:exact}small{font-size:8.7pt}}"""
style+="@media print{section:nth-child(2) td:first-child{width:26%}} .eq{overflow-wrap:anywhere} svg{height:auto}"
sections=[]
def page(title,body):
 j=len(sections)+1;tag='h1' if j==1 else 'h2'
 sections.append(f'<section id="p{j}"><div class="k">Теория старения &nbsp; / &nbsp; 7 декабря 2026 &nbsp; / &nbsp; {j:02}</div><{tag}>{title}</{tag}>'+mark(body)+'</section>')
exec((W/'reserve_text.py').read_text(encoding='utf-8'))
for i in range(0,len(rows),7):
 page('Литература и результаты исследований',''.join(catalog(*r) for r in rows[i:i+7]))
doc='<!doctype html><html lang="ru"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>Обновление функциональных резервов и смертность</title><style>'+style+'</style><main>'+''.join(sections)+'</main></html>'
(O/'review.html').write_text(doc,encoding='utf-8')
print(len(rows),len(sections),len(raw),distinct)
