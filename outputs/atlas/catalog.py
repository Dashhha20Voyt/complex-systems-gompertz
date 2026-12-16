from pathlib import Path
import pandas as pd,numpy as np,json
O=Path(__file__).resolve().parent
s=pd.read_csv(O/'species.csv').set_index('species')
m=pd.read_csv(O/'matrices.csv',low_memory=False)
f=pd.read_csv(O/'forest.csv').set_index('species')
pr=pd.read_csv(O.parent/'trees-animals'/'profiles.csv').query("model=='exponential'").set_index('name')
animals={'Homo sapiens':('human','Человек'),'Mus musculus':('mouse','Домовая мышь'),'Canis lupus familiaris':('dog','Домашняя собака'),'Heterocephalus glaber':('naked5','Голый землекоп от 5 лет'),'Fukomys damarensis':('damara','Дамарский землекоп')}
ru={'Juniperus osteosperma':'Можжевельник','Alnus incana':'Серая ольха','Vulpes vulpes':'Лисица','Abies lasiocarpa':'Пихта','Quercus gambelii':'Дуб','Pinus edulis':'Сосна','Crocodylus niloticus':'Нильский крокодил','Alouatta seniculus':'Рыжий ревун','Chelonia mydas':'Зелёная черепаха'}
def fmt(x):return ('%+.2f'%x).replace('.',',')
groups=dict(list((k,g) for k,g in m.groupby('species')))
out=[]
for n in sorted(set(s.index)|set(f.index)|set(animals)):
 b=groups.get(n,m.iloc[:0]);a=b[b.primary];flip=a[(a.pure_lo< -1)&(a.pure_hi>1)]
 z=s.loc[n] if n in s.index else {}
 d=dict(name=n,ru=ru.get(n,''),kingdom='Животные' if n in animals or z.get('db')=='animal' else 'Растения',family=z.get('family',''),form=z.get('form',''),named=z.get('named',True),records=len(b),usable=int(z.get('usable',0)),annual=len(a),delta=z.get('delta'),D=z.get('D'),R=z.get('R'),V=z.get('V'),flip=len(flip),opposite=z.get('opposite'),observation='',example='',reference='')
 if len(b):
  r=(flip if len(flip) else a if len(a) else b[b.status=='ok'] if d['usable'] else b).iloc[0]
  d['example']='№ '+str(r.id)+' · '+str(r.Authors)+' ('+str(r.YearPublication)+')'
  d['reference']=r.DOI_ISBN
  if len(flip):d['example']+=' · разные старты '+fmt(r.pure_lo)+' … '+fmt(r.pure_hi)+' п. п.'
 if n in f.index:
  r=f.loc[n];d['observation']=f'FIA, {int(r.n)} деревьев. '
  if pd.notna(r.delta):d['observation']+=f'Старшие минус младшие за 8–12 лет {fmt(r.delta)} п. п. [{fmt(r.lo)}, {fmt(r.hi)}].'+(' Мало смертей.' if r.trend=='sparse' else '')
  else:d['observation']+='Недостаточно данных для сравнения третей.'
 if n in animals:
  k,d['ru']=animals[n];r=pr.loc[k];d['observation']=f'Наклон логарифма интенсивности за год {r.beta:+.4f} [{r.low:+.4f}, {r.high:+.4f}]. Окно {r.age0:.1f}–{r.age1:.1f} лет с учётом наблюдения. См. условия выборки в отчёте.'
 out.append(d)
t=pd.DataFrame(out).sort_values(['flip','annual','name'],ascending=[False,False,True]);print(len(t),t.named.sum(),t.observation.ne('').sum())
t.to_csv(O/'catalog.csv',encoding='utf-8-sig',index=False)
data=t.round(4).to_json(orient='records',force_ascii=False).replace('<',r'\u003c')
page="""<!doctype html><html lang="ru"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>Атлас возрастной смертности</title>
<style>body{max-width:1070px;margin:auto;padding:3vw;color:#143442;background:#f5f8f6;font:16px/1.53 system-ui}h1{font-size:clamp(28px,4vw,47px);line-height:1.13;margin:14px 0}h2{font-size:19px;margin:0}a,b{color:#056577}small{color:#4b6067}article,details{background:white;border:1px solid #d4dfdc;border-radius:10px;padding:17px;margin:12px 0;overflow-wrap:anywhere}input,select,button{padding:10px;border:1px solid #88a6aa;border-radius:6px;color:inherit;background:white;font-size:16px;max-width:100%}button,summary{cursor:pointer}nav{display:flex;flex-wrap:wrap;gap:8px;margin:15px 0}p{margin:8px 0}strong{color:#a4401e}section{display:grid;grid-template-columns:repeat(auto-fit,minmax(min(100%,390px),1fr));gap:10px}article{margin:0}header{letter-spacing:.13em;color:#006579;font-weight:bold;font-size:13px}</style>
<header>СРАВНИТЕЛЬНАЯ ДЕМОГРАФИЯ · 2026</header><h1>Как меняется риск смерти</h1>
<p>В двух базах собраны 800 названий растений и 431 название животных. Для 427 видов можно сопоставить годовые матрицы. Отдельно показаны наблюдения по 61 виду деревьев и пяти группам млекопитающих. Часть названий пересекается. Домашняя собака вынесена отдельно.</p>
<details><summary>Как читать карточку и где взяты данные</summary><p>Δ — разность годовых вероятностей смерти через пять шагов и в начале, в процентных пунктах. Указано среднее по работам после усреднения внутри каждой. D — переходы в более опасные стадии, R — в менее опасные, V — изменение состава вследствие избирательной гибели. Δ = D − R − V. Старт равномерный среди активных репродуктивных стадий. При другом старте знак иногда меняется. Фильтр смены знака требует двух чистых стартов в одной матрице с эффектами за пределами ±1 п. п. Отсутствие такого примера ничего не доказывает.</p>
<p>Число пригодных записей включает разные длительности шага и условия. В годовом отборе использована только часть. Околонулевое изменение не доказывает отсутствия старения. Изменения в модели нельзя считать прямыми возрастными наблюдениями. В наблюдениях приведены ориентировочные 95% интервалы без поправки на множественность.</p>
<p>В каждой карточке приведён один источник матрицы. Полный список есть в matrices.csv в архиве. Названия следуют базам, синонимы могут повторяться. Записи sp. оставлены для поиска вне видового счёта и видны только в режиме «Все записи». Русские имена добавлены для отдельных примеров.</p>
<p>Расчёты по <a href="https://compadredb.org/Data/Compadre">COMPADRE 6.26.3.0</a> и <a href="https://compadredb.org/Data/Comadre">COMADRE 4.26.4.0</a>, Salguero-Gómez и соавт. Производные данные этих баз доступны по <a href="https://creativecommons.org/licenses/by-sa/4.0/">CC BY-SA 4.0</a>. Дополнительные источники — USDA FIA, CDC NHANES, Zhu и соавт., Teng и соавт., Ruby и соавт. Подробности в отчёте.</p></details>
<nav><input id="q" type="search" placeholder="Вид, род или семейство" aria-label="Поиск"><select id="k" aria-label="Царство"><option value="">Оба царства</option><option>Животные</option><option>Растения</option></select><select id="mode" aria-label="Выборка"><option value="all">Все записи</option><option value="obs">Есть наблюдения</option><option value="year">Годовая выборка</option><option value="flip">Знак зависит от старта</option><option value="diff">Знаки различаются по матрицам</option><option value="up">Среднее выше +1 п. п.</option><option value="down">Среднее ниже −1 п. п.</option><option value="small">Среднее в пределах ±1 п. п.</option><option value="wide">Есть расчёт на пять шагов</option></select></nav>
<p id="count" aria-live="polite"></p><section id="rows"></section><nav><button id="prev">Назад</button><button id="next">Дальше</button></nav>
<script>const data=DATA,el=id=>document.getElementById(id),esc=v=>String(v??'').replaceAll('&','&amp;').replaceAll('<','&lt;').replaceAll('>','&gt;'),num=x=>x.toLocaleString('ru',{maximumFractionDigits:2});let i=0;
function show(){let q=el('q').value.trim().toLowerCase(),k=el('k').value,m=el('mode').value;
let a=data.filter(x=>(m=='all'||x.named)&&(!k||k==x.kingdom)&&[x.name,x.ru,x.family,x.form].join(' ').toLowerCase().includes(q)&&({all:1,obs:x.observation,year:x.annual,flip:x.flip,diff:x.opposite,up:x.delta>1,down:x.delta< -1,small:x.annual&&Math.abs(x.delta)<=1,wide:x.usable})[m]);el('count').textContent='Найдено '+a.length+(a.length?' · показаны '+(i+1)+'–'+Math.min(i+24,a.length):'');el('prev').disabled=!i;el('next').disabled=i+24>=a.length;
el('rows').innerHTML=a.slice(i,i+24).map(x=>'<article><small>'+[x.kingdom,x.family,x.form].filter(Boolean).map(esc).join(' · ')+'</small><h2><i>'+esc(x.name)+'</i> '+esc(x.ru)+'</h2>'+(x.observation?'<p><b>Наблюдения.</b> '+esc(x.observation)+'</p>':'')+(x.records?'<p>Из '+x.records+' матриц пригодны '+x.usable+', в годовом отборе '+x.annual+'.</p>':'')+(x.annual?'<p><b>Проекция Δ = '+num(x.delta)+' п. п.</b> &nbsp; D '+num(x.D)+' · R '+num(x.R)+' · V '+num(x.V)+'</p>':'')+(x.flip?'<strong>Знак зависит от старта. Матриц с таким примером — '+x.flip+'.</strong>':'')+(x.opposite?'<p>Разные матрицы дают оба знака.</p>':'')+'<p><small>'+esc(x.example)+' '+(String(x.reference).startsWith('10.')?'<a href="https://doi.org/'+encodeURI(x.reference)+'">'+esc(x.reference)+'</a>':esc(x.reference))+'</small></p></article>').join('')}
for(let id of ['q','k','mode'])el(id).oninput=()=>{i=0;show()};for(let id of ['prev','next'])el(id).onclick=()=>{i+=id=='prev'?-24:24;show();el('q').scrollIntoView()};show()</script></html>"""
(O/'atlas.html').write_text(page.replace('=DATA,','= '+data+','),encoding='utf8')

