from pathlib import Path
from lxml import html
from html import escape
from urllib.parse import quote
import re
import csv
import io

root=Path(__file__).resolve().parents[1]
outputs=root/'outputs'
out=outputs/'project-history-2026-12-16'
dirs=sorted((d for d in outputs.iterdir() if d.is_dir() and d!=out),key=lambda d:d.stat().st_birthtime)
topics=[line.split('|',1) for line in (root/'work/chronicle-topics.txt').read_text(encoding='utf8').splitlines() if line.strip()]
assert len(dirs)==len(topics)==166
out.mkdir(exist_ok=True)
def local(p,label):
    dest='../'+quote(p.relative_to(outputs).as_posix(),safe='/')
    return '<a href="'+dest+'">'+escape(label)+'</a>'

stages=[
    (1,13,'Исходная гипотеза, литература, Lean и постановка проекта'),
    (14,35,'Надёжность сетей, ремонт, рост и первые переносы'),
    (36,55,'Оценка переходов, классификация и доказательства границ'),
    (56,77,'Резерв одной функции, конкурирующие причины и замена частей'),
    (78,100,'Условия идентифицируемости, совместные отказы и место повреждения'),
    (101,115,'Клинические состояния, кровь, вмешательства и макропризнаки'),
    (116,131,'Возраст, состав выживших, скрытые стадии и генотипы нематод'),
    (132,152,'Колонии, межвидовой перенос, пороги и аудит абсолютного риска'),
    (153,166,'Последние механистические проверки, доклад и контрольный прогноз')]
review={2,3,7,10,11,12,34,37,38,46,48,54,70,78,83,135,137,159}
theory={1,8,9,14,15,16,17,18,19,21,22,23,26,27,32,35,41,42,43,44,50,51,52,53,84,87,97,124}
editorial={4,5,6,13,49,164,165}
groups={56:'Наблюдения за функцией',92:'Частичная проверка',137:'Поиск и аудит повторов',148:'Частичная проверка',150:'Поиск и проверка данных',152:'Аудит и эмпирический расчёт'}
old=html.fromstring((outputs/'aging-law-audit/inventory.html').read_text(encoding='utf-8-sig'))
archived={}
for x in old.xpath('//details'):
    key=x.xpath('string(summary)').strip()
    link=x.xpath('string(.//a[1]/@href)')
    if link:
        p=(outputs/'aging-law-audit'/link).resolve()
        if p.is_file():archived[key]=p

special={1:'final-proof.ru.md',4:'proof-audit.ru.md',5:'gompertz-explained.ru.docx',8:'GompertzAll.lean',13:'Gompertz project proposal.docx',18:'overlap.html',20:'stages.html',24:'test.html',25:'universal.html',26:'bounds.html',28:'report.html',36:'observed.html',38:'bernard.html',47:'results_ru.csv',48:'audit.html',49:'lectures.md',50:'basis.md',51:'proof.md',52:'results.json',53:'criterion.md',55:'summary.csv',73:'README.txt',74:'README.txt',83:'review.html',88:'biological_check.py',89:'scores.csv',90:'check.py',91:'results.tsv',92:'sources.tsv',93:'plant_summary.csv',96:'readme.ru.txt',97:'check.py',111:'drift_prediction.csv',112:'results.csv',113:'physiological_rates.csv',114:'scores.csv',115:'README.txt',120:'heldout/three_years.csv',122:'method.ru.txt',123:'notes.ru.txt',124:'proof.ru.txt',125:'methods.ru.txt',137:'history_hits.csv',139:'per_line.csv',140:'methods.txt',142:'protocol.txt',144:'check_masson_pine.py',146:'tile_scores.csv',147:'heldout_tanks.csv',148:'published_group_estimates.csv',149:'heldout_sites.csv',150:'conditions.csv',152:'report.html',153:'summary.csv',156:'README.txt',157:'README.txt',159:'review.md',166:'report.html'}

def choose(d,idx):
    prefs=[special.get(idx,''),'report.md','result.ru.txt','results.ru.txt','report.ru.txt','manuscript.md','report.html','report.ru.html','result.txt','audit.html','results.html','README.txt']
    for n in prefs:
        if n and (d/n).is_file():return d/n
    hh=sorted(d.glob('*.html'))
    if hh:return hh[0]
    return archived.get(d.name) or next(x for x in sorted(d.iterdir()) if x.is_file())

def cleaned(t):
    t=re.sub(r'\[(?:claim|evidence):[^\]]*\]','',t)
    t=re.sub(r'\[([^\]]+)\]\([^)]*\)',r'\1',t)
    t=re.sub(r'https?://\S+','',t)
    return ' '.join(t.replace('**','').replace('XXХ','').split()).strip(' #')

def evidence(p):
    ext=p.suffix.lower()
    if ext not in ('.html','.md','.txt','.tsv','.csv'):return ''
    t=p.read_text(encoding='utf-8-sig',errors='replace')
    if ext in ('.tsv','.csv'):
        # Show a small labelled extract only from summary tables, with a direct link to all rows.
        if p.name=='history_hits.csv' or p.name=='sources.tsv':return ''
        try:
            sep='\t' if ext=='.tsv' else (';' if t.splitlines()[0].count(';')>t.splitlines()[0].count(',') else ',')
            rr=csv.DictReader(io.StringIO(t),delimiter=sep)
            fields=[k for k in (rr.fieldnames or []) if k]
            prefer=('species','sp','label','group','target','diet','percent_dead','cohort','status','test','db','model','n','risk','forecast','lower','upper','obs','pred','observed','predicted','predicted_days','observed_days','observed_deaths','brier','aft','separate','unchanged','rho','slope')
            cols=[v for v in prefer if v in fields][:7]
            if len(cols)<3:cols=fields[:5]
            sample=[]
            for i,r in enumerate(rr):
                if i==3:break
                sample.append('<tr>'+''.join('<td>'+escape((r.get(k) or '—')[:90])+'</td>' for k in cols)+'</tr>')
            return '<p class="meta">Начало архивной таблицы. Полный набор строк и определения доступны по ссылке.</p><div class="scroll"><table><thead><tr>'+''.join('<th>'+escape(k)+'</th>' for k in cols)+'</tr></thead><tbody>'+''.join(sample)+'</tbody></table></div>' if sample else ''
        except (ValueError,csv.Error):return ''
    if ext=='.html':
        doc=html.fromstring(t)
        pars=[cleaned(x.text_content()) for x in doc.xpath('//p[not(ancestor::nav or ancestor::footer or ancestor::aside or ancestor::details)]')]
    else:
        pars=[cleaned(x) for x in t.splitlines() if not x.startswith(('#','|','$$','http','[claim'))]
    pars=[x for x in pars if 95<len(x)<1700 and not re.search(r'нул[ь]?клин|нуль-изоклин|\bpython\b|\barXiv:2609|^SHA|skill|pip install|^Источники|^Воспроизведение|^Для воспроизведения|\\begin\{|\[Button|<script',x,re.I)]
    if not pars:return ''
    # Prefer substantive archival passages about results; avoid generic inventories.
    words=['провер','прогноз','ошиб','наблюд','результат','недостат','расхож','выжива','определ','доказ','не удалось','интервал','предел','когорт','услови','оценк','восстанов']
    def score(i):
        x=pars[i].lower()
        return sum(w in x for w in words)+(1.25 if re.search(r'\d+[,.]\d+|\d+\s?%',x) else 0)+(.7 if i<2 else 0)
    best=max(range(len(pars)),key=score)
    sel=[best]
    # A companion passage adds context if it has a separate finding.
    other=[i for i in range(len(pars)) if i!=best and score(i)>=4 and pars[i]!=pars[best]]
    if other:sel.append(max(other,key=score))
    out=[]
    for i in sorted(sel):
        x=pars[i]
        if len(x)>950:
            m=list(re.finditer(r'[.!?](?=\s|$)',x[:950]))
            x=x[:m[-1].end()] if m and m[-1].end()>240 else x[:900].rsplit(' ',1)[0]+' […]'
        out.append('<p>'+escape(x)+'</p>')
    return '<details class="sub"><summary>Фрагмент сохранённого материала</summary>'+''.join(out)+'</details>'

narrative=(root/'work/chronicle-narrative.html').read_text(encoding='utf8')
nav=''.join('<a href="#'+id+'">'+label+'</a>' for id,label in [('purpose','Замысел'),('fpt','Первое достижение'),('reserve','Ремонт'),('law','Уравнение'),('classes','Классификация'),('experiments','Опыты'),('transfer','Перенос'),('limits','Что доказано'),('catalog','Все 166 работ')])
body=[]
for lo,hi,section in stages:
    body.append(f'<section class="phase"><h3>{lo:03d}–{hi:03d}. {escape(section)}</h3>')
    for idx in range(lo,hi+1):
        d=dirs[idx-1];title,desc=topics[idx-1];p=choose(d,idx)
        status=groups.get(idx) or ('Документы и изложение' if idx in editorial else 'Теория и вычисления' if idx in theory else 'Обзор или аудит' if idx in review else 'Эмпирическая или модельная проверка')
        files=sorted(x for x in d.iterdir() if x.is_file())
        relevant=[local(p,'Основной материал · '+p.name)]
        for label,pats in [('Протокол',['protocol.md','protocol.ru.txt','protocol.txt','design.txt','plan.txt','design.ru.txt','analysis_plan.txt']),('Результаты',['summary.csv','scores.csv','predictions.csv','results.csv','comparison.csv','checks.csv','*scores*.csv','*results*.tsv','*validation*.csv','*predict*.csv','*.lean','verification.log']),('Расчёт или проверка',['check.py','verify.py','analyze.py','analysis.py','estimate.py','test.py','validate.py','*check*.py'])]:
            candidates=[x for pat in pats for x in sorted(d.glob(pat)) if x.is_file() and x!=p]
            if candidates:relevant.append(local(candidates[0],label+' · '+candidates[0].name))
        relevant.append(local(d,'Папка со всеми файлами'))
        body.append(f'<details class="entry" id="r{idx}"><summary><span class="num">{idx:03d}</span> {escape(title)}</summary><div class="inner"><span class="meta">{status} · {escape(d.name)}</span><p>{escape(desc)}</p>'+evidence(p)+'<p class="links">'+' · '.join(relevant)+'</p></div></details>')
    body.append('</section>')

tops=[x for x in sorted(outputs.iterdir()) if x.is_file()]
page='''<!doctype html><html lang="ru"><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>История проекта о законе старения</title>
<style>*{box-sizing:border-box}body{max-width:980px;margin:36px auto;padding:0 24px;color:#192f34;background:#fbfaf6;font:17px/1.58 system-ui,Arial,sans-serif}h1,h2,h3{font-family:Georgia,serif;line-height:1.16;color:#18323a}h1{font-size:clamp(36px,6.6vw,67px);max-width:850px;margin:.45em 0}h2{font-size:2rem;margin-top:1.6em}h3{font-size:1.45rem}a{color:#075b68;text-underline-offset:3px}nav{display:flex;flex-wrap:wrap;gap:8px 18px;font-size:.95rem;background:#edf3ef;padding:15px}p{max-width:88ch}li+li{margin-top:10px}.eq{background:#e8f1ed;border-left:4px solid #33736f;padding:14px 20px;font:1.23rem/1.6 Georgia,serif;overflow:auto}table{border-collapse:collapse;font-size:.92em;line-height:1.4;width:100%;margin:12px 0}td,th{padding:9px 7px;border-bottom:1px solid #cbd9d3;text-align:left;vertical-align:top}th{background:#e8f1ed}.links,.meta,footer{font-size:.87rem;color:#486067}.entry{margin:.4em 0;background:white;border:1px solid #cedbd5;border-radius:4px}.entry>summary{padding:10px;cursor:pointer;font-weight:650}.sub>summary,button{cursor:pointer}.num{font-variant-numeric:tabular-nums;color:#376768;margin-right:.45em}.inner{padding:4px 16px}.sub{color:#30464b;background:#f2f5f0;padding:8px 12px}.scroll{overflow:auto}input,button{font:inherit;padding:8px}input{width:min(450px,100%)}.tools{display:flex;flex-wrap:wrap;gap:7px}.phase{margin-top:2em}#count{min-height:1.5em}section:target h2{color:#096060}footer{margin:40px 0}.meta{display:inline-block}small{color:#496068}@media(max-width:600px){body{padding:0 12px;font-size:16px}td,th{padding:5px;font-size:.86em}}@media print{body{max-width:none;background:white}.tools,nav{display:none}.entry{break-inside:avoid}h2,h3{break-after:avoid}}</style>
<header><small>Проект о надёжности и старении · Сводка по состоянию на 16 декабря 2026 года</small><h1>Можно ли вычислить дожитие вида по устройству организма?</h1>
<p>История проекта от первого вывода Гомпертца до прогноза новой группы знакомого вида. В основной части собраны ход рассуждений и ключевые результаты. Ниже — каталог всех 166 ранее существовавших папок результатов с их исходными материалами.</p></header><nav>'''+nav+'</nav>'+narrative+'''
<section id="catalog"><h2>9. Полная хронология материалов и проверок</h2><p>Порядок следует появлению папок в рабочем архиве. Одной папке соответствует одна запись. Папка может содержать несколько расчётов, переанализ прежних данных, доказательство, обзор или редакцию доклада. Название и пояснение в карточке написаны для этой сводки. Архивная выдержка, если она есть, помечена отдельно. У записей с одними таблицами или кодом можно открыть первичный файл.</p>
<label for="q">Поиск по виду, критерию, источнику или названию раздела</label><div class="tools"><input type="search" id="q" placeholder="Например, Гомпертц, сосна, eat-2, DRiDO"><button id="expand">Раскрыть найденные</button><button id="close">Свернуть</button></div><div id="count" aria-live="polite"></div></section>'''+''.join(body)+'''
<details><summary>Отдельные документы и архивные копии верхнего уровня</summary><ul>'''+''.join('<li>'+local(p,p.name)+'</li>' for p in tops)+r'''</ul></details>
<footer>Архивный аудит. Новые биологические опыты и повторное обучение моделей при подготовке истории не проводились. Выборочно сверены численные результаты и статусы с исходными таблицами и журналами. Полнота перечня относится к локальному архиву результатов. Список литературы, DOI и версии данных сохранены в материалах соответствующего расчёта. При подготовке использованы навыки scientific-writing и scientific-critical-thinking. <a href="https://arxiv.org/abs/2609.00065">Kassis и соавт., Scientific Agent Skills</a>.</footer>
<script>const cards=[...document.querySelectorAll('.entry')],q=document.querySelector('#q');function filter(){let words=q.value.toLocaleLowerCase().trim().split(/\s+/).filter(Boolean);for(const d of cards){const t=d.textContent.toLocaleLowerCase();d.hidden=!words.every(w=>t.includes(w))}for(const g of document.querySelectorAll('.phase'))g.hidden=![...g.querySelectorAll('.entry')].some(d=>!d.hidden);document.querySelector('#count').textContent='Показано '+cards.filter(d=>!d.hidden).length+' из '+cards.length}q.oninput=filter;document.querySelector('#expand').onclick=()=>cards.filter(d=>!d.hidden).forEach(d=>d.open=true);document.querySelector('#close').onclick=()=>document.querySelectorAll('details').forEach(d=>d.open=false);filter();function anchor(){const c=document.getElementById(location.hash.slice(1));if(c?.classList.contains('entry')){c.open=true;c.scrollIntoView()}}anchor();window.addEventListener('hashchange',anchor);</script></html>'''
(out/'history.ru.html').write_text(page,encoding='utf8')
print(len(dirs),len(tops),len(page))
