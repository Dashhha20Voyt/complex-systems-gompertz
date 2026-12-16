"""Build a self-contained results page from the frozen analysis tables."""
from pathlib import Path
import pandas as pd
import plotly.graph_objects as go
import plotly.io as pio

root=Path(__file__).resolve().parent
s=pd.read_csv(root/'scores.csv').set_index(['years','part','group','model'])
labels={'holdout':'Сосна','transfer':'Тсуга'}
habitats={'karst':'Карст','nonkarst':'Вне карста'}
overview=[]
environment=[]
fig=go.Figure()
for part,species in labels.items():
    tail=s.loc[(3,part,'all','tail3')]
    old=s.loc[(3,part,'all','old3')]
    res=s.loc[(3,part,'all','reserve3')]
    overview.append(f'<tr><th>{species}</th><td>{int(tail.failed)}/{int(tail.known)}</td>'
                    f'<td>{tail.observed:.1%}</td><td>{old.predicted:.1%} → {tail.predicted:.1%}</td>'
                    f'<td>{old.brier:.4f} → {tail.brier:.4f}</td><td>{res.brier:.4f}</td></tr>')
    for hab,name in habitats.items():
        old=s.loc[(3,part,hab,'old3')]
        new=s.loc[(3,part,hab,'tail3')]
        environment.append(f'<tr><th>{species}, {name.lower()}</th><td>{int(new.failed)}/{int(new.known)}</td>'
                           f'<td>{new.observed:.1%}</td><td>{old.predicted:.1%} → {new.predicted:.1%}</td>'
                           f'<td>{old.brier-new.brier:+.4f}</td></tr>')
for h,color in [(1,'#426e88'),(3,'#9b512e')]:
    categories=[]
    gains=[]
    for part,species in labels.items():
        for hab,name in habitats.items():
            categories.append(f'{species} · {name.lower()}')
            old=s.loc[(h,part,hab,f'old{h}')]
            new=s.loc[(h,part,hab,f'tail{h}')]
            gains.append(old.brier-new.brier)
    fig.add_bar(y=categories,x=gains,orientation='h',name='1 год' if h==1 else '3 года',
                marker_color=color,hovertemplate='%{y}<br>Изменение точности %{x:+.4f}<extra>%{fullData.name}</extra>')
fig.add_vline(x=0,line_color='#333',line_width=1)
fig.update_layout(template='plotly_white',barmode='group',height=330,margin=dict(l=12,t=30,b=55,r=12),
                  yaxis={'automargin':True,'autorange':'reversed'},
                  xaxis_title='Снижение ошибки Бриера после учёта крупных потерь',
                  legend={'orientation':'h','y':1.16})
chart=pio.to_html(fig,full_html=False,include_plotlyjs=True,config={'displayModeBar':False,'responsive':True})
page="""<!doctype html><html lang="ru"><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>Можно ли предсказать потерю всего резерва за год?</title><style>
body{margin:2rem auto;max-width:57rem;padding:0 1.15rem;font:16px/1.53 Arial,sans-serif;color:#23393c}
h1,h2{line-height:1.2}h2{font-size:1.25rem;margin-top:1.65rem}a{color:#176367}section{overflow-x:auto}
table{border-collapse:collapse;font-size:.95rem}td,th{padding:.45rem .65rem;border-bottom:1px solid #c5d1cf;text-align:left}code{overflow-wrap:anywhere}</style>
<h1>Потеря всего резерва за год. Проверка на сосне и тсуге</h1>
<p>Прямой подсчёт крупных потерь немного улучшил трёхлетний прогноз на других соснах. На тсуге он приблизил среднюю вероятность к наблюдаемой частоте и немного увеличил ошибку индивидуального прогноза. Направление изменения зависело от среды.</p>
<h2>Что считается отказом</h2>
<p>В год однолетней засухи прирост каждого дерева выражен в долях средней ширины его колец за четыре предшествующих года. Уровень <i>x</i> у включённых деревьев лежит между 0,50 и 0,90. Рабочий резерв равен <i>x</i> − 0,50. Отказ регистрируется при первом годовом измерении ≤0,50, если ему не предшествовало восстановление до ≥0,90. Наблюдение ограничено тремя годами. Обе границы заданы для функции радиального роста. Смерть дерева и отдельные повреждения внутри года в этот исход не входят.</p>
<h2>Одна поправка к прежнему прогнозу</h2>
<p>Старая модель выводила вероятность отказа за год из средних скоростей потерь и восстановления, предполагая определённую форму распределения годовых изменений. Теперь, например, при <i>x</i> = 0,70 считаем долю всех обучающих годовых переходов, где чистое снижение составляет хотя бы 0,20 исходного уровня. В расчёт входят 67 переходов 40 сосен <i>Pinus fenzeliana</i> subsp. <i>kwangtungensis</i>. Для каждого дерева берём только его тип среды и возрастную группу по кернам. Доли при резерве 0,20 составили 1/22 и 3/19 на карсте, 1/19 и 1/7 вне карста (соответственно до 60 лет и от 60 лет). Несколько переходов могут принадлежать одному дереву.</p>
<p>При отсутствии отказа следующий уровень роста распределён по прежней модели условно на сохранении резерва. На следующем шаге риск пересчитывается по новому резерву. Так сохраняются возможность восстановления и остановка при первом достижении границы. Внутри каждой ячейки среды и возраста предполагается применимость одного распределения годовых приращений при разных исходных уровнях. Погодные условия после засухи и доступность воды для каждого дерева отдельно не измерены.</p>
<h2>Другие деревья и другой вид</h2>
<section><table><tr><th>Вид</th><th>Отказы / известные исходы</th><th>Наблюдалось</th><th>Средний прогноз, прежде → теперь</th><th>Ошибка Бриера, прежде → теперь</th><th>Ошибка по одному резерву</th></tr>OVERVIEW</table></section>
<p>Меньшая ошибка Бриера означает более точные индивидуальные вероятности. Среди 23 проверочных сосен известны все исходы, среди 115 тсуг известны 113. Все пять площадок тсуги отсутствовали в обучении. Поочерёдное исключение одной проверочной площадки у сосны сохраняет положительный трёхлетний выигрыш (от +0,0009 до +0,0127). У тсуги знак меняется (от −0,0077 до +0,0010). Перебор бутстреп-выборок пяти площадок даёт ориентировочные 95%-е интервалы выигрыша от −0,0077 до +0,0226 у сосны и от −0,0151 до +0,0090 у тсуги, условно на зафиксированных обучающих данных. При переоценке моделей с исключением по одной обучающей площадке выигрыш на тсуге лежит между −0,0167 и −0,0005. Любые бинарные исходы двух тсуг с пропусками сохраняют отрицательный выигрыш в полной группе.</p>
<h2>Проверка по средам</h2>
<section><table><tr><th>Группа</th><th>Отказы / исходы</th><th>Наблюдалось</th><th>Средний прогноз за три года</th><th>Выигрыш в ошибке</th></tr>HABITATS</table></section>
GRAPH
<p>На карсте сосна представлена тремя проверочными площадками, тсуга — только площадкой YPZ. Вне карста их две и четыре соответственно. Под положительным выигрышем понимается ошибка прежней модели минус ошибка новой. При искусственно равном весе двух сред трёхлетний выигрыш составил +0,0031 у сосны и +0,0053 у тсуги. При фактическом составе выборки тсуги получилось −0,0031. Положительный результат после перевзвешивания опирается на единственную карстовую площадку тсуги.</p>
<h2>Получилось ли предсказать сам крупный спад?</h2>
<p>За первый год отказ произошёл у 1/23 сосен и 18/113 тсуг с известным исходом. На соснах однолетняя ошибка снизилась с 0,0557 до 0,0530, а на тсуге выросла с 0,1380 до 0,1513. При резерве 0,20 подходящий или более крупный спад был в 6 из 67 обучающих переходов. Поэтому оценка вероятности такого события сильно зависит от нескольких наблюдений.</p>
<p>В обучении и переносе использован один и тот же протокол. Контрольная сумма прогнозов сохранена до присоединения проверочных исходов. Обобщённые результаты старой модели на этих группах уже были известны. Здесь проверяется добавочная ценность измерения редких потерь при переносе замороженного правила. Проверка на внешнем исследовании могла бы оценить его воспроизводимость.</p>
<p><a href="https://doi.org/10.1038/s41467-026-76754-3">Статья Su и соавторов</a> · <a href="https://doi.org/10.6084/m9.figshare.29880725">Исходные таблицы</a> · <a href="protocol.txt">Протокол расчёта</a> · <a href="scores.csv">Все оценки</a> · <a href="support.csv">Частоты крупных потерь</a> · <a href="predictions.csv">Индивидуальные прогнозы</a></p>
<details><summary>Как воспроизвести результат</summary><p>Нужны Python, NumPy, pandas, SciPy, openpyxl и Plotly. Из каталога отчёта выполнить по порядку <code>python upstream/prepare.py RAW CACHE</code>, <code>python predict.py CACHE .</code>, <code>python evaluate.py CACHE .</code>, <code>python verify.py CACHE .</code>, <code>python report.py</code>. RAW и CACHE — каталоги для исходных и промежуточных файлов. Приготовление данных доступно также из уже скачанных таблиц Figshare версии 1. В файле predictions.csv основной анализ отмечен drop_train_site=none, остальные строки — проверка чувствительности. Контроль прежних прогнозов, расчёт ошибок из исходов, уточнение численной сетки и независимое моделирование задокументированы в checks.json.</p></details></html>"""
(root/'report.html').write_text(page.replace('OVERVIEW',''.join(overview)).replace('HABITATS',''.join(environment)).replace('GRAPH',chart),encoding='utf-8')
