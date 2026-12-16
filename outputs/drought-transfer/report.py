"""Generate a self-contained HTML report from the frozen analysis. python report.py OUT"""
import sys
from pathlib import Path
import pandas as pd
import plotly.graph_objects as go
from plotly.offline import get_plotlyjs


def number(x,places=4):
    return f'{x:.{places}f}'.replace('.',',').replace('-','−')


def plot(figure,title,div_id,height):
    figure.update_layout(template='simple_white',font=dict(family='Arial',color='#233b37',size=13),
                         margin=dict(l=76,r=24,t=26,b=60),height=height,
                         paper_bgcolor='#ffffff',plot_bgcolor='#ffffff',hoverlabel=dict(namelength=-1))
    return '<figure><h3>'+title+'</h3>'+figure.to_html(full_html=False,include_plotlyjs=False,
                        config={'displayModeBar':False,'responsive':True},div_id=div_id)+'</figure>'


def main(out):
    s=pd.read_csv(out/'scores.csv')
    primary=s.query("part=='external' and mode=='map_climate' and minimum_source_sites==1").iloc[0]
    ss=pd.read_csv(out/'site_scores.csv').query("part=='external' and mode=='map_climate'").sort_values('gain3')
    sites=pd.read_csv(out/'site_registry.csv').set_index('site')
    field=go.Figure(go.Bar(x=ss.gain3,y=ss.site,orientation='h',
            marker_color=['#a44b32' if v<0 else '#277b70' for v in ss.gain3],
            customdata=ss[['known','events']].to_numpy(),
            hovertemplate='%{y}<br>Изменение ошибки %{x:.4f}<br>Эпизодов с исходом %{customdata[0]}<br>Лет %{customdata[1]}<extra></extra>'))
    field.update_xaxes(title='Ошибка базовой модели минус ошибка с критерием',zeroline=True,zerolinecolor='#364c49')
    drought=go.Figure()
    m=pd.read_csv(out/'monthly_spei3.csv',parse_dates=['month'])
    m=m[m.site.eq('YPZ')]
    for year,color in [(1969,'#a44b32'),(1979,'#277b70')]:
        sel=m[m.month.dt.year.between(year-1,year+1)]
        offsets=(sel.month.dt.year-year)*12+sel.month.dt.month-6
        drought.add_scatter(x=offsets,y=sel.spei3,mode='lines+markers',name=str(year),
            customdata=sel.month.dt.strftime('%m.%Y'),line=dict(color=color),marker=dict(size=4),
            hovertemplate='%{customdata}<br>SPEI-3 %{y:.2f}<extra></extra>')
    drought.update_xaxes(tickvals=[-12,-6,0,6,12,18],ticktext=['−12','−6','0','+6','+12','+18'],
                         title='Месяцы от июня рассматриваемого года')
    drought.update_yaxes(title='SPEI-3')
    drought.add_hline(y=-1,line_color='#777',line_dash='dot')
    drought.add_vline(x=0,line_color='#aaa',line_dash='dot')
    drought.update_layout(legend=dict(x=0,y=1.09,orientation='h'))
    name={'pine':'Сосна, целиком отложенные площадки','original':'Тсуга, площадки работы Su','external':'Тсуга, новые площадки NOAA'}
    rows=''
    for part in ['pine','original','external']:
        for mode,ns in ([('map_climate',1),('climate',1),('climate',2),('map_climate',2)] if part=='external' else [('map_climate',1)]):
            z=s[(s.part==part)&(s['mode']==mode)&(s.minimum_source_sites==ns)].iloc[0]
            strata='климат и породы' if mode=='map_climate' else 'климат'
            rule='' if ns==1 else ', ≥2 площадок сосны'
            metrics=''.join('<td>'+('—' if pd.isna(z[k]) else number(z[k]))+'</td>' for k in ['err_freq3','err_base3','err_tail3','gain3'])
            rows+=f'<tr><td>{name[part]}<small>{strata}{rule}</small></td><td>{int(z.known)} / {int(z.forecast)} / {int(z.eligible)}</td>{metrics}</tr>'
    a=pd.read_csv(out/'annual_climate.csv')
    two=a[a.site.eq('YPZ')&a.year.isin([1969,1979])].sort_values('year')
    hist=''.join(f'<tr><td>{t.year}</td><td>{number(t.june,2)}</td><td>{number(t.ante,2)}</td><td>{number(t.year_average,2)}</td><td>{t.months_dry}</td></tr>' for t in two.itertuples())
    report='''<!doctype html><html lang="ru"><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>Перенос прогноза отказа прироста с сосны на тсугу</title>
<style>*{box-sizing:border-box}body{margin:0;color:#233b37;background:white;font:17px/1.53 system-ui,Arial,sans-serif}main{max-width:980px;margin:0 auto;padding:36px 26px 56px}h1{font-size:clamp(32px,5.3vw,54px);max-width:850px;line-height:1.04;letter-spacing:-.04em;margin:12px 0 22px}h2{font-size:26px;margin:35px 0 8px;line-height:1.15}h3{font-size:19px;margin:18px 0 4px}p{margin:9px 0 15px}p.lead{font-size:21px;max-width:850px}small{display:block;color:#54635d}figure{margin:24px 0 7px}.scroll{overflow:auto}table{border-collapse:collapse;font-size:15px;width:100%;margin:12px 0}td,th{padding:9px 8px;text-align:right;vertical-align:top;border-bottom:1px solid #d5dfd9}td:first-child,th:first-child{text-align:left}th{background:#edf4f0}a{color:#17665b}details{margin:20px 0}summary{font-weight:650;cursor:pointer}.caption{font-size:15px;color:#52635d}code{overflow-wrap:anywhere} @media(max-width:600px){main{padding:18px 12px}table{min-width:540px}}</style>
<body><main><h1>Можно ли по сосне предсказать отказ прироста тсуги после засухи?</h1>
<p class="lead">На 17 новых площадках базовый прогноз превзошёл среднюю частоту отказа сосен. Добавление пятого критерия увеличило ошибку. В основном сравнении все подходящие сосны происходили с одной площадки, поэтому проверить воспроизводимость оценки крупных потерь между исходными лесами не удалось.</p>
<h2>Что считали отказом</h2>
<p>Для каждого дерева приняли среднюю ширину четырёх колец перед засухой за 100%. В конце года засухи отобрали деревья с приростом между 50% и 90% этой величины. Прогнозировали, упадёт ли прирост до 50% или ниже за три года раньше, чем восстановится до 90% или выше. Измерения годовые. Достижение нижней границы служит показателем отказа прироста. Физиологический запас воды, смерть дерева и её причина в этом тесте не измерены.</p>
<p>Данные для обучения — 283 эпизода у 119 сосен <i>Pinus fenzeliana</i> subsp. <i>kwangtungensis</i> с пяти площадок. Для проверки переноса отобраны 17 серий <i>Tsuga dumosa</i> в Китае, Бутане и Непале. До ближайшей исходной площадки от 98 до 1 556 км. Новая выборка включает 605 эпизодов 1951–2011 годов. Наблюдения на одном дереве разделены более чем тремя годами. <a href="https://www.nature.com/articles/s41467-026-76754-3">Su и соавторы</a> · <a href="https://www.ncei.noaa.gov/products/paleoclimatology/tree-ring">NOAA ITRDB</a>.</p>
<h2>Какие засухи сравнимы</h2>
<p>Индекс SPEI-3 описывает отклонение водного баланса за три месяца от климатической нормы данной ячейки. Единый отбор по календарю 1950–2015 годов требует июньский SPEI-3 ≤ −1 и значение выше −1 в предыдущем июне. Сосну и тсугу сопоставляли по двум признакам — тяжести засухи в июне и средней величине отрицательных отклонений за 12 месяцев перед ним. Допуск по каждому признаку равен 0,5 в единицах SPEI. Дополнительно совпадали возрастная группа по доступным кольцам и категория пород на карте WOKAM. <a href="https://developers.google.com/earth-engine/datasets/catalog/CSIC_SPEI_2_11">SPEIbase 2.11</a> · <a href="https://doi.org/10.1007/s10040-020-02139-5">Методика WOKAM</a>.</p>
<p>На прежней площадке YPZ два года с разным исходом имели разные истории. В прежней выборке Su после 1969 года отказ зарегистрирован у 11 из 14 деревьев, после 1979 года — у 0 из 6. В 1969 году засушливее оказался год в среднем, в 1979-м — период, закончившийся в июне. В обоих годах пять месяцев с SPEI-3 ≤ −1. По единому июньскому правилу в новый тест попал 1979 год. Причину различия между 11/14 и 0/6 по этим наблюдениям установить нельзя.</p>
<div class="scroll"><table><thead><tr><th>YPZ</th><th>SPEI-3 в июне</th><th>Дефицит за 12 предыдущих месяцев</th><th>Средний SPEI-3 за год</th><th>Сухих месяцев</th></tr></thead><tbody>HISTORY</tbody></table></div>
PLOTCLIMATE
<h2>Что дал пятый критерий</h2>
<p>В базовой модели величину очередного годового изменения описывают средние потери и среднее восстановление у сопоставимых сосен. Пятый критерий заменяет расчётную вероятность пересечь нижнюю границу за год наблюдаемой долей таких больших потерь у сосен. Для обеих моделей использованы одни и те же погодные аналоги и одинаковые веса. Параметры на тсуге не оценивали. Прогнозы сохранили до объединения с её исходами.</p>
<div class="scroll"><table><thead><tr><th>Проверка</th><th>Известен исход / прогноз / всего</th><th>Частота у сосны</th><th>Базовая модель</th><th>С критерием</th><th>Выигрыш критерия</th></tr></thead><tbody>ROWS</tbody></table></div>
<p class="caption">Три столбца ошибок показывают средний квадрат разности между вероятностью и исходом 0 или 1, оценку Бриера. Меньшая ошибка лучше. Положительный выигрыш означает снижение ошибки при добавлении критерия. Веса одинаковы сначала у деревьев внутри площадки и года, затем у лет внутри площадки, затем у площадок.</p>
<p>В основном внешнем сравнении известны исходы 522 эпизодов у 234 деревьев в 97 сочетаниях площадки и года. Случилось 73 отказа. С учётом весов доля отказов равна 11,4%. Базовая модель ожидала 16,0%, модель с критерием — 12,6%. Более точное среднее сочеталось с худшими вероятностями по отдельным эпизодам. В дополнительной проверке на тех же эпизодах присвоение каждому дереву среднего базового прогноза для его площадки и года снизило ошибку ещё на 0,0017. Это среднее вычислено только из прогнозов. Преимущество перед единой частотой у сосен само по себе недостаточно, чтобы утверждать точное различение деревьев одного леса после одной засухи.</p>
PLOTSITES
<p class="caption">Шесть площадок из семнадцати получили положительный выигрыш. В NEPA016 известен исход одного подходящего эпизода. Наведите указатель на полосу, чтобы увидеть количество наблюдений.</p>
<h2>Насколько устойчив вывод</h2>
<p>После исключения любой одной площадки выигрыш оставался отрицательным, от −0,0061 до −0,0035. При последовательном исключении каждой из трёх стран — от −0,0071 до −0,0024. Для 26 прогнозов отсутствовал трёхлетний исход. Даже если для каждого выбрать исход, наиболее выгодный пятому критерию, выигрыш остаётся отрицательным (−0,0033). Этот расчёт относится к 548 эпизодам, получившим прогноз. Для ещё 57 эпизодов не хватило аналогов.</p>
<p>Семнадцать новых площадок занимают 11 климатических ячеек. Интервал от −0,0104 до −0,0001 получен повторной выборкой этих ячеек (12 000 повторов) при фиксированном обучении. По основной карте все допустимые аналоги приходятся на площадку SHS. Для отдельного прогноза доступны 2–6 её засух и 5–14 деревьев. При обязательных двух площадках сосны в той же категории пород прогнозов нет. При снятии условия по породам и сохранении двух площадок сосны доступны 560 известных исходов, выигрыш равен −0,0062.</p>
<p>Карта WOKAM и полевые описания расходятся на трёх из десяти исходных площадок, в том числе на YPZ. На SHS категория карты меняется при смещении координат примерно на 5 км. На всех 17 внешних площадках карта не отмечает выход карстующихся пород. Локальная геология и влажность корнеобитаемого слоя там независимо не подтверждены. Одинаковое отклонение от местной климатической нормы также допускает разные абсолютные осадки и доступность воды. Такие данные позволяют проверить перенос данного прогноза в пределах измеренной среды. Общий механизм смертности видов остаётся открытым.</p>
<details><summary>Математика, отбор и воспроизводимость</summary>
<p>Пусть x — относительный прирост и r = x − 0,5 — расстояние до отказа. Обозначим через a и b взвешенные средние положительных частей потери и восстановления. Базовое приращение имеет распределение разности независимых экспоненциальных величин с масштабами восстановления b + √(ab) и потери a + √(ab). Односторонние случаи определены по пределу. Эмпирическая однолетняя вероятность равна сумме весов наблюдавшихся приращений Δ с Δ ≤ −r. После изменения вероятности отказа остальные исходы годового шага нормируются пропорционально, сохраняя их условное распределение. Трёхлетняя вероятность получена последовательным применением этого правила до первого пересечения порогов.</p>
<p>Из сосновых эпизодов извлечены 503 годовых перехода до первого наблюдаемого выхода или пропуска. Каждая обучающая пара площадка–год имеет одинаковый суммарный вес. Требуются ≥2 таких пар и ≥2 дерева. Начальный резерв входит в прогноз через текущий x. Классы возраста &lt;60 и ≥60 лет определены по самому раннему доступному кольцу. Керны объединены по обозначению дерева, 18 неоднозначных серий исключены. Будущая ширина кольца считается известной при наличии всех кернов, вошедших в начальную оценку. Конец ряда и пропуск до решения оставляют исход неизвестным. Проверка пространственная и ретроспективная. Для ранних эпизодов доступны обучающие записи сосны из более поздних календарных лет. Будущая погода конкретной проверочной засухи в признаки не входит. Веса возрастных групп, погода после засухи и выбор деревьев для архивных кернов могут различаться между лесами.</p>
<p>Численный расчёт повторён на более мелкой сетке для 48 прогнозов. Максимальное расхождение вероятностей меньше 0,000002. Основной выигрыш проверен отдельным суммированием. В архиве сохранены протокол до оценки ошибок, входные таблицы, прогнозы с контрольной суммой, наблюдения, реестр станций NOAA с авторами и DOI, помесячная история и код. <a href="https://doi.org/10.6084/m9.figshare.29880725">Данные Su и соавторов</a> · <a href="https://doi.org/10.25921/pnq1-3p93">Пример архивной серии тсуги</a>.</p></details>
</main></body></html>'''
    report=report.replace('HISTORY',hist).replace('ROWS',rows).replace('PLOTCLIMATE',plot(drought,'Ход засухи на YPZ за три года','climate',320)).replace('PLOTSITES',plot(field,'Как изменялась ошибка на новых площадках тсуги','sites',490))
    report=report.replace('</style>','figure{min-width:0;max-width:100%;overflow:hidden}.js-plotly-plot{max-width:100%}</style>',1)
    report=report.replace('</title>','</title><script>'+get_plotlyjs()+'</script>',1)
    (out/'report.html').write_text(report,encoding='utf-8')


if __name__=='__main__':main(Path(sys.argv[1]))
