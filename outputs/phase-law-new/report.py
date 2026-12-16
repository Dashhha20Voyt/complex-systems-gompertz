"""Build a self-contained Russian-language report from the saved test results."""
from pathlib import Path
import hashlib
import json
import zipfile

import numpy as np
import pandas as pd
import plotly.graph_objects as go
from plotly.subplots import make_subplots
import plotly.io as pio

ROOT = Path(__file__).parent
LABEL = dict(bee='Медоносная пчела', plant='Арабидопсис', snail='Пресноводная улитка',
             bee_cross_project='Пчела, перенос между исследованиями')
SOURCE = {
    'Bee_Life_History_Traits_RSOS.csv': 'https://doi.org/10.5061/dryad.s7h44j154',
    'plaa018_suppl_supplementary_dataset_tables.xlsx': 'https://pmc.ncbi.nlm.nih.gov/articles/PMC7299267/#supplementary-material',
    'Auld Data.xlsx': 'https://doi.org/10.5061/dryad.vk5176r',
    'bmt.csv': 'https://raw.githubusercontent.com/vincentarelbundock/Rdatasets/master/csv/KMsurv/bmt.csv',
}


def graph(curves):
    fig = make_subplots(rows=1, cols=3, subplot_titles=[LABEL[x] for x in ('bee','plant','snail')],
                        horizontal_spacing=.065)
    colors = ['#162c34','#ba5522','#057863','#627bb1']
    names = ['Наблюдалось','Постоянные скорости','Длительности стадий','Донорское дожитие']
    for col,study in enumerate(('bee','plant','snail'),1):
        g = curves[curves.study.eq(study)]
        for field,color,name in zip(('observed','constant','renewal','donor'), colors, names):
            daily = (g[field]*g.n).groupby(g.day).sum()/g.groupby('day').n.sum()
            fig.add_trace(go.Scatter(x=[0]+daily.index.tolist(), y=[1]+daily.tolist(), name=name,
                mode='lines', line=dict(color=color, width=3 if field=='observed' else 2,
                dash='dot' if field=='donor' else 'solid'), legendgroup=field, showlegend=col==1,
                hovertemplate='%{x} дн. · %{y:.1%}<extra>%{fullData.name}</extra>'),row=1,col=col)
    fig.update_xaxes(title_text='Дни от начала отсчёта',showgrid=False)
    fig.update_yaxes(range=[0,1.02],tickformat='.0%',gridcolor='#e0e6e8')
    fig.update_layout(height=395,template='plotly_white',margin=dict(l=45,r=20,t=45,b=85),
                      legend=dict(orientation='h',y=-.25),font=dict(family='Arial',size=13))
    return pio.to_html(fig, include_plotlyjs=True, full_html=False,
                       config={'displayModeBar':False,'responsive':True})


def run():
    f = pd.read_csv(ROOT/'folds.csv',dtype={'block':str})
    curves = pd.read_csv(ROOT/'curves.csv',dtype={'block':str}).merge(
        pd.read_csv(ROOT/'bounds.csv',dtype={'block':str}), on=['study','block','day'],validate='one_to_one')
    curves = curves.merge(f[['study','block','n']],on=['study','block'],validate='many_to_one')
    summary = pd.read_csv(ROOT/'summary.csv')
    tables = []
    for _,r in summary.iterrows():
        cells = ''.join(f'<td>{x:.2f}</td>' for x in
                        100*r[['constant_mae','renewal_mae','donor_mae']].astype(float))
        tables.append(f'<tr><td>{LABEL[r.study]}</td><td>{r.n}</td><td>{r.blocks}</td>{cells}</tr>')
    limits = []
    for study,g in curves.groupby('study',sort=False):
        mid=(g.low+g.high)/2
        h=g[g.donor.between(.1,.9)]
        limits.append(dict(study=study,midpoint_mae=np.average(abs(mid-g.observed),weights=g.n),
            central_mean_width=np.average(h.high-h.low,weights=h.n),
            central_outside=np.average((h.observed<h.low-1e-10)|(h.observed>h.high+1e-10),weights=h.n)))
    pd.DataFrame(limits).to_csv(ROOT/'bound_summary.csv',index=False)
    checksums = {s:{'source':u,'sha256':hashlib.sha256((ROOT/s).read_bytes()).hexdigest()}
                 for s,u in SOURCE.items()}
    (ROOT/'sources.json').write_text(json.dumps(checksums,indent=2),encoding='utf-8')
    body = '''<!doctype html><html lang="ru"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>Стадии организма и кривая дожития</title><style>
body{font:17px/1.53 Arial,sans-serif;color:#142c34;max-width:1080px;margin:40px auto;padding:0 20px}
h1{font-size:2.1em;line-height:1.12}h2{font-size:1.34em;margin:28px 0 8px}p{margin:8px 0 13px}
table{border-collapse:collapse;font-variant-numeric:tabular-nums;width:100%}td,th{text-align:left;padding:7px;border-bottom:1px solid #d5dfe0}
.math{background:#edf5f2;padding:12px 15px;font-family:Georgia,serif;font-size:1.12em}a{color:#006e60}
.scroll{overflow:auto} small{color:#435b65}</style><main><h1>Стадии организма и кривая дожития</h1>
<p>Проверка прогноза по дате первого функционального перехода на индивидуальных наблюдениях растений и животных. Возраст измерен в днях. Параметры каждой проверочной группы рассчитаны по другим группам.</p>
<p>В общей модели надёжности p′(t) = p(t)Q(t,e), S(t) = p(t)1. Вектор-строка p содержит безусловные вероятности живых состояний, внедиагональные коэффициенты Q — интенсивности потерь, совместных отказов или восстановления, а дефицит суммы каждой строки задаёт интенсивность выхода в смерть. Такое замыкание требует, чтобы выбранное состояние и среда определяли дальнейшие переходы; при зависимости от предыстории её существенные признаки нужно включить в состояние. В опытах ниже наблюдалась одна смена стадии. По первой кладке или началу сбора корма невозможно независимо измерить ремонт органов или общие отказы частей.</p>
<h2>Закон и три измеримые интенсивности</h2>
<p>В исходной стадии α(a,e) — интенсивность первого перехода, β(a,e) — интенсивность смерти до него. После перехода в возрасте u интенсивность смерти равна γ(s|u,e), где s — прошедшее после перехода время. Условия среды e фиксируются. Смерть в любой стадии завершает наблюдение.</p>
<p class="math">S(t) = A(t) + ∫₀ᵗ A(u) α(u,e) G(t−u|u,e) du<br>
A(t) = exp[−∫₀ᵗ (α+β) du], &nbsp; G(s|u,e) = exp[−∫₀ˢ γ(v|u,e) dv].</p>
<p>Первое слагаемое — вероятность остаться живым до перехода. Во втором складываются вероятности перейти в возрасте u и прожить остаток срока. При дискретных осмотрах интеграл берётся по распределению моментов перехода. Формула точна для исчерпывающего учёта исходов. Биологическая гипотеза касается того, какие интенсивности сохраняются при переносе.</p>
<p>Если все три интенсивности постоянны, k = α+β и S(t) = exp(−kt) + α[exp(−γt)−exp(−kt)]/(k−γ). При k = γ второе слагаемое равно αt exp(−kt). Каждая оценка равна числу соответствующих событий у доноров, делённому на суммарное время под риском в исходной стадии события. В модели отдельные особи имеют одну и ту же интенсивность внутри стадии.</p>
<p>При α &gt; 0 и общей исходной стадии риск растёт при γ &gt; β, постоянен при γ = β и снижается при γ &lt; β. Действительно, если z — доля второй стадии среди живых, то μ = β+(γ−β)z и z′ = (1−z)[α+(β−γ)z]. Решение из z(0)=0 возрастает до первого равновесия. Этот критерий относится к модели постоянных интенсивностей.</p>
<h2>Проверка на отложенных группах</h2>
<p>Гибкая версия берёт у доноров распределение времени до перехода или смерти и распределение остатка жизни после перехода. Последнее переносится независимо от возраста перехода в пределах условий среды. Произведение распределений рассчитано по всем допустимым парам наблюдений доноров. Простой эталон — эмпирическое дожитие тех же доноров. Дата будущего перехода проверяемой особи не использовалась.</p>
<div class="scroll"><table><thead><tr><th>Набор</th><th>Особей</th><th>Групп</th><th>Постоянные скорости</th><th>Длительности стадий</th><th>Донорское дожитие</th></tr></thead><tbody>''' + ''.join(tables) + '''</tbody></table></div>
<p><small>Средняя абсолютная ошибка дожития в процентных пунктах. Сначала сравнивались прогноз и наблюдаемая доля внутри каждой отложенной группы в каждый день. При объединении групп вес равен числу особей. Горизонты — 42, 210 и 365 дней. Последняя строка использует тех же пчёл с другим разбиением. Файл summary.csv также содержит среднюю индивидуальную ошибку Брайера.</small></p>''' + graph(curves) + '''
<p><small>Для рисунка кривые объединены с весами численности. Ошибки в таблице вычислены до объединения, поэтому на рисунке отклонения отдельных групп могут компенсироваться.</small></p>
<h2>Что именно наблюдали</h2>
<p><b>Apis mellifera.</b> Начало сбора корма и возраст последнего зарегистрированного выхода. Включены 3374 рабочие пчелы с зарегистрированным выходом и возвращением. В исходном исследовании это около 89% помеченных особей. Последний выход — приближение к возрасту гибели. Откладывали улей целиком, сравнивали внутри проекта и месяца введения. В дополнительной проверке переносили прогноз между разными регионами и годами, сопоставляя месяц. Часть эффекта площадки в таком переносе остаётся. <a href="https://doi.org/10.1098/rsos.200998">Prado и соавт.</a></p>
<p><b>Arabidopsis thaliana.</b> Начало отсчёта — посев, переход — первый раскрывшийся цветок, исход — увядание всех вегетативных и репродуктивных частей. Откладывали всю партию одного срока посева. Линию и температурный режим теплицы сопоставляли между партиями. Посев в разные недели меняет и календарную историю среды. Все 320 растений таблицы достигли цветения. <a href="https://doi.org/10.1093/aobpla/plaa018">Miryeganeh</a></p>
<p><b>Physa acuta.</b> Первая кладка и зарегистрированная смерть. В открытой таблице все 336 улиток размножались. Поэтому дожитие условно по включению в эту выборку; оценить смертность до первой кладки во всей популяции по ней нельзя. Откладывали целую семью, рацион и режим спаривания совпадали с донорскими. <a href="https://doi.org/10.1002/ece3.4689">Auld</a></p>
<h2>Дополнительная проверка физиологического восстановления</h2>
<p>В независимом наборе BMT четырёх центров переходом служила зарегистрированная нормализация тромбоцитов после трансплантации костного мозга; исход — смерть от любой причины. Расчёт проведён отдельно от трёх основных опытов. Прогноз на 100 дней строился по другим центрам при совпадении группы лейкоза и профилактики метотрексатом. Из 137 пациентов для 116 нашлась сопоставимая обучающая группа. До 100-го дня цензурирования не было. Суммарная ошибка по дням и центрам составила 8,19 п.п. у модели трёх скоростей и 9,26 п.п. у эмпирического эталона. В отдельных центрах конечный прогноз сильно расходился с результатом: 89,3% против 58,8% в центре 2 и 59,5% против 87,0% в центре 3. Срок отсчитывался от операции. Это тест восстановления конкретной функции, а не наблюдение естественного старения человека. <a href="https://search.r-project.org/CRAN/refmans/SemiCompRisks/html/BMT.html">Описание данных</a>. Числа по центрам сохранены в recovery_centers.csv.</p>
<h2>Что ограничивает точность</h2>
<p>Пусть все проходят переход и времена до и после независимо измерены как маргинальные распределения: каждое принимает значения 1 и 3 дня с равными вероятностями. Если ранний переход всегда сочетается с коротким остатком жизни, общая жизнь длится 2 или 6 дней. Если ранний переход всегда сочетается с длинным остатком, все живут 4 дня. В возрасте 3 дня дожитие равно соответственно 50% и 100%. Средние скорости и оба маргинальных распределения при этом совпадают.</p>
<p>При известных переносимых маргинальных распределениях можно ограничить S(t), разрешив все возможные сочетания длительностей двух стадий. При равных весах наблюдений это минимум и максимум доли сумм, больших t, по перестановкам вторых длительностей. Для особей с исходом до перехода учитывается их наблюдаемое распределение. На днях, когда донорское дожитие составляло от 10% до 90%, средняя ширина получившихся полос была 12,9 п.п. у пчёл, 30,1 у арабидопсиса и 24,4 у улиток. Это неопределённость от неизвестной зависимости при фиксированных донорских распределениях. Выборочная погрешность и сдвиг среды могут вывести наблюдения новой группы за полосу. Расчёт приведён в bounds.py и bounds.csv.</p>
<p>Три константы дают численный прогноз и критерий направления риска в своём классе. Во всех трёх основных проверках гибкая модель дала меньшую ошибку, а результаты простого переноса дожития были близки или лучше. Интенсивности смерти оценены по исходам доноров. Опыты не устанавливают единый механизм гибели или универсальные численные константы для живых организмов.</p></main></html>'''
    (ROOT/'report.html').write_text(body,encoding='utf-8')
    with zipfile.ZipFile(ROOT/'phase-law.zip','w',zipfile.ZIP_DEFLATED) as z:
        for item in sorted(ROOT.iterdir()):
            if item.is_file() and item.suffix.lower() in {'.py','.txt','.csv','.xlsx','.html','.json'}:
                z.write(item,item.name)


if __name__ == '__main__':
    run()
