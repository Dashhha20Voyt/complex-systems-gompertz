"""Prepare the revised report with structural universality and its finite-state boundary."""
import json
import pathlib
import shutil

ROOT = pathlib.Path(__file__).resolve().parents[1]
OLD = ROOT/'outputs'/'gompertz-technical-report'
NEW = ROOT/'outputs'/'gompertz-universality-v2'
NEW.mkdir(exist_ok=True)
manifest=json.loads((OLD/'sources.json').read_text(encoding='utf-8'))
manifest['scope']='All three supplied PDFs and 17 selected sources; structural network mechanism, bounded-rate obstruction, and explicitly conditional universality.'
manifest['sources'].extend([
    {'id':15,'authors':'Jones, O. R. et al.','year':2014,
     'title':'Diversity of ageing across the tree of life','journal':'Nature 505, 169–173',
     'doi':'10.1038/nature12789','url':'https://www.nature.com/articles/nature12789',
     'locator':'Abstract and reported diversity of age-specific mortality trajectories',
     'summary_ru':'В сравнении биологических видов описаны возрастающие, постоянные, убывающие и другие возрастные траектории смертности.',
     'qualification_ru':'Описательные межвидовые данные ограничивают всеобщую формулировку, но не идентифицируют механизм. Полный исходный массив и приложения здесь не переанализировались; основной полный текст не был успешно загружен.',
     'assessment':'Primary publisher/PubMed metadata and indexed abstract; attempted full primary PDF retrieval unsuccessful.'},
    {'id':16,'authors':'Sontag, E. D.','year':2024,
     'title':'A concept of antifragility for dynamical systems','journal':'arXiv:2410.17953, revision v2',
     'doi':'10.48550/arXiv.2410.17953','url':'https://sontaglab.org/FTPDIR/2024_11_fragility_sontag_arxiv.pdf',
     'locator':'Section 2, PDF pp. 7–8, Eqs. (5)–(6)',
     'summary_ru':'Для неприводимой матрицы Метцлера ведущая положительная собственная проекция определяет экспоненциальную асимптотику положительных линейных наблюдаемых.',
     'qualification_ru':'Использован только спектральный факт; прикладная тема статьи — антихрупкость, а не вывод смертности. Знак ведущего значения может быть любым. Спектральная теорема в новом Lean-модуле не доказывается.',
     'assessment':'Primary author PDF and arXiv metadata; positive-systems derivation read.'},
    {'id':17,'authors':'Albrecher, H.; Bladt, M.; Bladt, M.; Yslas, J.','year':2022,
     'title':'Mortality modeling and regression with matrix distributions','journal':'arXiv:2011.03219, revision v5',
     'doi':'10.48550/arXiv.2011.03219','url':'https://arxiv.org/html/2011.03219v5',
     'locator':'Introduction and Section 2, homogeneous versus inhomogeneous phase-type models',
     'summary_ru':'Различаются однородные фазовые распределения с экспоненциально убывающим хвостом и неоднородные фазовые модели, позволяющие моделировать иные возрастные риски.',
     'qualification_ru':'Это источник о моделировании распределений, а не доказательство всеобщего механизма старения. Новая теорема об ограниченности риска отдельно выведена в записке и Lean.',
     'assessment':'Primary author full preprint HTML; relevant PH/IPH definitions and introductory tail statement read.'}
])
(NEW/'sources.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2),encoding='utf-8')

source=(ROOT/'work'/'build_gompertz_report.py').read_text(encoding='utf-8')
source=source.replace("OUT = ROOT / 'outputs' / 'gompertz-technical-report'",
                      "OUT = ROOT / 'outputs' / 'gompertz-universality-v2'")
source=source.replace("TMP = ROOT / 'tmp' / 'pdfs' / 'gompertz-review'",
                      "TMP = ROOT / 'tmp' / 'pdfs' / 'gompertz-universality-v2'")
source=source.replace("OUT.mkdir(parents=True, exist_ok=True)",
                      "OUT.mkdir(parents=True, exist_ok=True)\nTMP.mkdir(parents=True, exist_ok=True)")
source=source.replace('gompertz-short-technical-report.ru','gompertz-universality-report.ru')
source=source.replace('Это целевой нарративный обзор 14 работ','Это целевой нарративный обзор 17 источников')
source=source.replace("if s['id'] in (8,13):","if s['id'] in (8,13):")
source=source.replace("for name in ['FirstPassageGompertz.lean','verification.log','lakefile.toml','lean-toolchain']:",
                      "for name in ['FirstPassageGompertz.lean','lakefile.toml','lean-toolchain']:")
source=source.replace("source_hash = hashlib.sha256((formal/'FirstPassageGompertz.lean').read_bytes()).hexdigest()",
    "shutil.copy2(ROOT/'outputs'/'lean-fpt'/'verification.log', formal/'core-verification.log')\n"
    "source_hash = hashlib.sha256((formal/'FirstPassageGompertz.lean').read_bytes()).hexdigest()")
source=source.replace("assert '[14]' in texts[-1]","assert '[17]' in texts[-1]")

extension = r'''
# Revision: insert the two missing structural arguments before the article summaries.
old_pages = pages[:]
pages = []
b = page('2. Почему разные сети дают одну экспоненту')
p(b, 'Недостаточно назвать систему сложной: нужно выделить динамическое свойство, '
     'которое переживает изменение деталей. Такое свойство даёт линейная положительная '
     'обратная связь до насыщения. Пусть вектор <i>x</i>(<i>t</i>) описывает '
     'детерминированный предел активности повреждений разных типов, а <i>r</i> — '
     'взвешенную частоту потенциально летальных событий:')
eq(b, r'x^{\prime}=Bx,\qquad r=w^{\mathsf{T}}x,\qquad '
      r'w^{\mathsf{T}}B=bw^{\mathsf{T}},\qquad b>0.', 'N1', 16)
p(b, '<b>Точная теорема для класса сетей.</b> При '
     '<i>A</i>=<i>w</i><sup>T</sup><i>x</i>(0)&gt;0 конечное суммирование даёт')
eq(b, r'r^{\prime}=w^{\mathsf{T}}Bx=br\quad\Longrightarrow\quad '
      r'r(t)=Ae^{bt}.','N2',16)
p(b, 'Размер сети, топология и матрица взаимодействий не фиксированы. Условие '
     'собственной проекции позволяет вывести рост активности, не задавая форму '
     'распределения времени смерти. Если <i>r</i> — обычная сумма координат, '
     'достаточно одинаковой суммы элементов каждого столбца <i>B</i>. Например, '
     '<i>B</i>=<i>bI</i>+<i>L</i>, где <i>L</i> — произвольное консервативное '
     'смешивание типов. Эта точная часть проверена Lean.')
h(b, 'Почему точное совпадение весов можно ослабить')
p(b, 'Для неприводимой матрицы Метцлера — связанной сети с неотрицательными '
     'внедиагональными элементами — теория Перрона–Фробениуса выделяет одну '
     'ведущую действительную моду. После затухания остальных мод любая положительная '
     'линейная наблюдаемая активность имеет вид '
     '<i>r</i>(<i>t</i>)=exp(<i>bt</i>)[<i>C</i>+<i>ρ</i>(<i>t</i>)], '
     '<i>ρ</i>(<i>t</i>)→0 [16]. Различия деталей остаются в темпе, амплитуде и '
     'переходном режиме. Это причина повторения экспоненты в разных моделях; '
     'ведущий темп всё ещё должен быть положительным.')
p(b, 'Спектральная теорема используется как стандартный результат, а не объявляется '
     'проверенной новым Lean-кодом. Для физических весов, не совпадающих с собственной '
     'проекцией, вывод приближённый: переходный режим должен завершиться раньше '
     'насыщения. Большое число компонентов само этого не гарантирует.')
h(b, 'От активности к смертности')
p(b, 'При независимых редких летальных метках и самоусреднении накопленного числа '
     'возможностей теорема раздела 5 даёт <i>S</i>=exp(−∫<i>r</i>). '
     'Поэтому первая экспонента возникает из усиления сетевой активности, '
     'вторая — из отсутствия редкого смертельного события. Сетевой переход '
     'к Гомперцу с явно указанными гипотезами проверен Lean.')
p(b, '<b>Проверяемые условия:</b> растущая доминирующая мода; связь наблюдаемой '
     'активности с летальными событиями; независимое редкое маркирование; '
     'самоусреднение; возрастной интервал до насыщения. Эти свойства нужно '
     'обосновать для системы, а не выводить из слова «сложная».')

b = page('3. Почему этот режим не охватывает все системы')
h(b, 'Общее препятствие для конечных автономных сетей')
p(b, 'Пусть произвольная однородная марковская сеть имеет конечное множество живых '
     'состояний. В состоянии <i>i</i> суммарная скорость перехода в смерть равна '
     'конечному числу <i>d</i><sub>i</sub>. Сложные зависимости, каскады и ремонты '
     'могут быть включены во все остальные переходы. Среди выживших вероятность '
     'состояния <i>i</i> равна <i>p</i><sub>i</sub>(<i>t</i>). Тогда')
eq(b, r'h(t)=\sum_i p_i(t)d_i\leq R:=\max_i d_i<\infty,\qquad '
      r'\sum_i p_i(t)=1.', 'F1',16)
p(b, '<b>Доказательство.</b> Условно на состоянии <i>i</i> вероятность смерти '
     'за малый интервал <i>dt</i> равна <i>d</i><sub>i</sub><i>dt</i>+<i>o</i>(<i>dt</i>). '
     'Усредняем по состояниям среди выживших. Получается выпуклая комбинация '
     'конечного набора скоростей, поэтому риск ограничен. А '
     '<i>Ae</i><sup><i>bt</i></sup> при <i>A</i>,<i>b</i>&gt;0 неограничен. '
     'Их равенство для всех возрастов невозможно. Ограниченность и это '
     'несовпадение проверены Lean без отдельно постулированного верхнего предела.')
p(b, 'Аргумент действует и для сети из миллиона взаимодействующих бинарных '
     'компонентов с огромным, но конечным числом состояний. Поэтому точный '
     'глобальный Гомперц не является необходимым следствием сложности. '
     'Различие однородных и неоднородных фазовых моделей обсуждается в [17]. '
     'В межвидовых данных также встречаются постоянные и убывающие '
     'траектории смертности [15].')
h(b, 'Что тогда может быть универсальным')
p(b, 'Промежуточный режим возникает после выделения растущей моды и до насыщения. '
     'Если риск на [0,<i>T</i>] в точности равен <i>Ae</i><sup><i>bt</i></sup>, '
     'то ограниченность требует <i>T</i>≤log(<i>R</i>/<i>A</i>)/<i>b</i> '
     'при <i>R</i>≥<i>A</i>. Эта граница необходима, но сама не обеспечивает '
     'Гомперца внутри окна.')
h(b, 'Устойчивость к отклонению от линейного роста')
p(b, 'При <i>r</i>(0)=<i>A</i>&gt;0 и '
     '(<i>b</i>−<i>δ</i>)<i>r</i>≤<i>r′</i>≤(<i>b</i>+<i>δ</i>)<i>r</i> '
     'интегрирующие множители дают проверенные Lean границы')
eq(b, r'Ae^{(b-\delta)t}\leq r(t)\leq Ae^{(b+\delta)t}.','F2',17)
p(b, 'Если <i>b</i>&gt;<i>δ</i>≥0 и <i>S</i>=exp(−∫<i>r</i>), интегрирование '
     'ограничивает выживаемость двумя гомперцевскими кривыми с темпами '
     '<i>b</i>−<i>δ</i> и <i>b</i>+<i>δ</i>. Это количественный смысл '
     '«приблизительно одного класса». Для конечного числа компонентов '
     'точное предельное распределение и поздний хвост могут быть другими.')

extra_pages = pages[:]
pages = [old_pages[0]] + extra_pages + old_pages[1:]
for pg in old_pages[1:-1]:
    prefix, rest = pg['title'].split('. ',1)
    pg['title'] = str(int(prefix)+2)+'. '+rest

# Correct cross-references after insertion, without touching source citation numbers.
number_map={1:1,2:2,3:3,4:8,5:9,6:10,7:11,8:12,9:13}
for pg in old_pages:
    for block in pg['blocks']:
        if block['kind']=='eq' and block.get('number'):
            block['number']=number_map[block['number']]
        if block['kind']=='text':
            import re
            block['text']=re.sub(r'\(([1-9])\)',lambda m:'('+str(number_map[int(m.group(1))])+')',block['text'])
for pg in extra_pages:
    for block in pg['blocks']:
        if block['kind']=='eq':
            block['number']={'N1':4,'N2':5,'F1':6,'F2':7}[block['number']]

# Explain the revised scope and the new formal results in the opening and closing.
old_pages[0]['blocks'][1]['text'] = (
    '<b>Аннотация.</b> Почему разные системы дают похожее старение, хотя их '
    'компоненты устроены по-разному? В несатурированном режиме положительная '
    'обратная связь и одна растущая доминирующая мода создают экспоненциальную '
    'активность. Редкие независимые летальные события превращают её в закон '
    'Гомперца при самоусреднении. Доказаны точная сетевая версия и оценки '
    'устойчивости. Одновременно доказано, что любая конечная однородная '
    'марковская сеть с конечными скоростями исключает глобальный растущий '
    'Гомперц. Значит, обоснованный общий результат — класс промежуточных '
    'режимов, а не закон для всех сложных систем. Сопоставлены три приложенные '
    'статьи и выбранные источники по механизмам и ограничениям.')
for block in old_pages[-1]['blocks']:
    if block['kind']=='text' and block['text'].startswith('Аналитическое ядро'):
        block['text'] = ('Предыдущее аналитическое ядро проверено Lean 4.24.0 / '
            'mathlib 4.24.0. В этой версии дополнительно проверены сетевая '
            'собственная проекция, вывод Гомперца, невозможность глобального '
            'Гомперца для конечной смеси скоростей и экспоненциальные границы '
            'возмущённого роста. Без sorry и пользовательских аксиом. '
            'Перрон–Фробениус, траекторное построение CTMC, физическая '
            'применимость и эмпирические данные не входят в эту проверку. '
            'Новый код и журналы находятся в архиве.')
    if block['kind']=='text' and block['text'].startswith('Подготовка обзора:'):
        block['text']=block['text'].replace('навык literature-review',
            'навыки literature-review и scientific-critical-thinking')

'''
source=source.replace('def make_regime_figure():',extension+'\ndef make_regime_figure():')
source=source.replace("'report_formula_numbers':list(range(1,10))", "'report_formula_numbers':list(range(1,14))")
(ROOT/'work'/'build_universality_report.py').write_text(source,encoding='utf-8')
print('Prepared revised report builder and',len(manifest['sources']),'source records.')
