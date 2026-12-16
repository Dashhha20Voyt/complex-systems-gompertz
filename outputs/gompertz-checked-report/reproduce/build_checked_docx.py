"""Create a compact proof report with native Word equations and an audit ledger."""
import copy,datetime,hashlib,json,pathlib,re,sys,zipfile
ROOT=pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'work'/'gompertz-docx-deps'))
sys.stdout.reconfigure(encoding='utf-8')
from docx import Document
from docx.shared import Inches,Pt,RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from lxml import etree
import latex2mathml.converter,mathml2omml

OUT=ROOT/'outputs'/'gompertz-checked-report';OUT.mkdir(parents=True,exist_ok=True)
DOCX=OUT/'gompertz-checked-report.ru.docx'
MATH_NS='http://schemas.openxmlformats.org/officeDocument/2006/math'
pages=[]
def page(title,*blocks):pages.append({'title':title,'blocks':list(blocks)})
def p(text):return {'kind':'p','text':text}
def eq(text):return {'kind':'eq','text':text}
def sub(text):return {'kind':'sub','text':text}
def small(text):return {'kind':'small','text':text}

page('Закон Гомпертца и время первого достижения отказа',
 small('Краткий отчёт с повторной проверкой доказательств     26 ноября 2026'),
 p('Основной вывод. Гомпертц получается для определённых механизмов усиления повреждений и первого достижения отказа. Универсальный закон для всех сложных систем неверен. Ниже сведены основные доказательства из обсуждения, уточнены их гипотезы и разделены формальная и аналитическая проверки.'),
 p('Обозначения. $T$ — время смерти, $S(t)=\\mathbb P(T>t)$ — выживание, $h=-S\\prime/S$ — условный риск смерти, $H=-\\log S$ — накопленный риск. Для $A,\\gamma>0$ закон Гомпертца имеет вид'),
 eq(r'h(t)=Ae^{\gamma t},\qquad S(t)=\exp\!\left[-\frac A\gamma(e^{\gamma t}-1)\right].'),
 sub('1 Предел независимых редких отказов'),
 p('Пусть $p_{ni}(t)$ — вероятности локальных FPT к возрасту $t$, независимых внутри строки. Если $\\eta_n=\\max_i p_{ni}\\to0$ и $\\sum_i p_{ni}\\to H(t)$, то $S_n=\\prod_i(1-p_{ni})\\to e^{-H(t)}$. Доказательство следует из оценки'),
 eq(r'0\le-\log S_n-\sum_i p_{ni}\le\frac{\eta_n}{1-\eta_n}\sum_i p_{ni}\longrightarrow0.'),
 p('Сходимость рисков требует отдельного контроля производных: например, $p_{ni}\\prime\\ge0$ и $\\sum_i p_{ni}\\prime\\to h(t)$ вместе с $\\eta_n\\to0$. В этом случае $h_n=\\sum_i p_{ni}\\prime/(1-p_{ni})\\to h(t)$. Оба предела проверены в прежнем Lean-ядре.'),
 sub('2 Связь с Гумбелем и предел универсальности'),
 p('Для минимального Гумбеля $G(t)=\\exp(-Ce^{bt})$, $C,b>0$, условие дожития до нуля даёт $G(t)/G(0)=\\exp[-C(e^{bt}-1)]$ — Гомпертца. Это условная связь распределений, а не свойство любого FPT.'),
 p('Для конечной однородной CTMC пусть $d_i$ — конечная скорость перехода из живого состояния $i$ в смерть, а $p_i(t)$ — распределение состояний среди выживших. По формуле малых переходных вероятностей'),
 eq(r'h(t)=\sum_i p_i(t)d_i\le\max_i d_i<\infty.'),
 p('Такой риск не может равняться неограниченному $Ae^{\\gamma t}$ при всех возрастах. В Lean проверено аналитическое ограничение смеси; построение траекторий CTMC и вероятностная идентификация риска приведены здесь обычным доказательством.')
)

page('Рост повреждений и расходование резервов',
 sub('3 От локальных событий к растущей моде'),
 p('Если каждое повреждение независимо создаёт новое с интенсивностью $\\beta$ и устраняется с интенсивностью $\\delta$, генератор процесса рождения и гибели даёт $m\\prime=(\\beta-\\delta)m$ для среднего числа повреждений. Экспонента растёт только при $\\beta>\\delta$. Рост среднего не определяет распределение смерти.'),
 p('Для линейной сети $\\dot z=Bz$ и наблюдаемой активности $r=w^Tz$, при $w^TB=bw^T$ имеем $r\\prime=br$ и $r=r(0)e^{bt}$. Эти переходы проверены в Lean. У неприводимой матрицы Мецлера ведущая мода доминирует, но знак $b$ нужно установить отдельно [5, 9]. Для нелинейной сети это приближение действует лишь пока справедлива линеаризация.'),
 p('Устойчивость вывода: если $(b-\\varepsilon)r\\le r\\prime\\le(b+\\varepsilon)r$, то дифференцирование $e^{-(b\\pm\\varepsilon)t}r(t)$ и монотонность дают'),
 eq(r'r(0)e^{(b-\varepsilon)t}\le r(t)\le r(0)e^{(b+\varepsilon)t}.'),
 sub('4 Маркированное ветвление'),
 p('Для одной линии с интенсивностью раздвоения $b$ и вероятностью летальной метки $e$ при событии обратное уравнение имеет вид $q\\prime=b[(1-e)q^2-q]$, $q(0)=1$. Производная $e^{-bt}[q^{-1}-(1-e)]$ равна нулю, откуда'),
 eq(r'q(t)=\frac1{1+e(e^{bt}-1)},\qquad e_n=\frac C{n+C},\qquad q_n(t)^n\longrightarrow e^{-C(e^{bt}-1)}.'),
 p('Решение ОДУ и предел проверены в Lean. Вывод обратного уравнения из независимых ветвей — обычный вероятностный аргумент, не формализованное построение процесса.'),
 sub('5 Почему расходуемый резерв пересекает порог'),
 p('Здесь $x$ — активные повреждения, $R$ — ресурс ремонта, $s$ — фоновое поступление повреждений, $\\beta$ — их самораспространение, $kR$ — скорость устранения одного повреждения, $c$ — расход ресурса на единицу ремонта.'),
 eq(r'\dot x=s+\beta x-kRx,\qquad \dot R=-ckRx,\qquad R_c=\beta/k.'),
 p('Пусть $s,\\beta,k,c>0$, $x(0)\\ge0$ и $R(0)=R_0>R_c$. Так как $R\\le R_0$, сравнение даёт $x(t)\\ge s(1-e^{-kR_0t})/(kR_0)$. Поэтому со временем $x\\ge m_0>0$. Если бы $R\\ge R_c$ сохранялось всегда, то $\\dot R\\le-c\\beta m_0<0$, что невозможно. Порог пересекается за конечное время.'),
 p('Далее $R\\prime\\le-ckm_0R$, значит $\\int_0^\\infty R\\,dt<\\infty$. Интегрирующий множитель в уравнении для $x$ даёт $x(t)\\sim Ce^{\\beta t}$, $C>0$. Вывод требует невосполняемого резерва и положительного самораспространения; он не следует из одной лишь сложности системы.')
)

page('Восполнение ресурсов и адаптивный ремонт',
 p('Рассмотрим $\\dot x=s+\\beta x-kRx$, $\\dot R=J(x,R)-\\mu R-ckRx$. Здесь $J$ — приток ресурса, $\\mu R$ — его потери при поддержании. Все параметры положительны, $J$ неотрицательна и непрерывно дифференцируема; для глобальных выводов требуется существование траектории на всём интервале.'),
 sub('6 Общий локальный критерий'),
 p('На нулклине повреждений $r(x)=(\\beta+s/x)/k$ положим $\\Phi(x)=J(x,r(x))-(\\mu+ckx)r(x)$. Равновесие — корень $\\Phi(x_*)=0$. Если $L=\\mu+ckx_*-J_R(x_*,R_*)$, то якобиан удовлетворяет'),
 eq(r'\operatorname{tr}M=-s/x_*-L,\qquad \det M=kx_*\Phi\\prime(x_*).'),
 p('Следовательно, $\\operatorname{tr}M<0$ и $\\Phi\\prime(x_*)>0$ обеспечивают локальную асимптотическую устойчивость; $\\Phi\\prime<0$ даёт седло. Равенства — вырожденные случаи. Тождество для определителя проверено в Lean; применение теории линеаризации — аналитическое.'),
 sub('7 Полная невырожденная классификация линейной адаптации'),
 p('Для $J=J_0+qx$, $J_0>0$, $q\\ge0$, ресурс ограничен $R_{max}=\\max\\{R(0),J_0/\\mu,q/(ck)\\}$. Введём $y=x-R/c$ и $b=\\beta-q/c$. Точное вычитание уравнений даёт'),
 eq(r'\dot y=by+s-J_0/c+(b+\mu)R/c.'),
 p('При $q>c\\beta$ коэффициент $b<0$, поэтому $y$ и $x$ ограничены. Положительное равновесие единственно и устойчиво. Множитель Дюлака $1/(xR)$ даёт дивергенцию $-s/(x^2R)-J_0/(xR^2)<0$. Траектории отделены от границ положительными притоками, циклов нет; теорема Пуанкаре—Бендиксона даёт сходимость к равновесию.'),
 p('При $q<c\\beta$ равновесия определяет $\\Phi=J_0-cs-\\mu\\beta/k-(c\\beta-q)x-\\mu s/(kx)$. Максимизация этой функции даёт порог'),
 eq(r'J_{0,c}=cs+\frac{\mu\beta}{k}+2\sqrt{\frac{(c\beta-q)\mu s}{k}}.'),
 p('Ниже порога равновесий нет. Ограниченная траектория должна была бы иметь равновесие или цикл внутри положительной области; оба исключены. Значит, $x$ неограниченно. Как только $y>(J_0/c-s)/b$, интегрирование уравнения для $y$ с ограниченным $R$ даёт $x(t)\\sim Ce^{bt}$, $C>0$. Выше порога есть устойчивый узел и седло; исход зависит от начального состояния. На пороге нужен анализ седлоузла.'),
 p('При $q=c\\beta$ экспоненциальный член исчезает. Например, $J_0=\\mu\\beta/k$ и $R(0)=\\beta/k$ дают точное решение $R=\\beta/k$, $x=x(0)+st$. Это иной режим. Линейная адаптация здесь не имеет потолка; насыщающееся восполнение требует отдельной проверки.')
)

page('Смертность из первого достижения локального порога',
 sub('8 Пороговый механизм и предел'),
 p('Пусть $U(t)=\\kappa\\int_0^t x(s)\\,ds$, где $\\kappa>0$ переводит активность в локальные воздействия, а $N_i$ — независимые единичные пуассоновские процессы. Элемент $i$ получает $Z_{i,n}(t)=N_i(a_nU(t))$ необратимых повреждений; отказ возникает при $m\\ge1$ повреждениях. Система умирает при первом отказе элемента:'),
 eq(r'T_n=\min_{i\le n}\inf\{t:Z_{i,n}(t)\ge m\},\qquad a_n=n^{-1/m}.'),
 p('Обозначим $Q_m(u)=e^{-u}\\sum_{j=0}^{m-1}u^j/j!$. Независимость и монотонность счётчиков дают точную выживаемость $S_n(t)=Q_m(a_nU(t))^n$. Плотность локального FPT равна $e^{-u}u^{m-1}/(m-1)!$, поэтому'),
 eq(r'\frac{e^{-u}u^m}{m!}\le1-Q_m(u)\le\frac{u^m}{m!},\qquad u\ge0.'),
 p('Оценка следует интегрированием плотности от нуля до $u$. Значит, $1-Q_m(u)\\sim u^m/m!$. По утверждению 1 при каждом фиксированном $t$'),
 eq(r'S_n(t)\longrightarrow S(t)=e^{-U(t)^m/m!},\qquad h(t)=\frac{U(t)^{m-1}U\\prime(t)}{(m-1)!}.'),
 p('Риск получен дифференцированием выживаемости. Для конечного $n$, обозначая $u_n=a_nU(t)$, также имеем точную формулу, отдельно доказывающую сходимость рисков:'),
 eq(r'h_n(t)=na_n U\prime(t)\frac{e^{-u_n}u_n^{m-1}}{(m-1)!Q_m(u_n)}.'),
 sub('9 Когда получается Гомпертц'),
 p('При $x=x_0e^{bt}$, $b>0$, положим $C_0=(\\kappa x_0/b)^m/m!$. Тогда'),
 eq(r'S(t)=e^{-C_0(e^{bt}-1)^m},\qquad h(t)=mbC_0e^{mbt}(1-e^{-bt})^{m-1}.'),
 p('Для $m=1$ это точный Гомпертц. При $m>1$ и $h_G=mbC_0e^{mbt}$ имеем $0\\le1-h/h_G\\le(m-1)e^{-bt}$ по неравенству Бернулли. Нужны одновременно $bt\\gg1$, $a_nU(t)\\ll1$ и достаточная доля выживших; малое $C_0$ позволяет совместить эти условия.'),
 p('Порядок пределов существенен. При фиксированном $n$ и $U\\to\\infty$ получаем $h_n\\sim na_nU\\prime$, а не экспоненту с показателем $mb$. Формула с $mb$ относится к пределу редких локальных отказов и соответствующему возрастному окну.'),
 p('Обобщение [4]. Если локальный FPT имеет $F(u)\\sim Ku^\\alpha$ и $na_n^\\alpha\\to1$, то $S_n\\to e^{-KU^\\alpha}$. Для сходимости рисков дополнительно нужно $F\\prime(u)\\sim K\\alpha u^{\\alpha-1}$. Новый Lean-модуль проверяет аналитический предел для целого $m$ при заданной локальной асимптотике; пуассоновские траектории и интегральная оценка выше проверены аналитически.')
)

page('Обратные критерии и границы вывода',
 sub('10 Какие свойства следуют из Гомпертца'),
 p('В предельном FPT-классе $S=\\exp[-K(U^\\alpha-U_0^\\alpha)]$, $U\\prime=\\kappa x$, точный риск $Ae^{\\gamma t}$ эквивалентен'),
 eq(r'U(t)^\alpha=U_0^\alpha+\frac{A}{K\gamma}(e^{\gamma t}-1).'),
 p('Дифференцирование этой явной формулы даёт $x\\sim Ce^{bt}$ и $x\\prime/x\\to b=\\gamma/\\alpha$. В ресурсной модели отсюда следует'),
 eq(r'R_\infty=\frac{\beta-\gamma/\alpha}{k},\qquad 0<\gamma\le\alpha\beta.'),
 p('Если дополнительно $R\\prime/x\\to0$, деление ресурсного баланса на $x$ даёт'),
 eq(r'q_\infty:=\lim\frac{J(x(t),R(t))}{x(t)}=c(\beta-\gamma/\alpha)<c\beta.'),
 p('Это условные ограничения, а не вывод свойств любой системы по кривой смертности. Для приближённого Гомпертца на конечном окне нельзя автоматически утверждать существование бесконечных пределов. Асимптотика функции сама по себе также не разрешает дифференцировать остаток.'),
 sub('11 Раннее время и другие законы'),
 p('При свежих элементах $U_0=0$, конечном $x(0)>0$ и $m\\ge2$ имеем $U\\sim\\kappa x(0)t$, поэтому $h\\propto t^{m-1}\\to0$. Точный Гомпертц с $h(0)>0$ несовместим с этим началом. Нужны предыстория либо переходный период.'),
 p('Если в том же FPT-классе $U=Dt^r$, то $S=\\exp(-KD^\\alpha t^{\\alpha r})$ — Вейбулл. При конечном $U_\\infty$ сохраняется положительная вероятность не умереть от данного механизма. Если $x$ стабилизируется на положительном уровне, необратимая нагрузка всё равно растёт линейно: устойчивость текущего состояния не равна отсутствию старения.'),
 sub('12 Неоднородность и неидентифицируемость'),
 p('Для случайной накопленной экспозиции $H$ выживаемость равна $\\mathbb E e^{-H}$, а не $e^{-\\mathbb EH}$. Например, при $W\\sim\\mathrm{Exp}(1)$, $H=W G(t)$ получаем $S=1/(1+G)$; если $G=C(e^{bt}-1)$, риск стремится к $b$ вместо неограниченного роста. Контрпример проверен в прежнем Lean-ядре [8].'),
 p('Для каждого $\\alpha>0$ обратная формула выше задаёт свою нагрузку с тем же Гомпертцем; потому $\\alpha$ и $b$ по одной смертности не определяются. Нужны независимые локальные FPT и измерение $U$. Проверяемая связь — постоянство $-\\log S/(U^\\alpha-U_0^\\alpha)$. Связанное разложение экспоненциального роста дефицитов и степенной зависимости риска уже рассматривается в литературе [7].')
)

page('Результаты повторной проверки',
 p('Формальная проверка. В Lean 4.24.0 с mathlib v4.24.0 заново проверены три исходных файла и сборки их модулей: 32 утверждения прежнего ядра, 16 сетевых утверждений и 13 новых утверждений аудита, всего 61. Формулировки старых теорем сохранены. В проверяемой области нет sorry, admit, пользовательских аксиом и зависимости от sorryAx; используются только стандартные аксиомы Lean.'),
 {'kind':'table','headers':['Группа результатов','Что проверено машинно','Что остаётся аналитическим'],
 'rows':[
 ['Редкие FPT и Гомпертц','Произведение вероятностей, предел рисков, ветвящееся ОДУ, условный Гумбель','Построение траекторий и физическая интерпретация событий'],
 ['Сетевая динамика','Собственная проекция, экспоненциальные границы, ограниченный риск','Перрон—Фробениус, линеаризация реальной системы'],
 ['Ремонт и восполнение','Замена переменных, стационарный бюджет, дискриминант, определитель','Глобальная фазовая классификация и истощение резерва'],
 ['Пороговый отказ','Предел по редким часам, производная выживания, нулевой начальный риск','Пуассоновский FPT, общая вещественная степень, обратные асимптотики']
 ]},
 p('Дополнительная проверка. SymPy 1.14.0 подтвердил 36 точных тождеств и частных предельных расчётов, включая случаи m от 1 до 6. Эти вычисления не заменяют доказательства для всех m: общее обоснование использует интегральную оценку на странице 4. Все уравнения, условия знака, вырожденные границы и области применимости пересмотрены аналитически.'),
 sub('Уточнения по результатам аудита'),
 p('Разделены точный Гомпертц, асимптотически гомперцевский риск и приближение на возрастном окне. Отдельно указаны контроль производных, порядок пределов n и t, предыстория повреждений и условный отбор выживших. Ни сходимость распределений, ни рост среднего повреждения сами по себе не доказывают требуемую смертность.'),
 p('Существуют и другие достаточные механизмы. В метастабильной системе скорость первого выхода может приближённо иметь вид $h\\approx\\nu e^{-B}$ [10]. При почти постоянной $\\nu$ и линейном снижении безразмерного барьера $B$ это даёт гомперцевский участок без экспоненциального роста среднего повреждения. Требуются редкость выхода и достаточно медленное изменение параметров; это не доказательство неизбежности такого изменения.'),
 p('Сверка литературы. Повторно сопоставлены ключевые места трёх предоставленных PDF. У Nielsen и соавторов риск связан с долей отказов отдельным предположением [1]; у Ledberg используется вероятность опасного превышения, а не мгновенное поглощение при первом пересечении [2]. Автомобильный график у Vural и соавторов показывает подгонку сетевой модели, а не чистого Гомпертца [3]. Новизна и эмпирическая универсальность не заявляются.'),
 small('Поиск носит целевой нарративный характер, не является исчерпывающим систематическим обзором. Сопоставление с [7] ограничено аннотацией и метаданными. Эмпирические данные заново не анализировались. Журналы компиляции, хеши исходников и результаты символьных проверок сохранены рядом с документом.')
)

page('Источники',
 p('Источники ниже поддерживают исходные модели и математические методы. Ресурсная модель и обратные критерии в отчёте рассматриваются как условные математические конструкции; совпадение формулы смертности не подтверждает единственность биологического механизма.'),
 {'kind':'ref','text':'1. Nielsen P. Y., Jensen M. K., Mitarai N., Bhatt S. The Gompertz Law emerges naturally from the inter-dependencies between sub-components in complex organisms. Scientific Reports. 2024;14:1196.','doi':'10.1038/s41598-024-51669-5'},
 {'kind':'ref','text':'2. Ledberg A. Exponential increase in mortality with age is a generic property of a simple model system of damage accumulation and death. PLOS ONE. 2020;15:e0233384.','doi':'10.1371/journal.pone.0233384'},
 {'kind':'ref','text':'3. Vural D. C., Morrison G., Mahadevan L. Aging in complex interdependency networks. Physical Review E. 2014;89:022811. Предоставлен связанный препринт arXiv:1301.6375v3.','doi':'10.1103/PhysRevE.89.022811'},
 {'kind':'ref','text':'4. Lawley S. D. Extreme first-passage times for random walks on networks. Physical Review E. 2020;102:062118.','doi':'10.1103/PhysRevE.102.062118'},
 {'kind':'ref','text':'5. Kogan V., Molodtsov I., Menshikov L. I., Shmookler Reis R. J., Fedichev P. Stability analysis of a model gene network links aging, stress resistance, and negligible senescence. Scientific Reports. 2015;5:13589.','doi':'10.1038/srep13589'},
 {'kind':'ref','text':'6. Podolskiy D. et al. Critical dynamics of gene networks is a mechanism behind ageing and Gompertz law. arXiv:1502.04307, revision v2, 2016. Препринт.','doi':'10.48550/arXiv.1502.04307'},
 {'kind':'ref','text':'7. Hansen C. W., Strulik H. How do we age? A decomposition of Gompertz law. Journal of Health Economics. 2025;101:102988.','doi':'10.1016/j.jhealeco.2025.102988'},
 {'kind':'ref','text':'8. Vaupel J. W., Missov T. I. Unobserved population heterogeneity: A review of formal relationships. Demographic Research. 2014;31:659–686.','doi':'10.4054/DemRes.2014.31.22'},
 {'kind':'ref','text':'9. Sontag E. D. A concept of antifragility for dynamical systems. arXiv:2410.17953, revision v2, 2024. Раздел 2 о положительных линейных системах.','doi':'10.48550/arXiv.2410.17953'},
 {'kind':'ref','text':'10. Hänggi P., Talkner P., Borkovec M. Reaction-rate theory: fifty years after Kramers. Reviews of Modern Physics. 1990;62:251–341.','doi':'10.1103/RevModPhys.62.251'},
 {'kind':'ref','text':'11. Kassis T., Agarwal V., He Y., Patel D., Brueckner A. M. Scientific Agent Skills: A Library of Procedural Knowledge for Research Agents. 2026.','doi':'10.48550/arXiv.2609.00065'},
 small('Воспроизводимость. FirstPassageGompertz.lean, GompertzUniversality.lean и GompertzAudit.lean помещены в Mathlib локального проекта v4.24.0. Для каждого выполнены lake env lean и lake build соответствующего модуля. Полные SHA256 записаны в formal/source-manifest.json, вывод компилятора — в formal/verification.log; символические проверки — в symbolic-checks.json.'),
 small('Подготовка текста и проверка выполнены с помощью ИИ и навыков lean4, literature-review, scientific-critical-thinking, scientific-writing, sympy и documents. Процедурная библиотека указана в [11]. Это не независимая внешняя рецензия.')
)

doc=Document()
sec=doc.sections[0]
sec.page_width=Inches(8.5);sec.page_height=Inches(11)
sec.top_margin=Inches(.62);sec.bottom_margin=Inches(.62)
sec.left_margin=Inches(.72);sec.right_margin=Inches(.72)
sec.header_distance=Inches(.2);sec.footer_distance=Inches(.25)
normal=doc.styles['Normal'];normal.font.name='Times New Roman';normal.font.size=Pt(11)
normal.paragraph_format.line_spacing=1.08
normal.paragraph_format.space_after=Pt(5)
for style_name in ['Normal','Title','Subtitle','Heading 1','Heading 2','Heading 3']:
    st=doc.styles[style_name]
    st.font.name='Times New Roman';st.font.color.rgb=RGBColor(0,0,0)
    st.font.underline=False
    for el in list(st.element.xpath('.//w:pBdr')):el.getparent().remove(el)
doc.styles['Title'].font.size=Pt(22)
doc.styles['Title'].paragraph_format.space_after=Pt(9)
doc.styles['Heading 1'].font.size=Pt(16)
doc.styles['Heading 1'].paragraph_format.space_before=Pt(0)
doc.styles['Heading 1'].paragraph_format.space_after=Pt(9)
doc.styles['Heading 2'].font.size=Pt(12)
doc.styles['Heading 2'].paragraph_format.space_before=Pt(7)
doc.styles['Heading 2'].paragraph_format.space_after=Pt(4)
for style_name in ['Title','Heading 1','Heading 2']:
    doc.styles[style_name].paragraph_format.keep_with_next=True
doc.core_properties.title=pages[0]['title']
doc.core_properties.author=''
doc.core_properties.subject='Условные механизмы Гомпертца и повторная проверка доказательств'
doc.core_properties.keywords='Gompertz; first passage time; Lean; repair; threshold'

def add_math(paragraph,tex,size=11):
    tex=tex.replace(r'\\prime',"'").replace(r'\prime',"'")
    tex=tex.replace(r'\longrightarrow',r'\to').replace(r'\sim','∼').replace('_*','_e')
    mml=latex2mathml.converter.convert(tex)
    xml=mathml2omml.convert(mml)
    if 'xmlns:m=' not in xml:
        xml=xml.replace('<m:oMath','<m:oMath xmlns:m="'+MATH_NS+'"',1)
    try:
        node=etree.fromstring(xml.encode('utf-8'))
    except etree.XMLSyntaxError as error:
        raise RuntimeError('Native equation conversion failed: '+tex) from error
    # Complete required OOXML radical properties and hide absent n-ary limits.
    for rad in node.iter('{'+MATH_NS+'}rad'):
        if rad.find('{'+MATH_NS+'}radPr') is None:
            props=OxmlElement('m:radPr');hide=OxmlElement('m:degHide')
            hide.set(qn('m:val'),'1');props.append(hide);rad.insert(0,props)
        if rad.find('{'+MATH_NS+'}deg') is None:rad.insert(1,OxmlElement('m:deg'))
    for nary in node.iter('{'+MATH_NS+'}nary'):
        props=nary.find('{'+MATH_NS+'}naryPr')
        for part in ['sub','sup']:
            arg=nary.find('{'+MATH_NS+'}'+part)
            if arg is None or not ''.join(arg.itertext()).strip():
                hide=OxmlElement('m:'+part+'Hide');hide.set(qn('m:val'),'1');props.append(hide)
    for mr in node.iter('{'+MATH_NS+'}r'):
        text=''.join(mr.itertext())
        if text in ['∼','→','′','*','|']:
            mp=mr.find('{'+MATH_NS+'}rPr')
            if mp is not None:
                sty=mp.find('{'+MATH_NS+'}sty')
                if sty is not None:sty.set(qn('m:val'),'p')
        rp=mr.find(qn('w:rPr'))
        if rp is None:rp=OxmlElement('w:rPr');mr.insert(0,rp)
        rf=OxmlElement('w:rFonts');rf.set(qn('w:ascii'),'Cambria Math');rf.set(qn('w:hAnsi'),'Cambria Math');rp.append(rf)
        sz=OxmlElement('w:sz');sz.set(qn('w:val'),str(int(size*2)));rp.append(sz)
    paragraph._p.append(node)

def body(text,size=11):
    para=doc.add_paragraph()
    para.paragraph_format.widow_control=True
    chunks=re.split(r'(\$[^$]+\$)',text)
    for chunk in chunks:
        if chunk.startswith('$') and chunk.endswith('$'):add_math(para,chunk[1:-1],size)
        else:
            run=para.add_run(chunk);run.font.size=Pt(size)
    return para

def link(para,label,url):
    rel=para.part.relate_to(url,'http://schemas.openxmlformats.org/officeDocument/2006/relationships/hyperlink',is_external=True)
    h=OxmlElement('w:hyperlink');h.set(qn('r:id'),rel)
    r=OxmlElement('w:r');rp=OxmlElement('w:rPr')
    color=OxmlElement('w:color');color.set(qn('w:val'),'174F6E');rp.append(color)
    sz=OxmlElement('w:sz');sz.set(qn('w:val'),'19');rp.append(sz);r.append(rp)
    t=OxmlElement('w:t');t.text=label;r.append(t);h.append(r);para._p.append(h)

def table(block):
    tab=doc.add_table(rows=1, cols=3);tab.autofit=False
    widths=[1.45,2.7,2.9]
    for col,w in zip(tab.columns,widths):col.width=Inches(w)
    for row in tab.rows:
        for cell,w in zip(row.cells,widths):cell.width=Inches(w)
    for c_,text in zip(tab.rows[0].cells,block['headers']):c_.text=text
    for record in block['rows']:
        cells=tab.add_row().cells
        for cell,w,text in zip(cells,widths,record):cell.width=Inches(w);cell.text=text
    pr=tab._tbl.tblPr
    borders=OxmlElement('w:tblBorders')
    for name in ['top','left','bottom','right','insideH','insideV']:
        e=OxmlElement('w:'+name);e.set(qn('w:val'),'single');e.set(qn('w:sz'),'4');e.set(qn('w:color'),'D9D9D9');borders.append(e)
    pr.append(borders)
    for i,row in enumerate(tab.rows):
        for cell in row.cells:
            tcpr=cell._tc.get_or_add_tcPr()
            sh=OxmlElement('w:shd');sh.set(qn('w:fill'),'DDE5EE' if i==0 else ('F4F6F8' if i%2==0 else 'FFFFFF'));tcpr.append(sh)
            margins=OxmlElement('w:tcMar')
            for name in ['top','left','bottom','right']:
                el=OxmlElement('w:'+name);el.set(qn('w:w'),'75');el.set(qn('w:type'),'dxa');margins.append(el)
            tcpr.append(margins)
            valign=OxmlElement('w:vAlign');valign.set(qn('w:val'),'center');tcpr.append(valign)
            for para in cell.paragraphs:
                para.paragraph_format.space_after=Pt(2);para.paragraph_format.line_spacing=1.04
                for r_ in para.runs:r_.font.size=Pt(9.5);r_.bold=i==0
        trpr=row._tr.get_or_add_trPr();nr=OxmlElement('w:cantSplit');trpr.append(nr)
    rep=OxmlElement('w:tblHeader');tab.rows[0]._tr.get_or_add_trPr().append(rep)
    doc.add_paragraph().paragraph_format.space_after=Pt(0)

for i,page_ in enumerate(pages):
    if i:doc.add_page_break()
    doc.add_paragraph(page_['title'],style='Title' if i==0 else 'Heading 1')
    for b_ in page_['blocks']:
        kind=b_['kind'];text=b_.get('text','')
        if kind=='p':body(text)
        elif kind=='small':
            para=body(text,9.5);para.paragraph_format.space_after=Pt(5)
        elif kind=='sub':doc.add_paragraph(text,style='Heading 2')
        elif kind=='eq':
            para=doc.add_paragraph();para.alignment=WD_ALIGN_PARAGRAPH.CENTER
            para.paragraph_format.space_before=Pt(3);para.paragraph_format.space_after=Pt(6)
            para.paragraph_format.keep_together=True
            add_math(para,text,11)
        elif kind=='ref':
            para=body(text,10)
            para.paragraph_format.space_after=Pt(6);para.paragraph_format.line_spacing=1.05
            para.add_run(' ');link(para,b_['doi'],'https://doi.org/'+b_['doi'])
        elif kind=='table':table(b_)

foot=sec.footer.paragraphs[0];foot.alignment=WD_ALIGN_PARAGRAPH.RIGHT
r=foot.add_run();r.font.size=Pt(9)
fld=OxmlElement('w:fldSimple');fld.set(qn('w:instr'),'PAGE');r._r.addnext(fld)
doc.save(DOCX)
(OUT/'report-content.json').write_text(json.dumps(pages,ensure_ascii=False,indent=2),encoding='utf-8')
# Preserve the concise proof text independently of Word layout.
lines=[]
for page_ in pages:
    lines.extend(['# '+page_['title'],''])
    for b_ in page_['blocks']:
        if b_['kind']=='table':
            for row in [b_['headers']]+b_['rows']:lines.append(' | '.join(row))
        elif b_['kind']=='eq':lines.extend(['\\[',b_['text'],'\\]',''])
        else:lines.extend([b_.get('text','')+(' https://doi.org/'+b_['doi'] if b_['kind']=='ref' else ''),''])
(OUT/'proof-audit.ru.md').write_text('\n'.join(lines),encoding='utf-8')
with zipfile.ZipFile(DOCX) as z:
    assert z.testzip() is None
    xml=etree.fromstring(z.read('word/document.xml'))
    omath=len(xml.findall('.//{'+MATH_NS+'}oMath'))
    assert omath>100
    assert not xml.findall('.//'+qn('w:pBdr'))
    assert len(xml.findall('.//'+qn('w:br')+'[@'+qn('w:type')+'="page"]'))==6
print('DOCX created:',DOCX,'native math objects:',omath,'planned pages:',len(pages))
