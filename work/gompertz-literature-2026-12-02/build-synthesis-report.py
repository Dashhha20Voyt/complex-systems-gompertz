"""Short technical synthesis with explicit mathematical scope and native Word equations."""
import ast,csv,hashlib,json,pathlib,re,shutil,sys,zipfile
ROOT=pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'work/gompertz-docx-deps'))
sys.path.insert(0,str(ROOT/'work/gompertz-report-deps'))
sys.stdout.reconfigure(encoding='utf-8')
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import FancyBboxPatch,FancyArrowPatch
from docx import Document
from docx.shared import Inches,Pt,RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from lxml import etree
import latex2mathml.converter,mathml2omml
MATH_NS='http://schemas.openxmlformats.org/officeDocument/2006/math'
OUT=ROOT/'outputs/gompertz-synthesis-2026-12-02';OUT.mkdir(exist_ok=True)
FIG=OUT/'illustrations';FIG.mkdir(exist_ok=True)
PREV=ROOT/'outputs/gompertz-local-stability-2026-12-02'
for stem in ['figure-2-phase','figure-3-fpt']:
    for ext in ['png','svg','pdf']:shutil.copy2(PREV/'illustrations'/(stem+'.'+ext),FIG/(stem+'.'+ext))
shutil.copy2(PREV/'illustrations/parameters.json',FIG/'parameters.json')
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'svg.fonttype':'none'})
fig=plt.figure(figsize=(7,1.35));ax=fig.add_axes([.01,.01,.98,.98]);ax.set_axis_off()
colors=['#2166ac','#21855b','#a55b20']
left=['Рост потока\nвоздействий','Снижение защиты\nот редких флуктуаций','Зависимости и\nисчерпание резервов']
right=['Пороговые отказы\nв ускоряющихся часах','Рост вероятности\nпересечения барьера','Каскады отказов\nи нелинейный риск']
for y,l,r,color in zip([.73,.40,.07],left,right,colors):
    for x,w,text in [(.01,.26,l),(.39,.30,r)]:
        ax.add_patch(FancyBboxPatch((x,y),w,.23,boxstyle='round,pad=0.005',
            facecolor='white',edgecolor=color,lw=.8))
        ax.text(x+w/2,y+.115,text,ha='center',va='center',fontsize=8.5)
    ax.add_patch(FancyArrowPatch((.28,y+.115),(.38,y+.115),arrowstyle='-|>',mutation_scale=9,color=color))
    ax.add_patch(FancyArrowPatch((.70,y+.115),(.81,.515),arrowstyle='-|>',mutation_scale=9,color=color))
ax.text(.9,.515,'Окно\nГомпертца',ha='center',va='center',fontsize=10)
ax.text(.9,.18,'при условиях\nсвоей модели',ha='center',va='center',fontsize=8,color='#59636d')
for ext in ['png','svg','pdf']:fig.savefig(FIG/('figure-1-routes.'+ext),dpi=250,facecolor='white')
plt.close(fig)
fig,ax=plt.subplots(figsize=(7,1.8))
fig.subplots_adjust(left=.10,right=.98,bottom=.28,top=.92)
tt=np.linspace(1,25,400);bb=.15
poly=tt;exponential=bb*np.exp(bb*tt)*np.expm1(bb*tt)
ax.semilogy(tt,poly/poly[0],color='#21855b',lw=1.7,label=r'$U(t)=t$: степенной риск')
ax.semilogy(tt,exponential/exponential[0],color='#2166ac',lw=1.7,
            label=r'$U(t)=e^{0.15t}-1$: гомперцевский режим')
ax.set(xlabel='Возраст t (условные единицы)',ylabel=r'$h(t)/h(1)$',xlim=(1,25))
ax.spines[['top','right']].set_visible(False);ax.grid(axis='y',color='#e4e6e8',lw=.5)
ax.legend(loc='upper left',frameon=False,fontsize=8)
for ext in ['png','svg','pdf']:fig.savefig(FIG/('figure-2-complexity.'+ext),dpi=250,facecolor='white')
plt.close(fig)

doc=Document();sec=doc.sections[0]
sec.page_width=Inches(8.5);sec.page_height=Inches(11)
sec.top_margin=sec.bottom_margin=Inches(.6);sec.left_margin=sec.right_margin=Inches(.75)
for name,size in [('Normal',10.5),('Title',18),('Heading 1',15),('Heading 2',11.5)]:
    st=doc.styles[name];st.font.name='Times New Roman';st.font.size=Pt(size)
    st.font.color.rgb=RGBColor(0,0,0);st.paragraph_format.line_spacing=1.0
    st.paragraph_format.space_after=Pt(5)
    for node in list(st.element.xpath('.//w:pBdr')):node.getparent().remove(node)
for name in ['Title','Heading 1','Heading 2']:doc.styles[name].paragraph_format.keep_with_next=True
helper=ast.parse((ROOT/'work/build_checked_docx.py').read_text(encoding='utf-8'))
exec(compile(ast.Module(body=[n for n in helper.body if isinstance(n,ast.FunctionDef)
    and n.name in ['add_math','body','link']],type_ignores=[]),'native_math_helpers','exec'),globals())
claims=[];md=[];eqs=[];section=''
def record(text,evidence='E013',kind='result'):
    cid=f'C{len(claims)+1:03d}'
    claims.append(dict(claim_id=cid,section=section,
        claim_text_sha256=hashlib.sha256(' '.join(text.split()).encode()).hexdigest(),
        evidence_ids=evidence.replace(',',';'),verification_status='unverified',claim_kind=kind,
        uncertainty='not_applicable',analysis_intent='not_applicable'))
    md.append(text+f' [claim:{cid}] [evidence:{evidence}]\n')
def p(text,evidence='E013',small=False):
    body(text,9.5 if small else 10.5);record(text,evidence)
def eq(text,evidence='E013'):
    para=doc.add_paragraph();para.alignment=WD_ALIGN_PARAGRAPH.CENTER
    para.paragraph_format.keep_together=True;para.paragraph_format.space_after=Pt(4)
    add_math(para,text,10.5);eqs.append(text);record('$$'+text+'$$',evidence)
def heading(text,first=False):
    global section
    section=text;para=doc.add_paragraph(text,style='Title' if first else 'Heading 1')
    para.paragraph_format.page_break_before=not first;md.append('# '+text+'\n')
def sub(text):doc.add_paragraph(text,style='Heading 2');md.append('## '+text+'\n')
def picture(stem,caption,width=7):
    para=doc.add_paragraph();para.alignment=WD_ALIGN_PARAGRAPH.CENTER
    para.paragraph_format.keep_with_next=True;para.paragraph_format.space_after=Pt(2)
    run=para.add_run();run.add_picture(str(FIG/(stem+'.png')),width=Inches(width))
    run._r.xpath('.//wp:docPr')[0].set('descr',caption)
    p(caption,small=True)
def table(rows,widths,ev):
    t=doc.add_table(rows=0,cols=len(widths));t.autofit=False
    for col,w in zip(t.columns,widths):col.width=Inches(w)
    for i,row in enumerate(rows):
        cells=t.add_row().cells
        for j,text in enumerate(row):
            cell=cells[j];cell.width=Inches(widths[j]);para=cell.paragraphs[0]
            for token in re.split(r'(\$[^$]+\$)',text):
                if token.startswith('$') and token.endswith('$'):add_math(para,token[1:-1],9.5)
                else:
                    run=para.add_run(token);run.font.size=Pt(9.5);run.bold=i==0
            para.paragraph_format.space_before=Pt(3);para.paragraph_format.space_after=Pt(3)
            props=cell._tc.get_or_add_tcPr();borders=OxmlElement('w:tcBorders')
            for edge in ['top','left','bottom','right']:
                el=OxmlElement('w:'+edge);el.set(qn('w:val'),'single');el.set(qn('w:sz'),'4')
                el.set(qn('w:color'),'D9D9D9');borders.append(el)
            props.append(borders)
            sh=OxmlElement('w:shd');sh.set(qn('w:fill'),'DFE8F0' if i==0 else 'FFFFFF');props.append(sh)
        if i==0:cells[0]._tc.getparent().get_or_add_trPr().append(OxmlElement('w:tblHeader'))
        else:record(' | '.join(row),ev)
    return t

heading('Когда смертность сложных систем подчиняется закону Гомпертца',True)
p('Short technical report · 2 декабря 2026 · Рабочая редакция',small=True)
p('Аннотация. Разные модели отказа организмов и технических систем дают сходный экспоненциальный рост риска. Чтобы распространять вывод на «сложные системы», нужно сначала задать проверяемые критерии сложности и механизм общего отказа. Ниже сопоставлены основные линии вывода, уточнены такие критерии и разобран пример восполняемого ремонта с условиями гомперцевского окна, оценками точности и альтернативными режимами.','E001,E002,E005,E006,E007,E010,E013')
eq(r'S(t)=\mathbb P(T>t),\quad h(t)=-S^{\prime}(t)/S(t),\quad H(t)=-\log S(t);\qquad h_G(t)=Ae^{\gamma t},\ A,\gamma>0.')
p('Здесь T — возраст отказа; S — доля выживших; h — мгновенный риск среди выживших; H — накопленный риск. Закон Гомпертца означает прямую линию для log h на некотором интервале возрастов. Он относится к риску, а не к плотности распределения времени смерти.')
picture('figure-1-routes','Рисунок 1. Основные пути к сходной кривой риска. Стрелки обозначают условные выводы в разных моделях; схема не утверждает их математическую эквивалентность.')
table([
 ['Линия вывода','Что создаёт рост риска','Условия и границы'],
 ['Экстремальные отказы [1, 11]','Гибель при первом локальном отказе','Предельный закон зависит от локальных времён и масштабирования.'],
 ['Надёжность и резервы [2]','Утрата избыточных компонентов и начальные дефекты','Получаются как Гомпертц, так и Вейбулл; архитектура существенна.'],
 ['Энергетический бюджет [3]','Самоусиление повреждений, связанное с обменом','Разные пределы энергетической модели дают разные законы.'],
 ['Зависимости в сети [4–6]','Повреждения меняют последующие отказы и ремонт','Симуляции и приближения зависят от структуры и параметров.'],
 ['Первый выход и удары [7, 8]','Накопление воздействий, ремонт, зависимость от истории','Независимые подсистемы и удары с памятью — разные конструкции.'],
 ['Насыщаемое удаление [9, 10]','Шум и рост производства при ограниченном удалении','Гомперцевские и вейбулловские режимы различаются балансом потоков.']
 ],[1.6,2.4,3.0],'E001,E002,E003,E004,E005,E006,E007,E008,E009,E010,E011')
p('Общий смысл: одинаковая форма h может возникать из разных причин. Само совпадение кривой смертности не устанавливает механизм повреждения или ремонта.','E002,E005,E006,E009,E010')

heading('Какие свойства делают утверждение о сложности проверяемым')
p('Слово «сложная» без определения не задаёт математический класс. Большое число деталей, плотная сеть связей и трудность прогнозирования — разные характеристики. Для данного вопроса полезно описывать систему через структуру, динамику, ресурсы и правило отказа. Ниже предложена рабочая спецификация для сравнения моделей, а не универсальная мера сложности.','E002,E004,E005,E006,E013')
table([
 ['Критерий','Что нужно определить или измерить','Роль в выводе смертности'],
 ['Многоэлементность и структура','Число компонентов, граф связей, избыточность','Определяет архитектуру отказа; само число компонентов не задаёт Гомпертца.'],
 ['Динамические зависимости','Как повреждение одного компонента меняет повреждение и ремонт других','Создаёт усиление либо компенсацию; нужны знаки и силы обратных связей.'],
 ['Ресурсы и восстановление','Приток, расход, утечка, насыщение и реакция ремонта на повреждения','Позволяет установить устойчивость или рост повреждений из уравнений.'],
 ['Общий отказ','Первый отказ, потеря доли резервов, критическая комбинация либо порог','Определяет, как локальное повреждение превращается в гибель целого.'],
 ['Случайность и неоднородность','Локальные законы событий, корреляции, различия компонентов и особей','Нужны для перехода к распределению времени смерти и риску среди выживших.']
 ],[1.5,2.7,2.8],'E002,E004,E005,E006,E007,E009,E010,E013')
p('В частности, структурная сложность сама по себе не доказывает старение. Две системы с одинаковыми компонентами и правилом порогового отказа могут иметь разные законы смертности из-за разных часов воздействий. Усложнение обратных связей тоже не обязано усиливать старение: оно может стабилизировать ремонт.','E002,E011,E013')
picture('figure-2-complexity','Рисунок 2. Одинаковая конструкция многих независимых каналов с порогом m=2. В пределе редких отказов h=UU′. Линейные часы дают h=t; экспоненциальные — асимптотически экспоненциальный риск. Показаны риски, нормированные на h(1); единицы условные. Одной многоэлементности недостаточно.')
sub('Класс систем вместо постулата обо всех системах')
p('Для доказанного ниже механизма достаточен конкретный набор предпосылок: локальные независимые редкие отказы с коротковременной степенной вероятностью; общий детерминированный поток воздействий; рост экспозиции и её производной с согласованным экспоненциальным темпом; интервал, на котором конечное число каналов ещё не меняет форму риска. Динамика ремонта позволяет проверить часть этих условий.','E011,E013')
p('Это достаточные условия одного класса. Их нельзя объявлять необходимыми для любого Гомпертца: модели шумового пересечения порога дают другой путь [9, 10]. Для распространения результата на организмы, автомобили или программы нужно отдельно подтвердить выбранные критерии и соответствие переменных модели наблюдаемым величинам.','E004,E009,E010,E013')
p('Поэтому обоснованный общий тезис имеет вид: заданный класс структур и динамик при перечисленных условиях имеет гомперцевский режим. Тезис «все сложные системы следуют Гомпертцу» становится проверяемым лишь после задания класса; приведённые далее контрпримеры показывают, что одного широкого ярлыка недостаточно.','E002,E011,E013')

heading('Вывод через время первого отказа')
p('Пусть F(u) — вероятность локального отказа к внутреннему времени u; K,m>0. Имеются n независимых каналов с общими детерминированными часами u=aₙU(t), aₙ>0. Экспозиция U неотрицательна, непрерывно дифференцируема и не убывает; U(0)=0. Система отказывает при первом отказе канала. При u↓0 и n→∞:','E011,E013')
eq(r'S_n(t)=[1-F(a_nU(t))]^n,\qquad F(u)\sim Ku^m,\quad na_n^m\to1\quad\Longrightarrow\quad S_\infty(t)=e^{-KU(t)^m}.')
p('Доказательство. При фиксированном t разложение log(1−v)=−v+O(v²) даёт log Sₙ→−KUᵐ. Для предела риска отдельно требуется контроль производной F′(u)∼Km uᵐ⁻¹; одна сходимость выживаемости его не гарантирует. Эта конструкция согласуется с пределами экстремальных FPT у Lawley [11].','E011,E013')
eq(r'h_\infty(t)=KmU(t)^{m-1}U^{\prime}(t).')
p('Если U(t)∼D exp(bt) и U′(t)∼bD exp(bt), то h∞∼KmbDᵐ exp(mbt). При U(t)∼Dtᵖ и U′(t)∼pDtᵖ⁻¹ получаем степенной риск h∞∼KmpDᵐtᵐᵖ⁻¹; D,b,p>0. Именно часы воздействий и локальный закон отказа определяют результат. Пределы многих каналов и большого возраста здесь нельзя произвольно переставлять.','E011,E013')
sub('Точный пример и граница приближения')
p('Для единичного пуассоновского счётчика локальный отказ после m событий имеет закон Эрланга. При aₙ=n⁻¹/ᵐ, целом m≥1 и Eₘ₋₁(u)=Σⱼ₌₀ᵐ⁻¹uʲ/j! получаем','E013')
eq(r'Q_m(u)=e^{-u}E_{m-1}(u),\quad S_n=Q_m(a_nU)^n,\quad h_n=\frac{U^{m-1}U^{\prime}}{(m-1)!E_{m-1}(a_nU)}.')
eq(r'U=D(e^{bt}-1),\ K=1/m!:\quad \frac{h_n(t)}{Ae^{mbt}}=\frac{(1-e^{-bt})^{m-1}}{E_{m-1}(a_nU(t))},\quad A=\frac{bD^m}{(m-1)!}.')
picture('figure-3-fpt','Рисунок 3. Расчётный пример: x=exp(0,35t), U′=0,03x, U(0)=0, m=2, n=10⁶. В выделенном окне 10≤t≤20 отклонение конечного риска от A exp(0,7t) не превышает 8,7 %. Единицы условные; наблюдения не использованы.')
p('Для этого точного U справедлива оценка 0≤1−hₙ/hG≤(m−1)exp(−bt)+aₙU. Начальная переходная ошибка убывает, конечное число каналов ограничивает окно справа. Предельная выживаемость exp[−Dᵐ(exp(bt)−1)ᵐ/m!] входит в известное семейство Weibull–G [12]; новая форма распределения здесь не заявляется.','E012,E013')
p('Связь с Гумбелем также условна: выживаемость минимального Гумбеля G(t)=exp[−Ceᵇᵗ], C,b>0, после условия дожития до нуля даёт G(t)/G(0)=exp[−C(eᵇᵗ−1)] — Гомпертца. Произвольный FPT распределением Гумбеля не обязан обладать.','E001,E013')

heading('Когда ремонт допускает гомперцевское окно')
p('В качестве конструктивного примера рассмотрим x — активность повреждений, R — ресурс ремонта и U — накопленные воздействия. Параметры s, β, k, μ, c, κ положительны: фон, усиление повреждений, эффективность ремонта, утечка ресурса, расход на ремонт и масштаб воздействий.','E013')
eq(r'x^{\prime}=s+\beta x-kRx,\quad R^{\prime}=J(x,R)-\mu R-ckRx,\quad U^{\prime}=\kappa x,\quad U(0)=0.')
sub('Растущий режим из бюджета ресурса')
p('Пусть J локально липшицева и неотрицательна в квадранте; J=J₀+qx+ε, J₀>0, q≥0, |ε|≤B. Для x(0)>0, R(0)≥0 положим b=β−q/c>0 и M=max{R(0),(J₀+B)/μ,q/(ck)}. Решение глобально, 0≤R≤M. Замена y=x−R/c сокращает общий поток ремонта:','E013')
eq(r'y^{\prime}=by+g,\quad |g|\le G=|s-J_0/c|+(b+\mu)M/c+B/c.')
p('Интегрирование линейного уравнения даёт x=C exp(bt)+O(1). Явно: |x−C exp(bt)|≤L=G/b+M/c. Сертификат C₋=x(0)−R(0)/c−G/b>0 обеспечивает C>0. Экспоненциальный рост получен из ОДУ; положительность b остаётся условием режима, а не следствием одной лишь сложности.','E013')
p('При D=κC/b оценки |U−D exp(bt)|≤D+κLt и |x−C exp(bt)|≤L переносятся в точные двусторонние границы риска. Для η=(D+κLt)/(D exp(bt))<1 и ζ=L/(C exp(bt))<1:','E013')
eq(r'(1-\eta)^{m-1}(1-\zeta)e^{-a_nU}\le\frac{h_n}{h_G}\le(1+\eta)^{m-1}(1+\zeta).')
sub('Устойчивость и критическая граница')
p('Для произвольной J∈C¹ и положительного равновесия введём главную изоклину ρ(x)=(β+s/x)/k и баланс Φ(x)=J(x,ρ(x))−(μ+ckx)ρ(x). Для якобиана Aₑ имеем det Aₑ=kxₑΦ′(xₑ). Условия Φ′(xₑ)>0 и tr Aₑ=−s/xₑ−μ−ckxₑ+Jᴿ<0 достаточны для локальной экспоненциальной устойчивости нелинейного равновесия; Jᴿ — частная производная по R в нём.','E013')
table([
 ['Критическое аффинное восполнение','Асимптотика повреждений','Предельный H∞'],
 [r'$q=c\beta,\quad\Delta>0$',r'$x\to\mu s/(k\Delta)$',r'$H_\infty\sim A_1t^m$'],
 [r'$q=c\beta,\quad\Delta=0$',r'$x\sim\sqrt{2\mu st/(ck)}$',r'$H_\infty\sim A_2t^{3m/2}$'],
 [r'$q=c\beta,\quad\Delta<0$',r'$x\sim(-\Delta/c)t$',r'$H_\infty\sim A_3t^{2m}$']
 ],[2.6,2.6,1.8],'E013')
p('Здесь J=J₀+qx, Δ=J₀−cs−μβ/k; A₁,A₂,A₃>0. Таблица относится к пределу редких каналов: при фиксированном n показатель H равен соответственно 1, 3/2 или 2. Для b<0 доказана ограниченность повреждений. Это несколько строгих режимов, а не полная классификация всех J.','E013')
picture('figure-2-phase','Рисунок 4. Главные изоклины и траектории одной модели: J=1,5+0,5x, s=0,2, β=k=c=1, μ=0,5. В двух локальных окнах показаны устойчивое равновесие (det Aₑ≈0,663) и седло (det Aₑ≈−0,663); tr Aₑ=−2,1. Пример поясняет локальность критерия.')

heading('Область вывода и источники')
p('Вывод. Общность закона Гомпертца следует обсуждать после определения класса сложности: архитектуры, обратных связей, бюджета ремонта, случайности и правила общего отказа. В рассмотренном FPT-классе закон обеспечивает определённое сочетание редкости отказов и ускорения экспозиции; шумовые модели дают другой путь. Для U(t)=t уже получается Вейбулл. Следовательно, сходство смертности не доказывает универсальность механизма для всех сложных систем.','E002,E009,E010,E011,E013')
p('Вклад отчёта. Сопоставлены механизмы, явно отделены предпосылки от выводов и приведён проверенный конструктивный пример с оценками ошибок. Сам FPT-подход, критерий устойчивости и семейство распределений известны. Приоритет конкретных бюджетных оценок и полной динамической критической классификации не установлен; «впервые» не заявляется. Число Lean-теорем не служит мерой научной новизны.','E001,E006,E007,E011,E012,E013')
p('Охват. Это краткий повествовательный обзор выбранных линий, не свод всех публикаций. Использованы тексты издателей, авторские архивы, PMC, arXiv и целевые запросы PubMed. Для [2, 8] сопоставление ограничено аннотациями. Библиографический журнал отдельно отмечает ограниченную выдачу и недоступность API arXiv. Предположения о корреляциях, восстановлении каналов и случайном общем ресурсе требуют отдельного анализа.','E002,E008,E013')
p('Проверка. Математические результаты модели в [13] проверены Lean 4.24.0 / mathlib v4.24.0: 218 теорем, без sorry и дополнительных аксиом. Обзор литературы, шумовые приближения и биологическая применимость этим не сертифицируются. Иллюстрации оригинальные, расчётные. Ответственный автор и независимая научная проверка человеком пока не определены.','E013')
sub('Литература и программные материалы')
refs=[
 ('Brillinger D R (1961). A justification of some common laws of mortality. Trans Soc Actuaries 13:116–119.','https://www.stat.berkeley.edu/~brill/Papers/mortality.pdf','', 'Scanned paper, extreme-value theorems and mortality application'),
 ('Gavrilov L A, Gavrilova N S (2001). The reliability theory of aging and longevity. J Theor Biol 213:527–545.','https://doi.org/10.1006/jtbi.2001.2430','10.1006/jtbi.2001.2430','PubMed abstract; reliability architecture, initial defects and Gompertz/Weibull'),
 ('Sousa T et al. (2010). Dynamic energy budget theory restores coherence in biology. Phil Trans R Soc B 365:3413–3428.','https://doi.org/10.1098/rstb.2010.0166','10.1098/rstb.2010.0166','Section h, equations 2.16–2.17, ageing module'),
 ('Vural D C, Morrison G, Mahadevan L (2014). Aging in complex interdependency networks. Phys Rev E 89:022811.','https://doi.org/10.1103/PhysRevE.89.022811','10.1103/PhysRevE.89.022811','Primary journal PDF and arXiv:1301.6375; dependency network construction and failure simulations'),
 ('Nielsen P Y et al. (2024). The Gompertz Law emerges naturally from the inter-dependencies between sub-components in complex organisms. Sci Rep 14:1196.','https://doi.org/10.1038/s41598-024-51669-5','10.1038/s41598-024-51669-5','Equations 5–7, assumptions of death and exponential window'),
 ('Flietner V et al. (2025). A unifying theory of aging and mortality. Sci Rep 15:28766.','https://doi.org/10.1038/s41598-025-11454-4','10.1038/s41598-025-11454-4','A1–A2, theorem 8, remark 11, bounds 23–24; not an exact solution of the original network'),
 ('Shimoyama N, Hosonuma M (2024). Application of the first exit time stochastic model with self-repair mechanism to human mortality rates. J Math Biol.','https://doi.org/10.1007/s00285-024-02150-4','10.1007/s00285-024-02150-4','Full text, first exit and subsystem minimum with constant repair parameter'),
 ('Cha J H, Finkelstein M (2016). Justifying the Gompertz curve of mortality via the generalized Polya process of shocks. Theor Popul Biol 109:54–62.','https://doi.org/10.1016/j.tpb.2016.03.001','10.1016/j.tpb.2016.03.001','PubMed abstract only, history-dependent shock process; no equation equivalence asserted'),
 ('Yang Y et al. (2023). Damage dynamics and the role of chance in the timing of E. coli cell death. Nat Commun 14:2209.','https://doi.org/10.1038/s41467-023-37930-x','10.1038/s41467-023-37930-x','Damage dynamics and saturating removal model; stochastic inference and limitations'),
 ('Raz N et al. (2026). A damage accumulation model identifies distinct aging regimes across species. Nat Aging 6:1330–1340.','https://doi.org/10.1038/s43587-026-01138-7','10.1038/s43587-026-01138-7','Model section and ballistic versus quasi-steady regimes, no universal empirical theorem'),
 ('Lawley S D (2020). Extreme first passage times for random walks on networks. Phys Rev E 102:062118.','https://doi.org/10.1103/PhysRevE.102.062118','10.1103/PhysRevE.102.062118','Proposition 1 and theorem 4, local power law and extreme Weibull limit'),
 ('Bourguignon M, Silva R B, Cordeiro G M (2014). The Weibull-G Family of Probability Distributions. J Data Sci 12:53–68.','https://doi.org/10.6339/JDS.2014.12(1).1210','10.6339/JDS.2014.12(1).1210','Section 3.2 page 57, exact Weibull-Weibull CDF; shape gamma=1, beta=m'),
 ('Приложенный Lean-проект и журнал проверки. GompertzMain, GompertzSystemFPT, GompertzCriticalReport, GompertzC1RepairStability.','', '', 'All corresponding sources and SHA-256 manifest; verification/final-verification.json'),
 ('Kassis T et al. (2026). Scientific Agent Skills: A Library of Procedural Knowledge for Research Agents. Методический источник.','https://doi.org/10.48550/arXiv.2609.00065','10.48550/arXiv.2609.00065','Procedural skills only; not evidence for mathematical or biological claims')]
sources=[]
for number,(text,url,doi,locator) in enumerate(refs,1):
    para=doc.add_paragraph();para.paragraph_format.space_after=Pt(3)
    run=para.add_run(f'[{number}] '+text+' ');run.font.size=Pt(9)
    if url:link(para,'Источник',url)
    record(f'[{number}] '+text+' '+url,f'E{number:03d}','factual')
    sources.append(dict(evidence_id=f'E{number:03d}',source_type='software' if number==13 else 'report' if number==14 else 'journal_article',
        title=text,authors=(["T. Kassis","V. Agarwal","Y. He","D. Patel","A. M. Brueckner"] if number==14 else []),year=2026 if number in [10,13,14] else int(re.search(r'\((\d{4})\)',text).group(1)),
        identifiers=dict(doi=doi,pmid='',pmcid='',isbn='',url=url),locator=locator,
        confidentiality='restricted' if number==13 else 'public',
        verification=dict(status='unverified',source_opened=True,verified_by='',verified_on='')))
p('ИИ и воспроизводимость. Codex использован для поиска, сопоставления, Lean-доказательств, текста и рисунков; методические skills указаны в [14]. Новые биологические данные не собирались; документ остаётся рабочей редакцией.','E013,E014',small=True)
foot=sec.footer.paragraphs[0];foot.alignment=WD_ALIGN_PARAGRAPH.RIGHT
rr=foot.add_run('Technical report · ');rr.font.size=Pt(8)
fld=OxmlElement('w:fldSimple');fld.set(qn('w:instr'),'PAGE');foot._p.append(fld)
doc.core_properties.title='Когда смертность сложных систем подчиняется закону Гомпертца'
doc.core_properties.author=''
path=OUT/'gompertz-short-technical-report.ru.docx';doc.save(path)
(OUT/'manuscript.md').write_text('\n'.join(md),encoding='utf-8')
(OUT/'equations.json').write_text(json.dumps(eqs,ensure_ascii=False),encoding='utf-8')
with (OUT/'claims.csv').open('w',encoding='utf-8',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(claims[0]));w.writeheader();w.writerows(claims)
(OUT/'source_manifest.json').write_text(json.dumps(dict(schema_version='1.0',sources=sources),ensure_ascii=False,indent=2),encoding='utf-8')
mm=json.loads((PREV/'manuscript_manifest.json').read_text(encoding='utf-8'));mm['document_id']='gompertz-synthesis-2026-12-02'
(OUT/'manuscript_manifest.json').write_text(json.dumps(mm,ensure_ascii=False,indent=2),encoding='utf-8')
for name in ['authorship.json','reporting_coverage.json','consistency_manifest.json']:
    shutil.copy2(PREV/name,OUT/name)
proof=P=PREV/'project'
verification=json.loads((P/'verification/final-verification.json').read_text(encoding='utf-8'))
manifest=json.loads((P/'manifest.json').read_text(encoding='utf-8'))
assert verification['build_passed'] and verification['theorem_count']==218
for name,sha in manifest['modules'].items():assert hashlib.sha256((P/'Mathlib'/name).read_bytes()).hexdigest()==sha
assert 'нулклин' not in (OUT/'manuscript.md').read_text(encoding='utf-8').lower()
print(json.dumps({'docx':str(path),'claims':len(claims),'references':len(refs),'figures':4,
 'native_display_equations':len(eqs),'proofs_unchanged':True},ensure_ascii=False))
