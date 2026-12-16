"""Evidence-bounded narrative review with original analytic figures and native footnotes."""
import ast,csv,hashlib,importlib.util,itertools,json,pathlib,re,shutil,sys,zipfile
ROOT=pathlib.Path(__file__).resolve().parents[2]
sys.path[:0]=[str(ROOT/'work/gompertz-report-deps'),str(ROOT/'work/gompertz-docx-deps')]
sys.stdout.reconfigure(encoding='utf-8')
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from docx import Document
from docx.shared import Inches,Pt,RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from lxml import etree
import latex2mathml.converter,mathml2omml
MATH_NS='http://schemas.openxmlformats.org/officeDocument/2006/math'
OUT=ROOT/'outputs/gompertz-graph-review-2026-12-07';OUT.mkdir(exist_ok=True)
FIG=OUT/'illustrations';FIG.mkdir(exist_ok=True)
SK=pathlib.Path('C:/Users/Admin/.codex/plugins/cache/openai-primary-runtime/documents/26.1204.10027/skills/documents')
sp=importlib.util.spec_from_file_location('notes',SK/'scripts/insert_note.py');notesmod=importlib.util.module_from_spec(sp);sp.loader.exec_module(notesmod)

# No empirical data are simulated or reproduced. All curves are analytic toy models.
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'svg.fonttype':'none'})
colors=['#2b6494','#299077','#ba623a']
fig=plt.figure(figsize=(6.5,2.4));gs=fig.add_gridspec(2,3,height_ratios=[.8,1.7],hspace=.45)
names=['Два обязательных элемента','Два взаимозаменяемых элемента','Альтернативные маршруты']
for j in range(3):
    a=fig.add_subplot(gs[0,j]);a.set(xlim=(0,4),ylim=(-.2,1.2));a.axis('off')
    paths=([[(0,0.5),(1,0.5),(3,0.5),(4,0.5)]] if j==0 else
           [[(0,.5),(.5,0),(2,0),(3.5,0),(4,.5)],[(0,.5),(.5,1),(2,1),(3.5,1),(4,.5)]])
    for path in paths:a.plot(*zip(*path),color='#777777',lw=1)
    pts=[(1,.5),(3,.5)] if j==0 else [(2,0),(2,1)] if j==1 else [(2,1),(1,0),(2,0),(3,0)]
    for x,y in pts:a.scatter([x],[y],s=75,color='white',edgecolor=colors[j],zorder=3)
    a.set_title(names[j],fontsize=8)
    a=fig.add_subplot(gs[1,j]);t=np.linspace(.001,5,500);p=np.exp(-t)
    h=2+0*t if j==0 else 2*(1-p)/(2-p) if j==1 else (1+3*p*p-4*p**3)/(1+p*p-p**3)
    a.plot(t,h,color=colors[j],lw=1.7);a.axhline(2 if j==0 else 1,ls=':',color='#777777',lw=.8)
    a.set(xlim=(0,5),ylim=(0,2.2),xlabel=r'$\lambda t$',ylabel=r'$h/\lambda$')
    a.spines[['top','right']].set_visible(False)
fig.subplots_adjust(left=.07,right=.99,top=.88,bottom=.18,wspace=.42)
for ext in ['png','svg','pdf']:fig.savefig(FIG/('structure.'+ext),dpi=250)
plt.close(fig)

fig,ax=plt.subplots(figsize=(6.5,1.85));t=np.linspace(.001,22,650);lam=.2;n=10;q=.3;m=5
def block_h(t,q):
    p=q*np.exp(-lam*t);return m*n*lam*p*(1-p)**(n-1)/(-np.expm1(n*np.log1p(-p)))
h=block_h(t,q);h0=block_h(np.array([0.]),q)[0]
# Exact tangent of log h at zero, including the survival denominator.
z=(1-q)**n;b=lam*((n-1)*q/(1-q)-1)+h0/m
ax.semilogy(t,h,color=colors[0],label='Начальная исправность q = 0,3')
ax.semilogy(t,block_h(t,1),color=colors[1],label='Все элементы исправны: q = 1')
tt=np.linspace(0,5,100);ax.semilogy(tt,h0*np.exp(b*tt),ls='--',color=colors[2],label='Касательная Гомпертца при t = 0')
ax.axhline(m*lam,color='#777777',ls=':',lw=.8)
ax.set(xlim=(0,22),ylim=(.005,3),xlabel='Возраст t, условные единицы',ylabel='Риск h(t)')
ax.spines[['top','right']].set_visible(False);ax.legend(loc='lower right',frameon=False,fontsize=7.8)
fig.subplots_adjust(left=.10,right=.99,top=.97,bottom=.27)
for ext in ['png','svg','pdf']:fig.savefig(FIG/('redundancy.'+ext),dpi=250)
plt.close(fig)

fig,aa=plt.subplots(1,2,figsize=(6.5,1.8));t=np.linspace(0,15,350);A=.03;b=.4;theta=2
aa[0].semilogy(t,A*np.exp(b*t),label='Типичный индивид: z = 1',color=colors[2])
aa[0].semilogy(t,A*np.exp(b*t)/(1+theta*A/b*np.expm1(b*t)),label='Средний риск выживших',color=colors[0])
aa[0].axhline(b/theta,color='#777777',lw=.8,ls=':');aa[0].set_title('Рост у индивида и плато когорты',fontsize=8)
aa[1].plot(t,.3/(1+2*.3*t),color=colors[0]);aa[1].set_title('Отбор даёт снижение без омоложения',fontsize=8)
for a in aa:
    a.set(xlabel='Возраст t',ylabel='Риск h(t)');a.spines[['top','right']].set_visible(False)
aa[0].legend(frameon=False,fontsize=6.9,loc='upper left');fig.subplots_adjust(left=.09,right=.99,bottom=.29,top=.85,wspace=.42)
for ext in ['png','svg','pdf']:fig.savefig(FIG/('selection.'+ext),dpi=250)
plt.close(fig)

# Exact combinatorial checks of the structural asymptotics used in section 2.
def signature(phi,N):
    states=list(itertools.product([0,1],repeat=N));paths=[];cuts=[]
    for x in states:
        on={i for i,v in enumerate(x) if v};off=set(range(N))-on
        if phi(x) and all(not phi(tuple(0 if k==i else x[k] for k in range(N))) for i in on):paths.append(on)
        if not phi(x) and all(phi(tuple(1 if k==i else x[k] for k in range(N))) for i in off):cuts.append(off)
    ell=min(map(len,paths));r=min(map(len,cuts))
    return dict(r=r,c_r=sum(len(c)==r for c in cuts),ell=ell,d_ell=sum(len(p)==ell for p in paths))
checks={name:signature(phi,N) for name,phi,N in [
    ('series2',lambda x:all(x),2),('parallel2',lambda x:any(x),2),
    ('asymmetric4',lambda x:bool(x[0] or all(x[1:])),4)]}
assert checks['series2']==dict(r=1,c_r=2,ell=2,d_ell=1)
assert checks['parallel2']==dict(r=2,c_r=1,ell=1,d_ell=2)
assert checks['asymmetric4']==dict(r=2,c_r=3,ell=1,d_ell=1)
# Verify reliability polynomial by independent state enumeration at a dense grid.
for pp in np.linspace(.001,.999,200):
    exact=sum(pp**sum(x)*(1-pp)**(4-sum(x)) for x in itertools.product([0,1],repeat=4) if x[0] or all(x[1:]))
    assert abs(exact-(pp+pp**3-pp**4))<1e-12
    val=(1+3*pp**2-4*pp**3)/(1+pp**2-pp**3)
    assert abs(val-1-pp**2*(2-3*pp)/(1+pp**2-pp**3))<1e-12
checks['curves']={'lambda':lam,'n':n,'q':q,'m':m,'h0':float(h0),'exact_log_slope_at_zero':float(b),
 'cohort':{'A':A,'b':.4,'theta':theta},'empirical_data_used':False}
(OUT/'mathematical-checks.json').write_text(json.dumps(checks,indent=2),encoding='utf-8')

doc=Document();sec=doc.sections[0];sec.page_width=Inches(8.5);sec.page_height=Inches(11)
sec.top_margin=sec.bottom_margin=Inches(.75);sec.left_margin=sec.right_margin=Inches(.9)
for name,size in [('Normal',11),('Title',18),('Heading 1',15),('Heading 2',11.5),('Caption',9),('Footnote Text',8.5)]:
    if name not in doc.styles:doc.styles.add_style(name,1)
    st=doc.styles[name];st.font.name='Times New Roman';st.font.size=Pt(size);st.font.color.rgb=RGBColor(0,0,0)
    rf=st.element.get_or_add_rPr().get_or_add_rFonts()
    for attribute in list(rf.attrib):
        if attribute.endswith('Theme'):del rf.attrib[attribute]
    for key in ['ascii','hAnsi','eastAsia','cs']:rf.set(qn('w:'+key),'Times New Roman')
    st.paragraph_format.line_spacing=1.05;st.paragraph_format.space_after=Pt(5 if name!='Footnote Text' else 2)
    for el in list(st.element.xpath('.//w:pBdr')):el.getparent().remove(el)
for name in ['Title','Heading 1','Heading 2']:doc.styles[name].paragraph_format.keep_with_next=True
helper=ast.parse((ROOT/'work/build_checked_docx.py').read_text(encoding='utf-8'))
exec(compile(ast.Module(body=[n for n in helper.body if isinstance(n,ast.FunctionDef) and n.name in ['add_math','link']],type_ignores=[]),'math_helpers','exec'),globals())
refs={}
def ref(key,title,authors,year,journal,doi,locator,access='full text',url=None):
    refs[key]=dict(evidence_id=key,source_type='journal_article',title=title,authors=authors,year=year,
      identifiers={'doi':doi,'pmid':'','pmcid':'','isbn':'','url':url or 'https://doi.org/'+doi},
      locator=locator,access=access,confidentiality='public',
      verification={'status':'unverified','source_opened':True,'verified_by':'','verified_on':''},
      citation=f'{", ".join(authors)}. “{title}.” {journal} ({year}). {locator}.')
ref('E001','Diversity of ageing across the tree of life',['Owen R. Jones et al.'],2014,'Nature 505: 169–173','10.1038/nature12789','Fig. 1; pp. 170–172')
ref('E002','Aging – What it is and how to measure it',['Maryam Keshavarz','Kan Xie','Daniele Bano','Dan Ehninger'],2023,'Mechanisms of Ageing and Development 213: 111837','10.1016/j.mad.2023.111837','Fig. 1; Box 1')
ref('E003','Redundancy and Biological Aging',['H. A. Johnson'],1963,'Science 141: 910–912','10.1126/science.141.3584.910','Аннотация PubMed','abstract only')
ref('E004','The reliability theory of aging and longevity',['Leonid A. Gavrilov','Natalia S. Gavrilova'],2001,'Journal of Theoretical Biology 213: 527–545','10.1006/jtbi.2001.2430','Разделы 3–4; Appendix A')
ref('E005','Probabilistic Logics and the Synthesis of Reliable Organisms From Unreliable Components',['John von Neumann'],1956,'Automata Studies, ed. C. E. Shannon and J. McCarthy, 43–98','10.1515/9781400882618-003','Метаданные издателя','metadata only')
refs['E005']['source_type']='chapter'
ref('E006','Hazard rate ordering of order statistics and systems',['Jorge Navarro','Moshe Shaked'],2006,'Journal of Applied Probability 43: 391–408','10.1239/jap/1152413730','Раздел 3; Table 1, system 16; Samaniego signature')
ref('E007','The evolution of senescence in multi-component systems',['Robert A. Laird','Thomas N. Sherratt'],2010,'BioSystems 99: 130–139','10.1016/j.biosystems.2009.10.008','Аннотация; series, parallel and cascade architectures')
ref('E008','Exploring Patterns of Human Mortality and Aging: A Reliability Theory Viewpoint',['Leonid A. Gavrilov','Natalia S. Gavrilova'],2024,'Biochemistry (Moscow) 89: 341–355','10.1134/S0006297924020123','Аннотация журнала','abstract only')
ref('E009','The Gompertz Law emerges naturally from the inter-dependencies between sub-components in complex organisms',['Pernille Yde Nielsen et al.'],2024,'Scientific Reports 14: 1196','10.1038/s41598-024-51669-5','Assumptions 4–5; Mortality rate in a Mean field model, eqs. 5–7')
ref('E010','Increased Network Interdependency Leads to Aging',['Dervis Can Vural','Greg Morrison','L. Mahadevan'],2013,'arXiv:1301.6375','10.48550/arXiv.1301.6375','Аннотация; модель зависимостей','abstract and prior supplied preprint')
ref('E011','A damage accumulation model identifies distinct aging regimes across species',['Naveh Raz et al.'],2026,'Nature Aging 6: 1330–1340','10.1038/s43587-026-01138-7','Species show different aging regimes; Discussion')
ref('E012','Extreme first-passage times for random walks on networks',['Sean D. Lawley'],2020,'Physical Review E 102: 062118','10.1103/PhysRevE.102.062118','Proposition 1; Theorem 4; аннотация издателя')
ref('E013',"Testing Finch’s hypothesis: The role of organismal modularity on the escape from actuarial senescence",['Connor Bernard','Aldo Compagnoni','Roberto Salguero-Gómez'],2020,'Functional Ecology 34: 88–106','10.1111/1365-2435.13486','Results; Discussion, sections 4.1–4.2')
ref('E014','The case for negative senescence',['James W. Vaupel','Annette Baudisch','Martin Dölling','Deborah A. Roach','Jutta Gampe'],2004,'Theoretical Population Biology 65: 339–351','10.1016/j.tpb.2003.12.003','Аннотация; модели роста и распределения ресурсов')
ref('E015','Age, stage and senescence in plants',['Hal Caswell','Roberto Salguero-Gómez'],2013,'Journal of Ecology 101: 585–595','10.1111/1365-2745.12088','Summary; age × stage model')
ref('E016','A duality in aging: the equivalence of mortality models based on radically different concepts',['Anatoli I. Yashin','James W. Vaupel','Ivan A. Iachine'],1994,'Mechanisms of Ageing and Development 74: 1–14','10.1016/0047-6374(94)90094-9','Propositions 1–2; Discussion')
ref('E017','Scientific Agent Skills: A Library of Procedural Knowledge for Research Agents',['Timothy Kassis','Vinayak Agarwal','Yuhuan He','Darshil Patel','Aubrey M. Brueckner'],2026,'arXiv:2609.00065','10.48550/arXiv.2609.00065','Методический источник; не свидетельство о старении')
refs['E017']['source_type']='report'
ref('E018','Локальные математические выводы и воспроизводимые иллюстрации',[''],2026,'Материалы настоящего обзора','','Разделы 2–6; build_review.py; mathematical-checks.json',url='')
refs['E018']['source_type']='software';refs['E018']['identifiers']['url']='';refs['E018']['authors']=[]
claims=[];md=[];eqs=[];note_tasks=[];section='';used={}
def record(text,ev,kind='interpretive'):
    cid=f'C{len(claims)+1:03d}';claims.append(dict(claim_id=cid,section=section,claim_kind=kind,
     claim_text_sha256=hashlib.sha256(' '.join(text.split()).encode()).hexdigest(),evidence_ids=ev.replace(',',';'),
     verification_status='unverified',uncertainty='not_estimated',analysis_intent='not_applicable'))
    md.append(text+f' [claim:{cid}] [evidence:{ev}]\n')
def foot(p,key):
    marker=f'[[FN{len(note_tasks)+1:03d}]]';p.add_run(marker)
    r=refs[key];first=key not in used;used[key]=True
    text=r['citation'] if first else f'{r["authors"][0]}, “{r["title"]},” {r["locator"]}.'
    note_tasks.append((marker,text,r['title'],r['identifiers']['url']))
def p(text,ev='E018',cite=(),small=False):
    para=doc.add_paragraph();rr=para.add_run(text)
    if small:rr.font.size=Pt(9)
    for index,k in enumerate(cite):
        if index:
            separator=para.add_run(', ');separator.font.superscript=True
        foot(para,k)
    record(text,ev);return para
def eq(tex,ev='E018'):
    para=doc.add_paragraph();para.alignment=WD_ALIGN_PARAGRAPH.CENTER;para.paragraph_format.space_after=Pt(5)
    add_math(para,tex,11);eqs.append(tex);record('$$'+tex+'$$',ev,'result')
def h(text,first=False):
    global section
    section=text;para=doc.add_paragraph(text,'Title' if first else 'Heading 1');para.paragraph_format.page_break_before=not first
    md.append('# '+text+'\n')
def sub(text):doc.add_paragraph(text,'Heading 2');md.append('## '+text+'\n')
def pic(stem,caption):
    para=doc.add_paragraph();para.alignment=WD_ALIGN_PARAGRAPH.CENTER;para.paragraph_format.keep_with_next=True
    run=para.add_run();run.add_picture(str(FIG/(stem+'.png')),width=Inches(6.55))
    run._r.xpath('.//wp:docPr')[0].set('descr',caption)
    para=doc.add_paragraph(caption,'Caption');record(caption,'E018','method')
def table(rows,widths):
    tb=doc.add_table(rows=0,cols=len(widths));tb.autofit=False
    for col,w in zip(tb.columns,widths):col.width=Inches(w)
    for i,row in enumerate(rows):
        cells=tb.add_row().cells
        for j,text in enumerate(row):
            cell=cells[j];cell.width=Inches(widths[j]);cell.vertical_alignment=1
            para=cell.paragraphs[0];rr=para.add_run(text);rr.bold=i==0;rr.font.size=Pt(9.5)
            para.paragraph_format.space_before=Pt(3);para.paragraph_format.space_after=Pt(3)
            pr=cell._tc.get_or_add_tcPr();bd=OxmlElement('w:tcBorders')
            for edge in ['top','left','bottom','right']:
                el=OxmlElement('w:'+edge);el.set(qn('w:val'),'single');el.set(qn('w:color'),'D9D9D9');el.set(qn('w:sz'),'4');bd.append(el)
            pr.append(bd)
            if i==0:sh=OxmlElement('w:shd');sh.set(qn('w:fill'),'E9EFF4');pr.append(sh)
        trpr=cells[0]._tc.getparent().get_or_add_trPr();trpr.append(OxmlElement('w:cantSplit'))
        if i==0:trpr.append(OxmlElement('w:tblHeader'))
    return tb

h('Почему формы смертности различаются',True)
p('Краткий литературный обзор и программа доказательств. 7 декабря 2026 г.',small=True)
p('Единого закона Гомпертца для всех сложных систем ожидать нельзя: наблюдаются рост, плато и снижение риска. Более обоснованная цель — общая теория, которая из устройства системы, динамики её компонентов и условий наблюдения выводит разные режимы. Теория надёжности уже решает существенную часть этой задачи, но при ограничениях на ремонт, рост и зависимости.','E001,E004',cite=['E001'])
sub('Что именно требуется объяснить')
p('Время смерти T — момент первого попадания в множество неработоспособных состояний, то есть first passage time (FPT). Выживаемость S(t)=P(T>t), плотность f(t)=−S′(t), риск h(t)=f(t)/S(t). Гомпертц означает h(t)=Aeᵇᵗ, A,b>0; Вейбулл — h(t)=k tᵏ⁻¹/ηᵏ, k,η>0. При k>1 последний тоже описывает старение. Постоянный или падающий h характеризует актуарное старение; этого недостаточно для вывода о состоянии всех тканей.','E002,E018',cite=['E002'])
p('Jones et al. сравнили взрослые траектории 46 видов и обнаружили несколько форм смертности. Рассматриваемые интервалы ограничены: от зрелости до возраста, когда остаётся 5 % взрослых. Деревья не образуют одну однородную группу. Часть растительных траекторий восстановлена из моделей стадий и размеров; сами авторы предупреждают о возможных артефактах такой реконструкции.','E001')
sub('Насколько идея уже разработана')
p('Связь резервирования со старением обсуждал Johnson ещё в 1963 г. Работа фон Неймана 1956 г. относится к надёжности вычисления из ненадёжных элементов; это общий фундамент, а не вывод возрастной смертности.','E003,E005',cite=['E003','E005'])
p('Ближайший прямой предшественник — Гаврилов и Гаврилова (2001): из невосстанавливаемых резервных элементов получаются степенной риск, приближение Гомпертца при начальных дефектах и позднее плато. Значит, объединить Гомпертца, Вейбулла и плато через резервирование уже удалось; распространить этот вывод на произвольные живые системы эта модель не позволяет.','E004',cite=['E004'])
p('Главный вывод обзора: искать следует классы универсальности при явных предпосылках, а не одну кривую для всего, что называют «сложным». Слово «сложность» нужно заменить измеримыми характеристиками функций, резервов, взаимодействий и обновления.','E018')

h('1. Что можно строго вывести из структуры')
p('Пусть система конечна, работает при всех исправных элементах и отказывает при всех неисправных. Её работоспособность монотонна по исправности элементов, элементы независимы, невосстанавливаемы и имеют одинаковую постоянную интенсивность отказа λ>0. Граф дополняется правилом работы: достаточно ли одного маршрута или нужны все органы. R(p) — вероятность работы при независимой исправности каждого элемента с вероятностью p. Это классический полином надёжности.','E006,E018',cite=['E006'])
eq(r'p=e^{-\lambda t},\qquad S(t)=R(p),\qquad h(t)=\lambda\frac{pR^{\prime}(p)}{R(p)}.')
p('Минимальный разрез — набор отказов, уже достаточный для смерти, причём ни один отказ из набора убрать нельзя. Пусть r — наименьший размер такого набора, cᵣ — число наборов размера r. Минимальный работоспособный набор определяется аналогично; ℓ — его наименьший размер, dℓ — число наборов размера ℓ.','E018')
eq(r'1-R(p)\sim c_r(1-p)^r\ (p\uparrow1),\qquad R(p)\sim d_{\ell}p^{\ell}\ (p\downarrow0).')
eq(r'h(t)\sim r c_r\lambda^r t^{r-1}\ (t\downarrow0),\qquad h(t)\longrightarrow\ell\lambda\ (t\to\infty).')
p('Доказательство. В начале ведущий вклад дают события с минимальным числом отказов; пересечения разных минимальных наборов имеют более высокий порядок. В конце остаются конфигурации с минимальным числом исправных элементов. Подстановка в полиномиальную формулу риска даёт оба предела. Это ранний режим типа Вейбулла и позднее плато, а не два точных закона на всей оси времени.','E018')
pic('structure','Рисунок 1. Три точные модели при одинаковом λ. Справа работают один элемент ИЛИ цепь из трёх: R(p)=p+p³−p⁴. Риск сначала растёт, затем снижается к λ. Схемы и кривые рассчитаны, данные не использованы.')
p('Параметры r и ℓ не определяют промежуточную форму: знак h′ противоположен знаку производной по p функции pR′/R. Число узлов и средняя степень не заменяют R(p). Известна и сигнатура системы — вероятности смерти при первом, втором и последующих отказах одинаковых независимых элементов с непрерывными сроками жизни. Последовательную, параллельную и каскадную архитектуры в контексте старения уже сравнивали Laird и Sherratt.','E006,E007,E018',cite=['E007'])

h('2. Откуда появляется режим Гомпертца')
p('Прозрачный пример в духе Гавриловых: m обязательных блоков последовательно; внутри каждого n взаимозаменяемых элементов. Элемент изначально исправен с вероятностью q, затем отказывает с интенсивностью λ; независимость сохраняется. Условимся, что система работала в возрасте ноль. Тогда','E004,E018')
eq(r'S(t)=\left[\frac{1-(1-qe^{-\lambda t})^n}{1-(1-q)^n}\right]^m,\quad h(t)=\frac{mn\lambda q e^{-\lambda t}(1-qe^{-\lambda t})^{n-1}}{1-(1-qe^{-\lambda t})^n}.')
p('При q=1 начало имеет степенной риск. При 0<q<1 на интервале, где знаменатель близок к единице и квадратичный остаток разложения log h мал, получается h≈Aeᵇᵗ: A=mnλq(1−q)ⁿ⁻¹, b=λ(nq−1)/(1−q). Нужно nq>1, но одного этого неравенства для широкого окна недостаточно. При любом фиксированном n поздний предел равен mλ.','E004,E018')
pic('redundancy','Рисунок 2. Одинаковая архитектура, разные начальные резервы: m=5, n=10, λ=0,2. Пунктир — точная касательная к log h при q=0,3, продолженная как экспонента. Её отклонение показывает, почему «почти Гомпертц» требует оценки интервала, а не одного наклона.')
p('Это семейство имеет и строгий гомперцевский масштабный предел. Зафиксируем 0<q<1, a,b>0; положим λₙ=b(1−q)/(nq) и выберем целые mₙ так, что mₙ(1−q)ⁿ→a/b. Тогда при каждом фиксированном t≥0 выживаемость стремится к закону Гомпертца.','E018')
eq(r'S_n(t)\longrightarrow\exp\left[-\frac{a}{b}(e^{bt}-1)\right].')
p('Доказательство: zₙ(t)=(1−q exp(−λₙt))ⁿ удовлетворяет zₙ(t)/zₙ(0)→exp(bt), zₙ(0)→0. Разность mₙ[log(1−zₙ(t))−log(1−zₙ(0))] стремится к −(a/b)(exp(bt)−1). Предел n→∞ здесь предшествует большому возрасту. Приоритет этого элементарного предела не заявляется.','E018')
p('Модели взаимодействий дают другой путь: Vural et al. моделируют отказы, ремонт и каскады; Nielsen et al. получают экспоненту из взаимного усиления отказов, но отдельно предполагают пропорциональность смертности доле отказов. Обзор Гавриловых 2024 г. продолжает линию теории надёжности; полного текста этой работы здесь не оценивали.','E008,E009,E010',cite=['E010','E009','E008'])

h('3. Общая схема FPT и её границы')
p('Для марковской модели зададим граф живых состояний, матрицу интенсивностей Q(t) внутри него и переходы в смерть. Это другой граф, чем граф органов. Если u(t) — строка безусловных вероятностей живых состояний, 1 — столбец единиц, а d=−Q1 — вектор интенсивностей перехода в смерть, то','E018')
eq(r'u^{\prime}=uQ,\quad S=u\mathbf1,\quad \pi=u/S,\qquad h=\pi d.')
p('Доказательство: S′=uQ1=−ud; деление на S даёт формулу. Риск выведен как поток вероятности через границу смерти. Однако сама формула не выбирает закон: требуется описать переходы, ремонт, рост и смертельные конфигурации. При конечной постоянной Q риск ограничен max dᵢ, поэтому не может расти как Aeᵇᵗ при t→∞. При неприводимости живого класса и достижимой смерти предельное условное распределение даёт плато.','E018')
sub('Как получить несколько законов из одной конструкции')
p('Пусть локальная вероятность отказа к малому внутреннему времени u имеет F(u)∼Kuᵐ, K>0, m>0. Для n независимых каналов с общими детерминированными неубывающими часами u=aₙU(t), где U≥0, U(0)=0, aₙ>0 и naₙᵐ→1, первый отказ даёт Sₙ(t)=[1−F(aₙU(t))]ⁿ. Логарифмирование даёт следующий предел; для риска дополнительно требуется F′(u)∼Km uᵐ⁻¹ и U класса C¹. Это частный путь, согласующийся с теорией экстремальных FPT.','E012,E018',cite=['E012'])
eq(r'S_{\infty}=e^{-KU^m},\qquad h_{\infty}=KmU^{m-1}U^{\prime}.')
p('При U(t)=Dtᵖ, D,p>0, получается степенной риск tᵐᵖ⁻¹: рост, постоянство или снижение определяются знаком mp−1. При U∼Deᵇᵗ и U′∼bDeᵇᵗ, b>0, получается h∼KmbDᵐeᵐᵇᵗ. Это доказанный перенос формы часов в форму риска; экспоненциальные часы ещё нужно вывести из механики конкретной системы. Графовые кратчайшие пути до локального отказа могут определять m, но m нельзя автоматически отождествлять с размером разреза из раздела 1.','E018')
sub('Почему одного графа недостаточно')
p('Контрпример: оставим n обязательных элементов и зададим каждому интенсивность g(t)/n. Независимость даёт S(t)=exp[−∫₀ᵗg(s)ds], то есть h(t)=g(t). Один граф допускает любую неотрицательную локально интегрируемую форму риска. Поэтому универсальная классификация по одной топологии без ограничений на динамику невозможна.','E018')
p('Даже положительная мода повреждений недостаточна. Для вектора повреждений x в линеаризации x′=(βW−δI)x матрица W задаёт неотрицательные неприводимые зависимости, β — усиление, δ — скорость ремонта, ρ(W) — спектральный радиус. Порог βρ(W)>δ даёт растущую моду, но не закон смерти. Нужны связь с FPT и контроль нелинейного остатка; знак порога нельзя выводить из одного слова «сложность».','E018')

h('4. Почему возможны плато и снижение')
sub('Растущие и обновляющиеся системы')
p('У дерева граф меняется: появляются новые модули, часть ветвей теряется без смерти целого, а размер влияет на уязвимость. Vaupel et al. вывели возможность отрицательного старения в моделях роста и распределения ресурсов. Caswell и Salguero-Gómez показали значение совместного учёта возраста и стадии. Эти работы не утверждают, что любое дерево или любое увеличение размера снижает смертность.','E014,E015',cite=['E014','E015'])
p('Гипотезу о защите благодаря модульности уже проверяли Bernard et al.: поддержка получена для растений, результаты для животных смешанные. Это сравнительные ассоциации, не доказательство причинности. Функциональная автономность модулей не равна стандартному показателю сообществ графа Q: нужны границы распространения повреждений и реальные заменяемые функции.','E013',cite=['E013'])
sub('Отбор среди выживших меняет наблюдаемую кривую')
p('Пусть z обозначает фиксированный тип организма, h_z — его риск, h_c — риск когорты, а Eₜ — среднее среди доживших до t. При допустимости дифференцирования под интегралом выполняется','E018')
eq(r'h_c=\mathbb E_t[h_z],\qquad h_c^{\prime}=\mathbb E_t[h_z^{\prime}]-\operatorname{Var}_t(h_z).')
p('Доказательство: доля типа среди живых имеет производную w′z=(h_c−h_z)wz. Подставляем её в производную среднего. Отрицательный вклад дисперсии может компенсировать индивидуальный рост риска. Yashin, Vaupel и Iachine доказали ещё более сильную неидентифицируемость: разные модели врождённой и приобретённой уязвимости дают одну форму наблюдаемой смертности.','E016,E018',cite=['E016'])
pic('selection','Рисунок 3. Гамма-неоднородность: E[z]=1, Var(z)=θ=2. Слева h_z=zA exp(bt), A=0,03, b=0,4: средний риск стремится к b/θ. Справа h_z=0,3z постоянен у каждого индивида, но средний риск убывает. Это расчётные примеры отбора, не омоложение.')
p('Следовательно, плато или снижение нельзя однозначно приписать модульности, ремонту или отсутствию старения отдельных организмов. Для растительных траекторий дополнительно требуется отделить реальную возрастную зависимость от переходов между размерами и стадиями.','E001,E015,E016')

h('5. Какую общую теорему стоит искать')
p('Уже существует не один универсальный закон, а набор аппаратов: теория надёжности и сигнатур для фиксированной структуры, FPT для стохастической динамики, возрастно-стадийные модели и теория неоднородности для наблюдаемых когорт. Свести их к одному экспоненциальному риску нельзя. Можно построить согласованную классификацию в явно заданном семействе моделей.','E004,E006,E012,E015,E016,E018')
p('Близкий современный пример — Raz et al. (2026): в модели образования повреждений и насыщаемого удаления различаются баллистический режим с риском типа Вейбулла и квазистационарный режим с ростом типа Гомпертца. Вывод основан на подгонке общей модели к данным ряда видов и требует экспериментальной проверки; это не классификация по графу и не доказательство для всей биосферы.','E011',cite=['E011'])
table([
 ['Что измерять','Что это позволяет проверять'],
 ['Минимальные разрезы и работоспособные наборы; их числа и распределения','Ранний порядок отказа и поздний предел в фиксированной модели; раздел 1.'],
 ['Начальные дефекты и резерв внутри модулей','Наличие и ширину гомперцевского окна; раздел 2.'],
 ['Взвешенные зависимости отказов и ремонта; общий шум','Возможность каскада и применимость независимости; один спектральный радиус недостаточен.'],
 ['Создание, замена и потеря модулей; изменение критерия смерти','Пределы применимости конечной невосстанавливаемой модели.'],
 ['Разброс начальных состояний и индивидуальных скоростей','Отличие внутрисистемной динамики от отбора среди выживших.']
 ],[2.75,3.8])
record('Параметры для проверки: разрезы и пути, исходный резерв, зависимости и ремонт, обновление модулей, неоднородность.','E018')
sub('Последовательность доказательства')
p('Сначала фиксируются смысл узлов, критерий смерти и допустимые переходы. Затем доказываются структурные асимптотики, отдельно оцениваются кинетика ремонта и роста и только после этого выводится FPT. Для Гомпертца нужен результат с явным окном и оценкой |h/(Aeᵇᵗ)−1|≤ε. Вне окна нужно описать следующий режим. Для проверки причин нужны повторные измерения повреждений, резервов и размеров, а не только итоговая кривая смертности.','E018')
p('Возможный вклад нашей работы — такая условная теорема с вычислимыми границами применимости для выбранного класса обновляемых сетей. Общая идея резервирования, связь модульности со старением и объединение Вейбулла, Гомпертца и плато новыми не являются. Отсутствие аналогичной теоремы для конкретного нового класса этим обзором не установлено.','E004,E007,E013,E018')
sub('Охват и статус')
p('Это целевой нарративный обзор, не исчерпывающий систематический поиск. Использованы приложенные статьи, поиск по названиям и DOI в PubMed, arXiv и на сайтах издателей, а также связанные первичные работы; дата поиска 07.12.2026. Для Johnson (1963) и Гавриловых (2024) оценены аннотации, для фон Неймана — метаданные. Приложенная русская записка о надёжности — вторичный разбор, не первичная статья Гавриловых.','E003,E005,E008,E018',small=True)
p('Формулы сопровождаются выводами; примеры проверены перечислением состояний и численным контролем тождеств. Новые утверждения этого обзора в Lean не формализованы. Текст и рисунки подготовлены с Codex и методиками Scientific Agent Skills; независимая научная проверка человеком не выполнена.','E017,E018',cite=['E017'],small=True)

footer=sec.footer.paragraphs[0];footer.alignment=WD_ALIGN_PARAGRAPH.RIGHT
rr=footer.add_run('Литературный обзор, рабочая редакция   ');rr.font.size=Pt(8)
field=OxmlElement('w:fldSimple');field.set(qn('w:instr'),'PAGE');footer._p.append(field)
doc.core_properties.title='Почему формы смертности различаются: структура, динамика и FPT';doc.core_properties.author=''
path=OUT/'mortality-structure-literature-review.ru.docx';doc.save(path)
for i,(marker,text,title,url) in enumerate(note_tasks):
    tmp=OUT/'notes-working.docx'
    notesmod.insert_note(str(path),str(tmp),'footnote',marker,text,link_text=title if url else None,link_url=url or None)
    tmp.replace(path)
(OUT/'manuscript.md').write_text('\n'.join(md),encoding='utf-8')
(OUT/'source_manifest.json').write_text(json.dumps({'schema_version':'1.0','sources':[{k:v for k,v in r.items() if k not in ['access','citation']} for r in refs.values()]},ensure_ascii=False,indent=2),encoding='utf-8')
with (OUT/'claims.csv').open('w',encoding='utf-8',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(claims[0]));w.writeheader();w.writerows(claims)
(OUT/'equations.json').write_text(json.dumps(eqs,ensure_ascii=False,indent=2),encoding='utf-8')
previous=ROOT/'outputs/gompertz-synthesis-2026-12-02'
mm=json.loads((previous/'manuscript_manifest.json').read_text(encoding='utf-8'));mm.update(document_id='mortality-structure-review-2026-12-07',study_design='narrative_literature_review')
(OUT/'manuscript_manifest.json').write_text(json.dumps(mm,ensure_ascii=False,indent=2),encoding='utf-8')
for name in ['authorship.json','reporting_coverage.json']:
    shutil.copy2(previous/name,OUT/name)
(OUT/'reporting_coverage.json').write_text(json.dumps({'document_type':'narrative_literature_review','applicable_empirical_reporting_guideline':None,'rationale':'Targeted narrative synthesis and mathematical proof sketches; not a systematic review or empirical study.','human_approval':'pending'},indent=2),encoding='utf-8')
(OUT/'consistency_manifest.json').write_text(json.dumps({'schema_version':'1.0','methods':[],'results':[],'numeric_facts':[]},indent=2),encoding='utf-8')
(OUT/'search-scope.json').write_text(json.dumps({'date':'2026-12-07','type':'targeted narrative review','exhaustive':False,
 'sources':['user-supplied PDFs','PubMed','arXiv','primary publisher and author pages'],
 'queries':['Gavrilov Gavrilova reliability Gompertz Weibull','network aging topology mortality','Testing Finch hypothesis modularity senescence','negative senescence growth','Age stage senescence plants','A duality in aging','damage accumulation model distinct aging regimes'],
 'limits':['No reconciled systematic screening counts','Johnson1963 and Gavrilov2024 abstract only','von Neumann1956 metadata only','Human source verification pending'],
 'source_note':'gompertz_reliability_aging.pdf is a secondary note, not a Gavrilov primary paper'},ensure_ascii=False,indent=2),encoding='utf-8')
assert 'нулклин' not in (OUT/'manuscript.md').read_text(encoding='utf-8').lower()
print(json.dumps({'docx':str(path),'claims':len(claims),'sources':len(refs),'footnotes':len(note_tasks),'figures':3,'display_equations':len(eqs)},ensure_ascii=False))
