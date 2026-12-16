"""Concise report with editable OMML equations and claim/source provenance."""
import ast,csv,hashlib,json,pathlib,re,sys,zipfile
ROOT=pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'work/gompertz-docx-deps'))
sys.stdout.reconfigure(encoding='utf-8')
from docx import Document
from docx.shared import Inches,Pt,RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from lxml import etree
import latex2mathml.converter,mathml2omml
MATH_NS='http://schemas.openxmlformats.org/officeDocument/2006/math'
OUT=ROOT/'outputs/gompertz-local-stability-2026-12-02'
COUNT=193+sum(len(re.findall(r'^(?:theorem|lemma)\s+',p.read_text(encoding='utf-8'),re.M))
              for p in OUT.glob('*.lean') if p.stem!='GompertzAll')
doc=Document();sec=doc.sections[0]
sec.page_width=Inches(8.5);sec.page_height=Inches(11)
sec.top_margin=sec.bottom_margin=Inches(.65)
sec.left_margin=sec.right_margin=Inches(.75)
for name,size in [('Normal',11),('Title',18),('Heading 1',15),('Heading 2',11.5)]:
    st=doc.styles[name];st.font.name='Times New Roman';st.font.size=Pt(size)
    st.font.color.rgb=RGBColor(0,0,0);st.paragraph_format.line_spacing=1.02
    st.paragraph_format.space_after=Pt(5)
    for node in list(st.element.xpath('.//w:pBdr')):node.getparent().remove(node)
for name in ['Title','Heading 1','Heading 2']:doc.styles[name].paragraph_format.keep_with_next=True
helper=ast.parse((ROOT/'work/build_checked_docx.py').read_text(encoding='utf-8'))
exec(compile(ast.Module(body=[n for n in helper.body if isinstance(n,ast.FunctionDef)
    and n.name in ['add_math','body','link']],type_ignores=[]),'native_math_helpers','exec'),globals())
claims=[];md=[];eqs=[];current_section=''
def block(kind,text,evidence='E001'):
    if kind=='eq':
        p=doc.add_paragraph();p.alignment=WD_ALIGN_PARAGRAPH.CENTER
        p.paragraph_format.keep_together=True;add_math(p,text,11);eqs.append(text);line='$$'+text+'$$'
    else:
        body(text,10 if kind=='small' else 11);line=text
    cid=f'C{len(claims)+1:03d}'
    claims.append(dict(claim_id=cid,section=current_section,
        claim_text_sha256=hashlib.sha256(' '.join(line.split()).encode()).hexdigest(),
        evidence_ids=evidence.replace(',',';'),verification_status='unverified',claim_kind='result',
        uncertainty='not_applicable',analysis_intent='not_applicable'))
    md.append(line+f' [claim:{cid}] [evidence:{evidence}]\n')
def heading(t,first=False):
    global current_section
    current_section=t
    p=doc.add_paragraph(t,style='Title' if first else 'Heading 1')
    p.paragraph_format.page_break_before=not first
    md.append('# '+t+'\n')
heading('Условия гомперцевской смертности и устойчивости ремонта',True)
block('small','Technical report · 2 декабря 2026 · Рабочая редакция для научной проверки','E002')
block('p','Главный результат — достаточные условия двух разных исходов: устойчивости ремонта около равновесия и гомперцевского окна смертности при росте повреждений. Сложность системы сама по себе этих условий не обеспечивает. Все результаты ниже относятся к заданной математической модели. [1]')
block('eq',r"x'=s+\beta x-kRx,\qquad R'=J(x,R)-\mu R-ckRx,\qquad U'=\kappa x,\quad U(0)=0.")
block('p',r'$x$ — активность повреждений; $R$ — ресурс ремонта; $U$ — накопленное воздействие. Положительные $s,\beta,k,\mu,c,\kappa$ задают фоновое повреждение, самораспространение, ремонт, утечку и затраты ресурса, масштаб событий. Предполагаются $x(0)>0$, $R(0)\ge0$.')
block('p',r'Для глобального растущего режима $J$ локально липшицева и неотрицательна в квадранте; $J=J_0+qx+\epsilon$, $J_0>0$, $q\ge0$, $|\epsilon|\le B$. Положим')
block('eq',r'b=\beta-q/c>0,\qquad M=\max\{R(0),(J_0+B)/\mu,q/(ck)\},')
block('eq',r'G=|s-J_0/c|+(b+\mu)M/c+B/c,\quad L=G/b+M/c,\quad C_-=x(0)-R(0)/c-G/b.')
block('p',r'Решение существует на всей полуоси и $0\le R\le M$. Замена $y=x-R/c$ сокращает ремонтный поток и даёт $y\prime=by+g$, $|g|\le G$. Отсюда существуют $C\ge0$ и оценка $|x-Ce^{bt}|\le L$. Сертификат $C_->0$ обеспечивает $C>0$: экспоненциальный рост здесь является выводом из бюджета.')
block('p',r'Связь с гибелью задаётся отдельно. Имеются $n\ge1$ независимых пуассоновских каналов единичной интенсивности; каждый отказывает после $m\ge1$ необратимых событий, система — при первом отказе; $n,m$ целые. Это модель экстремального FPT — времени первого достижения порога; родственные сетевые постановки рассматриваются в [2].','E001,E003')
block('eq',r'T_n=\inf\{t\ge0:\max_{i\le n}N_i(a_nU(t))\ge m\},\qquad na_n^m=1,\quad a_n>0,')
block('eq',r'E_{m-1}(u)=\sum_{j=0}^{m-1}\frac{u^j}{j!},\quad Q_m(u)=e^{-u}E_{m-1}(u),\quad S_n=Q_m(a_nU)^n,')
block('eq',r'h_n=-S_n^{\prime}/S_n=\frac{U^{m-1}U^{\prime}}{(m-1)!E_{m-1}(a_nU)},\qquad S_\infty=e^{-U^m/m!}.')
block('p',r'Точная вероятность выживания выведена из события FPT и законов каналов. Предел риска доказан отдельно от сходимости выживаемости. При $C>0$ гомперцевское приближение имеет показатель $\gamma=mb$; конечный интервал его точности задаётся явными оценками ошибок. Независимость, необратимость событий и масштабирование каналов остаются предпосылками.')

heading('Локальный критерий для произвольного восполнения')
block('p',r'Пусть теперь $J\in C^1$ произвольна: аффинное представление и глобальная оценка источника в этом разделе не требуются. Рассмотрим равновесие $(x_e,R_e)$ при $x_e>0$, $k>0$. Введём главную изоклину повреждений и баланс ресурса вдоль неё')
block('eq',r'\rho(x)=\frac{\beta+s/x}{k},\qquad \Phi(x)=J(x,\rho(x))-(\mu+ckx)\rho(x).')
block('p',r'В равновесии $R_e=\rho(x_e)$ и $\Phi(x_e)=0$. Обозначения $J_x,J_R$ относятся к частным производным в $(x_e,R_e)$. Якобиан исходной системы равен')
block('eq',r'A=\begin{pmatrix}-s/x_e&-kx_e\\J_x-ckR_e&J_R-\mu-ckx_e\end{pmatrix},\qquad \det A=kx_e\Phi^{\prime}(x_e).')
block('p','Теорема. Следующие строгие неравенства достаточны для локальной экспоненциальной устойчивости нелинейного равновесия:')
block('eq',r'\Phi^{\prime}(x_e)>0,\qquad \operatorname{tr}A=-s/x_e-\mu-ckx_e+J_R<0.')
block('p',r'Утверждение включает существование решений для всех достаточно близких начальных состояний и оценку для каждого такого решения. Для смещения $z=(x-x_e,R-R_e)$ найдутся $\delta,K,\alpha>0$, такие что')
block('eq',r'\|z(0)\|_\infty<\delta\quad\Longrightarrow\quad\|z(t)\|_\infty^2\le K\|z(0)\|_\infty^2e^{-\alpha t}\quad(t\ge0).')
block('p',r'Доказательство. Обозначим правую часть системы через $F$, $z_e=(x_e,R_e)$. Положим $D=\det A>0$, $\tau=\operatorname{tr}A<0$; $\operatorname{adj}A$ — присоединённая матрица. Возьмём явную квадратичную форму')
block('eq',r'V(z)=\|\operatorname{adj}(A)z\|_2^2+D\|z\|_2^2,\qquad V(z)\ge D\|z\|_\infty^2.')
block('eq',r"\left.V'\right|_{z'=Az}=2\tau D\|z\|_2^2<0\quad(z\ne0).")
block('p',r"По дифференцируемости $F(z_e+z)=Az+o(\|z\|)$; остаток даёт $o(\|z\|^2)$ в $V'$. В некотором шаре $V'\le-\alpha V$. Усечение поля строит траекторию, барьер уровня $V$ удерживает её в шаре, а единственность переносит экспоненциальную оценку на все решения. Отсюда $z(t)\to0$.")
block('p',r'Lean проверяет цепочку от производных $J$ до экспоненциальной оценки: c1_repair_local_stability. Якобиан вычисляется из $J$; устойчивость исходной системы не постулируется. [1]','E001,E002')
block('p',r'Границы критерия. Это достаточное локальное условие. Равенства $\Phi\prime(x_e)=0$ или $\operatorname{tr}A=0$ требуют анализа старших порядков; они не означают автоматически неустойчивость. Локальный критерий не задаёт глобальный бассейн притяжения и не классифицирует все функции $J$.')

heading('Режимы смертности и границы результата')
block('p',r'Для точного аффинного восполнения $J=J_0+qx$ критический наклон $q=c\beta$ классифицирован глобально. При $\Delta=J_0-cs-\mu\beta/k$ получены следующие режимы. Показатель $\nu$ относится к $H_\infty=-\log S_\infty\sim At^\nu$, а не к конечному числу каналов.')
rows=[['Условия','Повреждения при больших временах','Накопленный риск'],
      [r'$b>0$, $C_->0$',r'$x\sim Ce^{bt}$',r'Окно Гомпертца $\gamma=mb$'],
      [r'$b<0$',r'$x$ ограничены','Единой асимптотики не заявлено'],
      [r'$q=c\beta$, $\Delta>0$',r'$x\to\mu s/(k\Delta)$',r'$\nu=m$'],
      [r'$q=c\beta$, $\Delta=0$',r'$x\sim\sqrt{2\mu st/(ck)}$',r'$\nu=3m/2$'],
      [r'$q=c\beta$, $\Delta<0$',r'$x\sim(-\Delta/c)t$',r'$\nu=2m$']]
table=doc.add_table(rows=0,cols=3);table.autofit=False
widths=[1.55,2.4,3.05]
for j,w in enumerate(widths):table.columns[j].width=Inches(w)
for i,row in enumerate(rows):
    cells=table.add_row().cells
    for j,t in enumerate(row):
        cell=cells[j];cell.width=Inches(widths[j]);p=cell.paragraphs[0]
        for token in re.split(r'(\$[^$]+\$)',t):
            if token.startswith('$') and token.endswith('$'):add_math(p,token[1:-1],10.5);eqs.append(token[1:-1])
            else:p.add_run(token)
        p.paragraph_format.space_after=Pt(5);p.paragraph_format.space_before=Pt(5)
        for run in p.runs:run.font.size=Pt(10.5)
        props=cell._tc.get_or_add_tcPr();borders=OxmlElement('w:tcBorders')
        for edge in ['top','left','bottom','right']:
            el=OxmlElement('w:'+edge);el.set(qn('w:val'),'single');el.set(qn('w:sz'),'4');el.set(qn('w:color'),'D9D9D9');borders.append(el)
        props.append(borders)
        shade=OxmlElement('w:shd');shade.set(qn('w:fill'),'DCE6F1' if i==0 else 'FFFFFF');props.append(shade)
        if i==0:
            for run in p.runs:run.bold=True
    if i==0:cells[0]._tc.getparent().get_or_add_trPr().append(OxmlElement('w:tblHeader'))
for row in rows[1:]:block('small',' | '.join(row))
# The ledger records the same table rows; avoid duplicating them in the visible document.
for _ in rows[1:]:
    p=doc.paragraphs[-1];p._element.getparent().remove(p._element)
block('p',r'При $\Delta\le0$ ресурс стремится к $\beta/k$. Если $x\sim vt^p$, то $U\sim\kappa vt^{p+1}/(p+1)$ и предельный показатель накопленного риска равен $m(p+1)$. При фиксированном конечном $n$ он равен $p+1$. Поэтому предел числа каналов нельзя без проверки менять местами с пределом возраста.')
block('p','Область вывода. Теорема относится к конкретному механизму повреждений, восполнения и необратимого отказа. Ограниченная активность повреждений не означает бессмертия: при положительном равновесии накопленное воздействие продолжает расти. Корреляции каналов, их восстановление и случайный общий ресурс требуют отдельного вероятностного вывода.')
block('p',f'Воспроизводимость. Пакет содержит {COUNT} теорем Lean 4.24.0 / mathlib v4.24.0. Сборка и аудит аксиом выполняются verify.py; исходники и SHA-256 перечислены в manifest.json. Допускаются только propext, Classical.choice и Quot.sound; sorry, admit и дополнительные аксиомы исключены. Журнал полной проверки входит в архив. [1]','E002')
block('small','Статус научных выводов. Формальная проверка устанавливает следование заключений из предпосылок. Эмпирическая применимость и научный приоритет не установлены. Независимая проверка человеком, авторство и подготовка к публикации остаются открытыми.','E004')
block('small','Источники и программные материалы')
block('small','[1] Приложенный Lean-проект. Ключевые модули: GompertzMain, GompertzSystemFPT, GompertzCriticalReport, GompertzC1RepairStability. Версия и аудит — в verification/final-verification.json.','E002')
block('small','[2] Lawley S D. Extreme first passage times for random walks on networks. Physical Review E 102, 062118 (2020). DOI 10.1103/PhysRevE.102.062118. https://arxiv.org/abs/2008.04496','E003')
block('small','[3] Kassis T, Agarwal V, He Y, Patel D, Brueckner A M. Scientific Agent Skills: A Library of Procedural Knowledge for Research Agents (2026). DOI 10.48550/arXiv.2609.00065. Методический источник; не подтверждение математических результатов.','E004')
block('small','Использование ИИ. Codex использован для разработки Lean-доказательств, проверки, подготовки и редактирования отчёта. Ответственный автор не назначен; документ остаётся рабочей редакцией.','E004')
foot=sec.footer.paragraphs[0];foot.alignment=WD_ALIGN_PARAGRAPH.RIGHT
rr=foot.add_run('Рабочая редакция · ');rr.font.size=Pt(8)
fld=OxmlElement('w:fldSimple');fld.set(qn('w:instr'),'PAGE');foot._p.append(fld)
doc.core_properties.title='Условия гомперцевской смертности и устойчивости ремонта';doc.core_properties.author=''
doc.save(OUT/'gompertz-technical-report.ru.docx')
(OUT/'manuscript.md').write_text('\n'.join(md),encoding='utf-8')
(OUT/'equations.json').write_text(json.dumps(eqs,ensure_ascii=False),encoding='utf-8')
with (OUT/'claims.csv').open('w',encoding='utf-8',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(claims[0]));w.writeheader();w.writerows(claims)
sources=[]
for eid,title,loc,url in [
    ('E001','Local Lean mathematical results','All named theorems and explicit hypotheses in supplied source modules',''),
    ('E002','Lean build and axiom audit','project/verification/final-verification.json; project/manifest.json',''),
    ('E003','Lawley 2020','Abstract and journal metadata; background on extreme FPT only','https://arxiv.org/abs/2008.04496'),
    ('E004','Scientific Agent Skills','Local skills and arXiv metadata opened 2026-12-02; procedural use only','https://arxiv.org/abs/2609.00065')]:
    sources.append(dict(evidence_id=eid,title=title,locator=loc,url=url,
        verification=dict(status='unverified',source_opened=True,verified_by='',verified_on=''),
        machine_checked=eid in ['E001','E002']))
previous=ROOT/'outputs/gompertz-quantitative-2026-12-02'
old_sources=json.loads((previous/'source_manifest.json').read_text(encoding='utf-8'))['sources']
lookup={s['evidence_id']:s for s in old_sources}
bound=[]
for source,old_id in zip(sources,['E001','E002','E005','E010']):
    record=dict(lookup[old_id]);record['evidence_id']=source['evidence_id']
    record['title']=source['title'] if old_id in ['E001','E002'] else record['title']
    record['locator']=source['locator'];bound.append(record)
(OUT/'source_manifest.json').write_text(json.dumps(dict(schema_version='1.0',sources=bound),
    ensure_ascii=False,indent=2),encoding='utf-8')
mm=json.loads((previous/'manuscript_manifest.json').read_text(encoding='utf-8'))
mm['document_id']='gompertz-local-stability-2026-12-02'
(OUT/'manuscript_manifest.json').write_text(json.dumps(mm,ensure_ascii=False,indent=2),encoding='utf-8')
for name in ['authorship.json','reporting_coverage.json','consistency_manifest.json']:
    (OUT/name).write_bytes((previous/name).read_bytes())
with zipfile.ZipFile(OUT/'gompertz-technical-report.ru.docx') as z:
    assert z.testzip() is None
print(json.dumps({'theorems':COUNT,'native_equations':len(eqs),'claims':len(claims)},ensure_ascii=False))
