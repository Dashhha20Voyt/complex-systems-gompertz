"""Reproducible mathematical illustrations; no experimental data or proof changes."""
import csv, hashlib, json, math, pathlib, re as regex, shutil, sys, zipfile
ROOT=pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'work/gompertz-report-deps'))
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
import numpy as np
from docx import Document
from docx.shared import Inches, Pt
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
sys.stdout.reconfigure(encoding='utf-8')
OUT=ROOT/'outputs/gompertz-local-stability-2026-12-02'
FIG=OUT/'illustrations';FIG.mkdir(exist_ok=True)
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,
    'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.6,
    'axes.labelsize':9,'xtick.labelsize':8,'ytick.labelsize':8,
    'savefig.dpi':240,'svg.fonttype':'none'})
BLUE='#2166ac';RED='#b35806';GREEN='#21855b';GRAY='#69737c'

def save(fig,name):
    for ext in ['png','svg','pdf']:
        fig.savefig(FIG/(name+'.'+ext),facecolor='white')
    plt.close(fig)

# Figure 1: the exposure / first passage construction, separate from the ODE.
fig=plt.figure(figsize=(7,1.15));ax=fig.add_axes([.01,.02,.98,.96]);ax.set_axis_off()
def node(x,y,w,h,text,color=BLUE):
    ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=0.01,rounding_size=0.02',
        linewidth=.8,edgecolor=color,facecolor='white'))
    ax.text(x+w/2,y+h/2,text,ha='center',va='center',fontsize=8.5)
def arr(start,end,label='',color=GRAY):
    ax.add_patch(FancyArrowPatch(start,end,arrowstyle='-|>',mutation_scale=9,color=color,lw=1))
    if label:ax.text((start[0]+end[0])/2,(start[1]+end[1])/2+.21,label,
                    ha='center',va='bottom',fontsize=8,color=color)
node(.01,.12,.17,.32,'Повреждения\n'+r'$x(t)$')
node(.01,.69,.17,.23,r'$J(x,R)\ \to\ R$',GREEN)
arr((.095,.68),(.095,.45),'',GREEN)
ax.text(.112,.555,'ремонт',fontsize=8,va='center',color=GREEN)
node(.30,.12,.17,.32,'Экспозиция\n'+r"$U'=\kappa x$")
node(.59,.12,.17,.32,'Счётчики\n'+r'$N_i(a_nU)$')
node(.86,.12,.125,.32,'Гибель\n'+r'$T_n$')
arr((.185,.28),(.295,.28),'накопление')
arr((.475,.28),(.585,.28),'события')
arr((.765,.28),(.855,.28),'порог $m$')
ax.text(.64,.77,'Независимые необратимые каналы\nПервый достигший порога определяет отказ',
        ha='center',va='center',fontsize=8.5,color=GRAY)
save(fig,'figure-1-mechanism')

# Figure 2: two equilibria of the same original nonlinear vector field.
s,beta,k,mu,c,J0,q=.2,1.,1.,.5,1.,1.5,.5
xs=.8-math.sqrt(.44);xu=.8+math.sqrt(.44)
equilibria=[]
fig,axes=plt.subplots(1,2,figsize=(7,2.1))
fig.subplots_adjust(left=.075,right=.99,bottom=.22,top=.86,wspace=.31)
for ax,xe,limx,limr,title in zip(axes,[xs,xu],[(.055,.33),(.8,2.1)],
        [(1.7,3.2),(.85,1.65)],['а  Устойчивое равновесие','б  Седло']):
    re=1+.2/xe
    x=np.linspace(*limx,120);r=np.linspace(*limr,120)
    X,R=np.meshgrid(x,r)
    dx=s+beta*X-k*R*X;dr=J0+q*X-mu*R-c*k*R*X
    ax.streamplot(x,r,dx,dr,density=.62,color='#c4ccd3',linewidth=.65,
                  arrowsize=.65,integration_direction='both')
    ax.plot(x,1+.2/x,color=BLUE,lw=1.5,label=r"$x'=0$")
    ax.plot(x,(J0+q*x)/(mu+c*k*x),color=RED,lw=1.5,label=r"$R'=0$")
    ax.plot([xe],[re],'o',color=GREEN if xe==xs else '#9c2f32',ms=4,zorder=5)
    ax.set(xlim=limx,ylim=limr,xlabel=r'$x$',ylabel=r'$R$',title=title)
    ax.title.set_fontsize(9)
    ax.legend(loc='upper right',fontsize=8,frameon=False,handlelength=1.6)
    trace=-s/xe-mu-c*k*xe
    determinant=k*xe*((q-c*beta)+mu*s/(k*xe**2))
    assert abs(s+beta*xe-k*re*xe)<1e-12
    assert abs(J0+q*xe-mu*re-c*k*re*xe)<1e-12
    equilibria.append({'x':xe,'R':re,'trace':trace,'determinant':determinant})
assert equilibria[0]['trace']<0<equilibria[0]['determinant']
assert equilibria[1]['determinant']<0
save(fig,'figure-2-phase')

# Figure 3: exact m=2 Poisson FPT hazards and the asymptotic Gompertz curve.
t=np.linspace(.15,32,650);b=.35;kap=.03;C=1.;m=2;n=10**6;a=n**(-1/m)
U=kap*C*np.expm1(b*t)/b;Up=kap*C*np.exp(b*t)
h_inf=U*Up;h_n=h_inf/(1+a*U);h_g=kap**2*C**2*np.exp(2*b*t)/b
assert abs(n*a**m-1)<1e-12
window=(t>=10)&(t<=20)
assert np.max(np.abs(h_n[window]/h_g[window]-1))<.1
# With y=exp(b*t), d=a*kappa*C/b, h_n/h_g=(y-1)/(y*(1+d*(y-1))).
# Its derivative has sign 1-d*(y-1)^2: the minimum on an interval is at an endpoint.
ends=np.exp(b*np.array([10.,20.]));d=a*kap*C/b
endpoint_ratio=(ends-1)/(ends*(1+d*(ends-1)))
continuous_interval_error=float(1-np.min(endpoint_ratio))
assert continuous_interval_error<.1
fig,ax=plt.subplots(figsize=(7,1.85))
fig.subplots_adjust(left=.095,right=.99,bottom=.28,top=.9)
ax.axvspan(10,20,color='#eef4f8',zorder=0)
ax.semilogy(t,h_g,'--',color=GRAY,lw=1.1,label=r'$Ae^{2bt}$')
ax.semilogy(t,h_inf,color=BLUE,lw=1.6,label=r'$h_\infty=UU^\prime$')
ax.semilogy(t,h_n,color=RED,lw=1.6,label=r'$h_n=UU^\prime/(1+a_nU)$')
ax.set(xlabel=r'$t$  (условные единицы)',ylabel=r'Риск $h(t)$',xlim=(0,32),ylim=(.0001,2e7))
ax.set_yticks([1e-4,1e-1,1e2,1e5]);ax.grid(axis='y',color='#e4e6e8',lw=.5)
ax.legend(loc='upper left',fontsize=8,frameon=False,ncol=1)
ax.text(15,1e6,'окно < 10 %',ha='center',fontsize=8,color=BLUE)
save(fig,'figure-3-fpt')
metadata={'purpose':'didactic mathematical illustrations; no empirical data',
 'phase':{'parameters':dict(s=s,beta=beta,k=k,mu=mu,c=c,J0=J0,q=q),
          'J':'J0+q*x','equilibria':equilibria,'plot':'two local windows of one vector field'},
 'fpt':{'x':'C*exp(b*t), imposed illustrative exposure path',
        'parameters':dict(b=b,kappa=kap,C=C,m=m,n=n,a_n=a),
        'U':'kappa*C*(exp(b*t)-1)/b','h_inf':'U*Uprime',
        'h_n':'U*Uprime/(1+a_n*U)','gompertz':'kappa^2*C^2/b * exp(2*b*t)',
        'window':[10,20],'max_relative_error_in_window':continuous_interval_error,
        'interval_check':'ratio has one maximum; minimum at an endpoint, both evaluated',
        'relation_to_phase':'separate example; not a trajectory of the phase portrait parameters'},
 'formal_proofs_changed':False}
(FIG/'parameters.json').write_text(json.dumps(metadata,ensure_ascii=False,indent=2),encoding='utf-8')

docfile=OUT/'gompertz-technical-report-illustrated.ru.docx'
original=OUT/'gompertz-technical-report.ru.before-illustrations.docx'
if not original.exists():shutil.copy2(OUT/'gompertz-technical-report.ru.docx',original)
doc=Document(original)
def terminology(t):
    return t.replace('нулклину','главную изоклину').replace('Нулклины','Главные изоклины')
for node in doc.element.xpath('.//w:t'):
    if node.text:node.text=terminology(node.text)
p=doc.add_paragraph('Иллюстрации к модели и критериям',style='Heading 1')
p.paragraph_format.page_break_before=True
p.paragraph_format.space_after=Pt(5)
def para(text,size=10):
    p=doc.add_paragraph(text);p.paragraph_format.space_after=Pt(5)
    p.paragraph_format.line_spacing=1.0
    for r in p.runs:r.font.size=Pt(size)
    return p
para('Рисунки поясняют определения и условия теорем. Числа условные; это расчётные примеры, а не наблюдения.',10)
captions=[
 ('figure-1-mechanism','Рисунок 1. От ремонта к отказу. Ресурс R влияет на повреждения x; накопленное воздействие U меняет время пуассоновских счётчиков. Гибель наступает при первом достижении m событий в одном из каналов.'),
 ('figure-2-phase','Рисунок 2. Главные изоклины и направления движения. J=1,5+0,5x; s=0,2, β=k=c=1, μ=0,5. Два локальных окна одной системы: слева det A≈0,663>0, справа det A≈−0,663<0; tr A=−2,1 в обоих. Только левое равновесие удовлетворяет критерию устойчивости.'),
 ('figure-3-fpt','Рисунок 3. Гомперцевское окно. Отдельный пример: x=exp(0,35t), κ=0,03, m=2, n=10⁶, aₙ=10⁻³, A=κ²/0,35. Для 10≤t≤20 конечный риск отличается от A exp(0,7t) менее чем на 10 %. При больших t конечное число каналов меняет наклон.')]
for name,text in captions:
    p=doc.add_paragraph();p.alignment=WD_ALIGN_PARAGRAPH.CENTER
    p.paragraph_format.space_after=Pt(2);p.paragraph_format.keep_with_next=True
    run=p.add_run();run.add_picture(str(FIG/(name+'.png')),width=Inches(7))
    drawing=run._r.xpath('.//wp:docPr')[0];drawing.set('descr',text)
    para(text,9.5)
para('На логарифмической оси прямая означает экспоненциальный рост риска. Рисунок 3 проверяет механизм FPT на заданной экспозиции; рост повреждений из свойств ремонта выводится отдельно на странице 1.',9.5)
doc.save(docfile)
# Register captions without changing scientific verification status.
base_md=OUT/'manuscript.before-illustrations.md'
if not base_md.exists():shutil.copy2(OUT/'manuscript.md',base_md)
base_csv=OUT/'claims.before-illustrations.csv'
if not base_csv.exists():shutil.copy2(OUT/'claims.csv',base_csv)
with base_csv.open(encoding='utf-8',newline='') as f:rows=list(csv.DictReader(f))
extra=['# Иллюстрации к модели и критериям\n']
for _,text in captions:
    cid=f'C{len(rows)+1:03d}'
    rows.append(dict(claim_id=cid,section='Иллюстрации к модели и критериям',
        claim_text_sha256=hashlib.sha256(' '.join(text.split()).encode()).hexdigest(),
        evidence_ids='E001',verification_status='unverified',claim_kind='result',
        uncertainty='not_applicable',analysis_intent='not_applicable'))
    extra.append(text+f' [claim:{cid}] [evidence:E001]\n')
manuscript=terminology(base_md.read_text(encoding='utf-8'))+'\n'.join(extra)
(OUT/'manuscript.md').write_text(manuscript,encoding='utf-8')
for row in rows:
    match=regex.search(r'^(.*?) \[claim:'+row['claim_id']+r'\]',manuscript,regex.M)
    assert match,row['claim_id']
    row['claim_text_sha256']=hashlib.sha256(' '.join(match.group(1).split()).encode()).hexdigest()
with (OUT/'claims.csv').open('w',encoding='utf-8',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
print(json.dumps({'figures':3,'phase':equilibria,'fpt_window_error':metadata['fpt']['max_relative_error_in_window'],
                  'docx':str(docfile)},ensure_ascii=False))
