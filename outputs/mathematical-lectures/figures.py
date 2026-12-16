"""Чертежи к конспекту. Python 3, NumPy, SciPy."""
from pathlib import Path
from html import escape
import math as m
import numpy as np
from scipy.integrate import solve_ivp
D=Path(__file__).resolve().parent/'figures'
D.mkdir(exist_ok=True)
T='#00726f'; R='#c54522'; B='#375ba1'; P='#785187'; K='#182e42'; G='#d6dfe4'; H='#647686'
C=[T,R,B,P]
def fmt(x):return ('%g'%x).replace('-','−').replace('.',',')
def txt(x,y,t,z=19,c=K,a='middle',bold=False):
 o.append(f'<text x="{x}" y="{y}" text-anchor="{a}" font-size="{z}" fill="{c}" font-weight="{700 if bold else 400}">{escape(t)}</text>')
def line(x,y,l,h,c=G,w=1,d=''):
 o.append(f'<path d="M{x},{y}L{l},{h}" stroke="{c}" stroke-width="{w}" stroke-dasharray="{d or "none"}"/>')
def dot(x,y,c=K,r=5):
 o.append(f'<circle cx="{x}" cy="{y}" r="{r}" fill="{c}" stroke="white" stroke-width="1.5"/>')
def start(h=425):
 global o
 o=[f'<svg xmlns="http://www.w3.org/2000/svg" width="900" height="{h}" viewBox="0 0 900 {h}" font-family="Arial, sans-serif"><rect width="100%" height="100%" fill="white"/>']
def save(name):(D/(name+'.svg')).write_text(''.join(o)+'</svg>',encoding='utf8')
def key(x,y,s,i):
 line(x,y-6,x+41,y-6,C[i],4,['','10 5','4 4','12 4 2 4'][i])
 txt(x+50,y,s,19,C[i],'start',True)
class Ax:
 def __init__(self,j,xl,yl,xt,yt,title,xlab='Время  t',log=False,top=55,bot=328):
  l,r=[(75,424),(525,876),(83,873)][j]
  self.l,self.r,self.t,self.b=l,r,top,bot
  self.X=lambda x:l+(r-l)*(x-xl[0])/(xl[1]-xl[0])
  f=np.log if log else lambda x:x
  self.Y=lambda y:bot-(bot-top)*(f(y)-f(yl[0]))/(f(yl[1])-f(yl[0]))
  self.id='c'+str(len(o))
  o.append(f'<clipPath id="{self.id}"><rect x="{l}" y="{top-2}" width="{r-l}" height="{bot-top+4}"/></clipPath>')
  txt((l+r)/2,top-23,title,22,K,bold=True)
  for t in xt:
   x=self.X(t);line(x,top,x,bot);txt(x,bot+23,fmt(t))
  for t in yt:
   y=self.Y(t);line(l,y,r,y);txt(l-10,y+6,fmt(t),18,K,'end')
  line(l,top,l,bot,H,1.4);line(l,bot,r,bot,H,1.4);txt((l+r)/2,bot+51,xlab)
 def curve(self,x,y,i=0,c=None,w=3.6,d=None,points=False):
  p=' '.join(f'{a:.2f},{b:.2f}' for a,b in zip(self.X(np.asarray(x)),self.Y(np.asarray(y))))
  dash=['none','10 5','4 4','12 4 2 4'][i] if d is None else d
  o.append(f'<polyline points="{p}" fill="none" stroke="{c or C[i]}" stroke-width="{w}" stroke-dasharray="{dash}" clip-path="url(#{self.id})" stroke-linejoin="round"/>')
  if points:
   for a,b in zip(x,y):dot(self.X(a),self.Y(b),C[i],4.6)
 def vert(self,x):
  line(self.X(x),self.t,self.X(x),self.b,H,1.6,'4 4')
 def mark(self,x,y,c=K):dot(self.X(x),self.Y(y),c,5.6)
q=np.linspace
unit=[0,.25,.5,.75,1]
start()
t=q(0,10,501);h=.04*np.exp(.45*t);S=np.exp(-((h-.04)/.45));f=h*S
a=Ax(0,(0,10),(0,1),range(0,11,2),unit,'Вероятность дожития  S(t)')
a.curve(t,S)
for j in [5,6]:a.vert(j);a.mark(j,S[j*50])
a=Ax(1,(0,10),(0,.2),range(0,11,2),[0,.05,.1,.15,.2],'Плотность  f(t)')
for j in range(250,300):line(a.X(t[j]),a.Y(0),a.X(t[j]),a.Y(f[j]),'#efbc95',1.8)
a.curve(t,f);txt(450,415,'Площадь закрашенной полосы равна разности S(5) − S(6).')
save('probability')
start()
t=q(1,5,251)
for i in [0,1]:
 a=Ax(i,(1,5),(.02,.32) if i else (0,.34),range(1,6),[.02,.04,.08,.16,.32] if i else [0,.08,.16,.24,.32],['Интенсивность смертности','Логарифмическая шкала'][i],log=bool(i))
 a.curve(t,.02*2**(t-1));a.curve(t,.02*t**(4*m.log(2)/m.log(5)),1)
key(208,414,'Гомперц',0);key(515,414,'Вейбулл',1);save('shapes')
start()
t=q(0,12,321);p=1/(1+np.exp(.32*t))
a=Ax(0,(0,12),(0,.5),range(0,13,3),[0,.1,.2,.3,.4,.5],'Доля второй группы среди живых')
a.curve(t,p)
a=Ax(1,(0,12),(0,.4),range(0,13,3),[0,.1,.2,.3,.4],'Интенсивность смертности')
a.curve(t,.03+.32*p);a.curve([0,12],[.03,.03],2);a.curve([0,12],[.35,.35],1)
key(68,414,'Вся совокупность',0);key(348,414,'Первая группа',2);key(625,414,'Вторая группа',1);save('selection')
start(500)
a=Ax(2,(.1,3.3),(.45,4.9),[.5,1,1.5,2,2.5,3],[1,2,3,4],'Запас  R','Количество повреждений  x',bot=398)
def rhs(t,z):
 x,r=z
 return 1+x-r*x,3+.25*x-(.5+x)*r
for x in q(.2,3.2,17):
 for y in q(.65,4.7,10):
  dx,dy=rhs(0,(x,y));u=dx*247;v=-dy*77;h=m.hypot(u,v);u/=h;v/=h
  X=a.X(x);Y=a.Y(y)
  line(X-11*u,Y-11*v,X+11*u,Y+11*v,'#8697a5',1.6)
  for k in [-1,1]:line(X+11*u,Y+11*v,X+4*u+k*3*v,Y+4*v-k*3*u,'#8697a5',1.6)
t=q(.1,3.3,700);a.curve(t,1+1/t);a.curve(t,(3+.25*t)/(.5+t),1)
for x,name in zip([1-1/m.sqrt(3),1+1/m.sqrt(3)],['A','B']):
 a.mark(x,1+1/x);txt(a.X(x)+20,a.Y(1+1/x)-12,name,24,bold=True)
key(229,487,'dx/dt = 0',0);key(535,487,'dR/dt = 0',1);save('phase')
start()
a=Ax(2,(0,50),(0,55),range(0,51,10),range(0,51,10),'Количество повреждений  x(t)')
t=q(0,50,451)
for i,j in enumerate([3,2,1]):
 sol=solve_ivp(lambda t,z:[1+z[0]-z[0]*z[1],j+z[0]-z[1]*(1+z[0])],[0,50],[1,1],t_eval=t,rtol=1e-10,atol=1e-12,method='Radau')
 a.curve(t,sol.y[0],i)
for i,s in enumerate(['Δ = 1','Δ = 0','Δ = −1']):key(125+272*i,414,s,i)
save('balance')
start()
t=q(.1,21,601);u=np.expm1(.4*t);v=.4*(u+1)
a=Ax(2,(0,21),(.35,1.08),range(0,21,4),[.4,.6,.8,1],'Логарифмическая производная интенсивности')
for i,n in enumerate([100,10000,10**8,np.inf]):
 a.curve(t,.4+v/u-v/(m.sqrt(n)+u),i)
for i,s in enumerate(['n = 100','n = 10 000','n = 10⁸','Предел по n']):key(58+215*i,414,s,i)
save('threshold')
start(340)
for j,(name,xy,edges,lab) in enumerate([
 ('Цепь',[(i*44,150) for i in range(6)],[(i,i+1) for i in range(5)],'λ ≈ −0,198'),
 ('Два центра',[(0,74),(0,226),(68,150),(152,150),(220,74),(220,226)],[(0,2),(1,2),(2,3),(3,4),(3,5)],'λ = 0'),
 ('Звезда',[(110,150)]+[(110+99*m.sin(i*2*m.pi/5),150-99*m.cos(i*2*m.pi/5)) for i in range(5)],[(0,i) for i in range(1,6)],'λ ≈ 0,236')]):
 off=40+j*300;txt(off+110,29,name,22,bold=True)
 for i,k in edges:line(off+xy[i][0],xy[i][1],off+xy[k][0],xy[k][1],H,3)
 for x,y in xy:dot(off+x,y,T,11)
 txt(off+110,293,lab,22,K,bold=True);txt(off+110,325,['Показательный закон','Закон Вейбулла','Режим Гомперца'][j],19)
save('graphs')
start()
t=q(0,55,550);eps=.001
a=Ax(2,(0,55),(0,.22),range(0,51,10),[0,.05,.1,.15,.2],'Вероятность отказа от одной начальной частицы  q(t)')
for i,l in enumerate([-.2,0,.2]):
 b=1+l;h=m.sqrt((l-eps)**2+4*b*eps);rp=(l-eps+h)/(2*b);rm=(l-eps-h)/(2*b)
 a.curve(t,rp*(-np.expm1(-h*t))/(1-rp/rm*np.exp(-h*t)),i)
 key(110+266*i,414,'λ = '+fmt(l),i)
save('branch')
start()
a=Ax(2,(0,20),(0,1),range(0,21,2),unit,'Вероятность отказа при одном испытании  Q','Число повреждённых элементов из двадцати')
for i in range(3):
 t=np.arange(21);a.curve(t,[m.comb(j,i+1)/m.comb(20,i+1) for j in t],i,points=True)
 key(130+267*i,414,'k = '+str(i+1),i)
save('sampling')
start(420)
for j,(lo,hi,title,lab) in enumerate([(0,3,'Отсчёт от начала жизни','u = t / τ'),(-4,2,'Отсчёт от возраста t*','u = kλ(t − t*)')]):
 a=Ax(j,(lo,hi),(0,1),range(lo,hi+1),unit,title,lab);u=q(lo,hi,401)
 if j:a.curve(u,np.exp(-np.exp(u)),2)
 else:a.curve(u,np.exp(-u));a.curve(u,np.exp(-u**3),1)
 a.mark(j and 0 or (0 if j else 1),1/m.e)
key(46,410,'Показательный закон',0);key(320,410,'Вейбулл, k = 2',1);key(580,410,'Гумбель для минимума',2)
save('limits')
start()
a=Ax(0,(0,2),(0,4),[0,.5,1,1.5,2],range(5),'Решение  Y(u)','Время  u')
b=Ax(1,(0,2),(0,1),[0,.5,1,1.5,2],unit,'Вероятность дожития','Время  u')
t=q(0,2,501);s=q(0,m.pi/2-.001,420)
a.vert(m.pi/2);b.vert(m.pi/2)
a.curve(t,np.tanh(t));a.curve(t,t,1);a.curve(s,np.tan(s),2)
b.curve(t,1/np.cosh(t));b.curve(t,np.exp(-t*t/2),1);b.curve(t,np.maximum(np.cos(t),0),2)
for i,n in enumerate([-1,0,1]):key(120+275*i,414,'C = '+fmt(n),i)
save('critical')
start()
a=Ax(2,(0,6),(0,.85),range(7),[0,.2,.4,.6,.8],'Интенсивность смертности  μ(t)')
t=q(0,6,401)
for i,h in enumerate([0,.2,.8]):
 z=(h-.2)/(h-1.5)*np.exp(-1.3*t);a.curve(t,(.2-1.5*z)/(1-z),i);key(115+267*i,414,'q(0) = '+fmt(h),i)
save('repair')
start()
a=Ax(0,(0,8),(0,1.5),range(0,9,2),[0,.5,1,1.5],'Интенсивность смертности')
b=Ax(1,(0,8),(0,1),range(0,9,2),unit,'Вероятность дожития')
t=q(0,8,401)
for i,(h,H0) in enumerate([(.2+0*t,.2*t),(.08*t,.04*t*t),(.04*np.exp(.45*t),.04/.45*np.expm1(.45*t)),(.2/(1+t),.2*np.log1p(t))]):
 a.curve(t,h,i);b.curve(t,np.exp(-H0),i)
for i,n in enumerate(['Постоянная','Линейный рост','Гомперц','Убывание']):key(38+226*i,414,n,i)
save('regimes')

