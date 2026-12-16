from layout import *
import numpy as np
import pandas as pd
purple='#70588e'
def read(name):
    return pd.read_csv(ROOT/(name+'.csv'))
def plot(series,xt,yt,xname,yname,width=650,xformat=lambda v:num(v,1),yformat=lambda v:num(v,1)):
    left,right=57,width-24
    X=lambda v:left+(right-left)*(v-xt[0])/(xt[-1]-xt[0])
    Y=lambda v:207-155*(v-yt[0])/(yt[-1]-yt[0])
    body=label(left,19,yname,ink,'start',14)
    for y in yt:
        body+=line(left,Y(y),right,Y(y))+label(left-8,Y(y)+4,yformat(y),muted,'end',12)
    for x in xt:
        body+=label(X(x),227,xformat(x),muted,'middle',12)
    for x,y,c in series:
        coords=' '.join(f'{X(a):.3f},{Y(b):.3f}' for a,b in zip(x,y))
        body+=f'<polyline points="{coords}" fill="none" stroke="{c}" stroke-width="2.8"/>'
    return svg(body+label(width/2,251,xname,ink,'middle',14),259,yname).replace('0 0 650 259',f'0 0 {width} 259')
def pair(a,b):
    return '<div class="pair"><div>'+a+'</div><div>'+b+'</div></div>'
def basin_fig():
    b=read('basins');c=read('boundary')
    curves=[]
    for z,col in [(.008,blue),(.014,red)]:
        v=b[(b.start==z)&(b.t<=800)]
        curves.append((v.t,100*v.x,col))
    a=plot(curves,[0,200,400,600,800],[0,10,20,30,40,50],'Время t','Повреждено, %',320,str,str)
    b=plot([(100*c.x,100*c.r,purple)],[.4,.6,.8,1,1.2],[25,30,35,40,45,50],'Исходно повреждено, %','Запас на границе, %',320,yformat=str)
    b=b.replace('</svg>',label(127,75,'Восстановление',blue,'middle',12)+label(215,178,'Высокий ущерб',red,'middle',12)+'</svg>')
    return pair(a,b)
def feedback_fig():
    d=read('feedback_curves')
    series=[]
    for j,c in zip([.25,.85,1.45],[red,purple,blue]):
        v=d[(d.j==j)&(d.h==.0005)]
        series.append((v.s,v.target,c))
    return plot(series,np.arange(7)/2,np.arange(5)/4,'Масштабированное время u','Вероятность дожития в пределе',yformat=lambda x:num(x,2))
def graph_fig():
    body=''
    for i,name in enumerate(['Кольцо','Звезда']):
        x=162+i*326
        pos=[(x+77*np.cos(t),80+69*np.sin(t)) for t in np.arange(10-i)*2*np.pi/(10-i)]
        edges=[(j,(j+1)%10) for j in range(10)] if i==0 else [(j,9) for j in range(9)]
        if i:pos.append((x,80))
        color=[red,blue][i]
        for j,k in edges:body+=line(*pos[j],*pos[k],color,2)
        for j,p in enumerate(pos):body+=point(*p,9 if i and j==9 else 5,color)
        body+=label(x,180,name+['   C = +1/12','   C = −1/15'][i],color)
    return svg(body,195,'Кольцо и звезда с одинаковой границей линейной устойчивости')
def diagram():
    body=''
    for x,name in [(102,'Новые повреждения'),(325,'Работающие модули'),(548,'Новые модули')]:
        body+=label(x,20,name)
    body+=label(214,52,'потеря функции',red)+label(440,52,'рост',blue)
    for a,b,y,col in [(304,115,70,red),(525,350,70,blue),(125,300,110,blue)]:
        body+=line(a,y,b,y,col,2)
        d=1 if a>b else -1
        body+=line(b+9*d,y-5,b,y,col,2)+line(b+9*d,y+5,b,y,col,2)
    for x,col,flags in [(100,red,[0,1,2]),(325,blue,[0,1,2]),(550,blue,[0,2])]:
        for j in flags:body+=point(x,66+18*j,6,col)
    body+=label(210,133,'восстановление',blue)+line(210,139,210,163,blue,2)
    body+=label(210,181,'Общий запас R',ink)+line(285,177,500,177,blue,2)
    body+=line(294,172,285,177,blue,2)+line(294,182,285,177,blue,2)
    body+=label(400,165,'пополнение J',blue)
    return svg(body,193,'Повреждение, восстановление из общего запаса и рост сети')

