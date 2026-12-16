from layout import *
from experiment import graphs
import numpy as np
import pandas as pd
purple='#70588e'
names=['Цепь','Два центра','Звезда']
colors=[blue,purple,red]

def network():
    s=''
    for j,(key,edges) in enumerate(graphs.items()):
        x=107+218*j
        if key=='path':
            xy=[(x-80+i*17.8,64+(-1)**i*12) for i in range(10)]
        elif key=='double':
            xy=[(x-38,64),(x+38,64)]
            for sign in [-1,1]:
                xy.extend([(x+sign*a,b) for a,b in [(32,15),(78,39),(78,89),(32,113)]])
        else:
            xy=[(x,64)]+[(x+58*np.cos(a),64+55*np.sin(a)) for a in np.arange(9)*2*np.pi/9]
        for a,b in edges:s+=line(*xy[a],*xy[b],colors[j],2)
        for pos in xy:s+=point(*pos,6,colors[j])
        s+=label(x,147,names[j],colors[j],'middle',16)
        s+=label(x,169,['ρ = −0,643','ρ = 0','ρ = +0,438'][j])
        s+=label(x,192,['Снижение к плато','Вейбулл, форма 2','Гомпертц'][j],ink,'middle',14)
    return svg(s,200,'Три сети из десяти узлов и девяти связей')

def curves():
    data=pd.read_csv(ROOT/'curves.csv')
    s=''
    for i,name in enumerate(graphs):
        v=data[(data.graph==name)&(data.N==10000)]
        left=42+i*217
        lo,hi=v.t.min(),v.t.max()
        ymax=[.0002,.035,2][i]
        x=lambda t:left+153*(t-lo)/(hi-lo)
        y=lambda h:145-108*h/ymax
        s+=label(left+77,16,names[i],colors[i],'middle',15)
        s+=line(left,37,left,145)+line(left,145,left+153,145)
        s+=label(left-5,149,'0',muted,'end',11)
        s+=label(left+2,31,['0,0002','0,035','2,0'][i],muted,'start',12)
        s+=line(left,37,left+153,37)
        for t in (lo,hi):
            s+=label(x(t),163,num(t,1),muted,'middle',11)
        points=' '.join(f'{x(t)},{y(h)}' for t,h in zip(v.t,v.h))
        s+=f'<polyline points="{points}" stroke="{colors[i]}" fill="none" stroke-width="3"/>'
        for row in v.iloc[::35].itertuples():
            s+=point(x(row.t),y(row.h_limit),2.6,ink)
    return svg(s,172,'Интенсивность смертности по времени и теоретические приближения. У каждой панели свой масштаб.')

def crossover_plot():
    s=''
    x=lambda u:52+210*u
    y=lambda v:199-168*v
    for v in [0,.5,1]:
        s+=line(52,y(v),556,y(v))+label(44,y(v)+5,num(v,1),muted,'end',12)
    for u in [0,.6,1.2,1.8,2.4]:
        s+=label(x(u),218,num(u,1),muted,'middle',12)
    for theta,color in zip([-2,0,2],colors):
        u=np.linspace(0,2.4,121)
        H=u*u/2 if theta==0 else (np.expm1(theta*u)-theta*u)/theta**2
        pts=' '.join(f'{x(t)},{y(z)}' for t,z in zip(u,np.exp(-H)))
        s+=f'<polyline points="{pts}" stroke="{color}" fill="none" stroke-width="3"/>'
        s+=label(565,y(np.exp(-H[-1]))+4+(6 if theta==2 else -3),'θ = '+str(theta).replace('-','−'),color,'start')
    return svg(s+label(52,17,'Выживаемость S',ink,'start')+label(597,218,'время u',muted,'middle',12),229,'Переход между режимами вблизи границы компенсации')

def window_plot():
    x=lambda t:44+42*t
    y=lambda v:176-31*np.log10(v/.001)
    s=''
    for v in [.001,.01,.1,1,10]:
        s+=line(44,y(v),622,y(v))+label(38,y(v)+4,num(v,3).rstrip('0').rstrip(','),muted,'end',11)
    t=np.linspace(0,13.7,210)
    # Exact scalar q for one defect type.
    b,delta,eps=1.5,1.,.001
    a=b-delta-eps
    gap=np.sqrt(a*a+4*b*eps)
    q=2*eps*(1-np.exp(-gap*t))/(gap-a+(gap+a)*np.exp(-gap*t))
    h=10*(eps+a*q-b*q*q)+q
    approx=.01*(1.2*np.exp(.5*t)-.2)
    for v,c,style in [(approx,muted,'stroke-dasharray="6 4"'),(h,blue,'')]:
        pts=' '.join(f'{x(u)},{y(z)}' for u,z in zip(t,v))
        s+=f'<polyline points="{pts}" fill="none" stroke="{c}" stroke-width="3" {style}/>'
    for u in [0,3,6,9,12]:
        s+=label(x(u),197,str(u),muted)
    s+=label(45,16,'Интенсивность h · логарифмическая шкала',ink,'start')+label(621,197,'время t',muted,'end')
    return svg(s,207,'Точная интенсивность в скалярной модели и продолжение линейного приближения')

