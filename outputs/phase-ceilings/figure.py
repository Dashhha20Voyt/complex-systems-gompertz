"""Draw primary external mouse results and the window-shift diagnostic."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

out=Path(__file__).resolve().parent
f=pd.read_csv(out/'windows.csv').query("study=='ITP' and sex=='f' and width==180")
sites=['TJL','UM','UT']
plt.rcParams.update({'font.size':10,'axes.spines.right':False,'axes.spines.top':False})
fig,(ax,bx)=plt.subplots(1,2,figsize=(10,4.35),layout='constrained')
x=np.arange(3)
p=f[f.start.eq(450)].set_index('site').loc[sites]
for offset,vec,color,lab in [(-.18,5/3*p.m1,'#a5bac9','Предел двух состояний'),(.18,p.m2,'#275e70','Наблюдаемая смертность')]:
    q=100*(-np.expm1(-.18*vec.to_numpy()))
    bars=ax.bar(x+offset,q,.34,label=lab,color=color)
    ax.bar_label(bars,fmt='%.1f',padding=2,fontsize=9)
ax.set(xticks=x,xticklabels=sites,ylim=(0,75),ylabel='Вероятность гибели за 180 дней, %',title='Смертность с 810-го по 990-й день')
ax.legend(loc='lower center',bbox_to_anchor=(.5,-.31),frameon=False)
for site,color,marker in zip(sites,['#19536a','#d3743a','#437c55'],['o','s','^']):
    g=f[f.site.eq(site)].sort_values('start')
    bx.plot(g.start,g.ratio,marker=marker,color=color,label=site)
for v,label in [(5/3,'5/3'),(19/7,'19/7')]:
    bx.axhline(v,color='#888888',ls='--',lw=1)
    bx.text(548,v,label,va='center',color='#535353')
bx.set(xticks=[360,450,540],xlim=(345,580),ylim=(1.35,4.65),xlabel='Начало окна, возраст в днях',ylabel='Отношение средних интенсивностей',title='Сдвиг окна при шаге 180 дней')
bx.legend(loc='lower center',bbox_to_anchor=(.5,-.31),frameon=False,ncol=3)
fig.suptitle('Контрольные самки UM-HET3 в трёх центрах NIA ITP',weight='bold',fontsize=14)
fig.savefig(out/'itp.png',dpi=165,bbox_inches='tight')
