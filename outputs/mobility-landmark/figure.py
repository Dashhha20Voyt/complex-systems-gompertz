from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd

root=Path(__file__).resolve().parent
age=pd.read_csv(root/'contrast.csv').query('age==14')
elapsed=pd.read_csv(root/'fixed-duration.csv').query('days_since_B==2')
labels=['Дикий тип · живой корм · 20 °C','eat-2 · живой корм · 20 °C',
        'Дикий тип · УФ-корм · 20 °C','Дикий тип · УФ-корм · 25 °C']
fig,axes=plt.subplots(1,2,figsize=(10.5,4.0),sharey=True,sharex=True)
for ax,data,title in zip(axes,[age,elapsed],['В возрасте 14 дней','Через 2 дня после утраты движения']):
    data=data.sort_values('group')
    ax.axvline(0,color='.55',linewidth=1)
    for i,(_,r) in enumerate(data.iterrows()):
        ax.plot([100*r.jack_lo,100*r.jack_hi],[3-i]*2,color='#588294',lw=2)
        ax.scatter(100*r.difference,3-i,color='#104b65',zorder=3)
    ax.grid(axis='x',alpha=.15)
    ax.spines[['top','right','left']].set_visible(False)
    ax.set(title=title,yticks=[3,2,1,0],yticklabels=labels,ylim=(-.6,3.6))
    ax.tick_params(axis='y',length=0)
axes[0].set_xlabel('Давно минус недавно утратившие движение, п.п.')
axes[1].set_xlabel('Старшие минус младшие, п.п.')
fig.suptitle('Разница вероятности гибели за следующие два дня',fontsize=15)
fig.text(.53,.02,'Точки — оценка внутри чашек. Отрезки — приближённые 95%-е интервалы по сканерам.',
         ha='center',fontsize=9)
fig.tight_layout(rect=(0,.08,1,.95))
fig.savefig(root/'two-clocks.png',dpi=180,bbox_inches='tight',facecolor='white')
