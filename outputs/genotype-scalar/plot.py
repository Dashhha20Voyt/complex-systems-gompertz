from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd

p=Path(__file__).resolve().parent
f=pd.read_csv(p/'parameters.csv').set_index('label')
g=pd.read_csv(p/'between.csv')
g=g[(g.source=='eat-2 A')&(g.base=='WT_other_target')]
fig,(a,b)=plt.subplots(1,2,figsize=(10.5,3.8))
for label,color in [('eat-2 A','#1b5b79'),('eat-2 B','#bd5b30')]:
    row=f.loc[label]
    a.plot([0,1,2],row[['theta_0','theta_1','theta_2']],marker='o',label=label[-1],color=color,lw=2)
    a.axhline(row.theta,color=color,ls='--',lw=1)
a.set(xticks=[0,1,2],xticklabels=['0–2','2–4','после 4'],xlabel='Дни после утраты активного движения',
      ylabel='Множитель к риску дикого типа',title='Оценки в двух сериях eat-2',ylim=(0,.7))
a.legend(title='Серия',frameon=False)
for i,(k,name) in enumerate([('ph','Множитель из A'),('offset','Сдвиг риска из A'),('empirical','Остаток жизни из A')]):
    v=100*g[g.model==k].D_mae
    b.scatter(v,[i]*len(v),s=21,color='#82a3b2')
    b.scatter(v.mean(),i,marker='D',color='#173e54',s=42)
b.set(yticks=[0,1,2],yticklabels=['Множитель из A','Сдвиг риска из A','Остаток жизни из A'],
      xlabel='Ошибка доли живых, п.п.',title='Прогноз серии B по серии A',ylim=(2.6,-.6))
for ax in [a,b]:
    ax.spines[['top','right']].set_visible(False)
a.grid(axis='y',alpha=.14)
b.grid(axis='x',alpha=.14)
fig.tight_layout()
fig.savefig(p/'transfer.png',dpi=180,bbox_inches='tight',facecolor='white')
