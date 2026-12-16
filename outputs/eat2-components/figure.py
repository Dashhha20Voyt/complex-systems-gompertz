from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

root=Path(__file__).resolve().parent
scores=pd.read_csv(root/'folds.csv').query("train=='A' and test=='B' and spec=='primary'")
risks=pd.read_csv(root/'matched-risks.csv').query('age==14 and duration_lo==0').set_index('batch')
fig,(a,b)=plt.subplots(1,2,figsize=(10.2,3.8),gridspec_kw={'width_ratios':[1.45,1]})
models=['shared','duration','age','both','mutant_R']
names=['Обе функции общие','Различается давность','Различается возраст','Различаются обе','Остаток жизни от eat-2']
for i,model in enumerate(models):
    s=scores[scores.model==model].D_mae*100
    a.plot(s,np.full(len(s),i),'o',color='#8aabba',ms=4)
    a.plot(s.mean(),i,'D',color='#163e55',ms=7)
a.set_yticks(range(len(names)),names)
a.invert_yaxis()
a.set(xlabel='Средняя ошибка дожития, п.п.',title='Прогноз на новой серии')
a.text(.99,.06,'Точки — сканеры, ромб — среднее',ha='right',transform=a.transAxes,fontsize=9)
x=np.arange(2)
for offset,col,lab,color in [(-.17,'risk_WT','Дикий тип','#768f9b'),(.17,'risk_eat2','eat-2','#ad552d')]:
    bars=b.bar(x+offset,100*risks.loc[['A','B'],col],width=.33,color=color,label=lab)
    b.bar_label(bars,fmt='%.0f%%',padding=2,fontsize=9)
b.set(xticks=x,xticklabels=['Серия A','Серия B'],ylabel='Погибли за следующие два дня, %',
      title='Утрата движения за последние 2 дня\nу червей в возрасте 14 дней',ylim=(0,95))
b.legend(frameon=False,fontsize=9)
for ax in [a,b]:
    ax.spines[['top','right']].set_visible(False)
fig.tight_layout()
fig.savefig(root/'eat2-results.png',dpi=180,bbox_inches='tight',facecolor='white')
