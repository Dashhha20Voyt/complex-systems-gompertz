from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
import numpy as np
import pandas as pd

root=Path(__file__).resolve().parent
curves=pd.read_csv(root/'curves.csv.gz')
scores=pd.read_csv(root/'summary.csv').pivot(index='mutant',columns='model',values='D_mae')
fig,axes=plt.subplots(1,3,figsize=(12,3.8))
for ax,name in zip(axes[:2],['glp-1','eat-2']):
    f=curves[(curves.clock=='R')&(curves.mutant==name)&curves.model.isin(['temperature','empirical'])]
    f=f.assign(obs=f.observed*f.n,est=f.predicted*f.n)
    for mode,color,label in [('temperature','#bd582e','Сумма рисков'),('empirical','#286c95','Перенос остатка')]:
        g=f[f.model==mode].groupby('time')[['n','obs','est']].sum()
        if mode=='temperature':
            ax.step(g.index,g.obs/g.n,where='post',color='#283330',label='Наблюдения',lw=2.2)
        ax.plot(g.index,g.est/g.n,color=color,lw=2,ls='--' if mode=='empirical' else '-',label=label)
    ax.set(title=name,xlabel='Дни после утраты движения',xlim=(0,12),ylim=(-.02,1.03))
    ax.yaxis.set_major_formatter(PercentFormatter(1))
axes[0].set_ylabel('Доля оставшихся в живых')
axes[1].legend(frameon=False,fontsize=8)
order=['eat-2','daf-2','glp-1','nuo-6','unc-119']
x=np.arange(len(order))
ax=axes[2]
ax.barh(x+.18,100*scores.loc[order,'empirical'],height=.33,color='#286c95')
ax.barh(x-.18,100*scores.loc[order,'temperature'],height=.33,color='#bd582e')
ax.set(yticks=x,yticklabels=order,title='Дожитие по взрослому возрасту',xlabel='Средняя ошибка на 0–30 днях, п.п.')
ax.invert_yaxis()
for ax in axes:
    ax.grid(axis='y',alpha=.14)
    ax.spines[['top','right']].set_visible(False)
fig.tight_layout()
fig.savefig(root/'transfer.png',dpi=180,facecolor='white',bbox_inches='tight')
