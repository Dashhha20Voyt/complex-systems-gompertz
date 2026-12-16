from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
import pandas as pd

root=Path(__file__).resolve().parent
diag=pd.read_csv(root/'diagnostics.csv').set_index('group')
haz=pd.read_csv(root/'residual-hazards.csv')
pred=pd.read_csv(root/'predictions.csv')
pred=pred[(pred.src==pred.dst)&(pred.model=='independent')]
labels={'QZ0':'Дикий тип · живой корм · 20 °C',
        'QZ414':'eat-2 · живой корм · 20 °C',
        'wildtype UV-inactivated 20':'Дикий тип · УФ-корм · 20 °C',
        'wildtype UV-inactivated 25':'Дикий тип · УФ-корм · 25 °C'}
fig,axes=plt.subplots(1,3,figsize=(13.2,4.7))
for ax in axes:
    ax.spines[['top','right']].set_visible(False)
    ax.grid(axis='y',alpha=.18)
axes[2].plot([0,1],[0,1],'--',color='0.5',linewidth=1,zorder=1)
for (k,label),color,marker in zip(labels.items(),['#18517e','#bc602b','#20715b','#76549d'],['o','s','^','D']):
    axes[0].plot([0,1],diag.loc[k,['early_R','late_R']],color=color,marker=marker,lw=2,label=label)
    sub=haz[haz.group==k]
    axes[1].plot(sub.lo+1,sub.hazard,color=color,marker=marker,lw=2)
    sub=pred[pred.src==k]
    axes[2].scatter(sub.forecast20_from15,sub.obs20,color=color,marker=marker,s=40,alpha=.85)
axes[0].set(xticks=[0,1],xticklabels=['Ранние 25%','Поздние 25%'],xlim=(-.2,1.2),ylim=(0,7),
            xlabel='Утрата активного движения на чашке',ylabel='Средний остаток жизни, дни',
            title='A. Когда утрачивалось движение')
axes[1].set(xticks=[1,3,5,7],xticklabels=['0–2','2–4','4–6','6–8'],ylim=(0,1.65),
            xlabel='Дни после утраты движения',ylabel='Смертей на особь-день',
            title='Б. Интенсивность после утраты')
axes[2].set(xlim=(-.03,1),ylim=(-.03,1),xlabel='Прогноз по сведениям к 15-му дню',
            ylabel='Фактически живы на 20-й день',title='В. Каждый сканер по очереди отложен')
axes[2].xaxis.set_major_formatter(PercentFormatter(1))
axes[2].yaxis.set_major_formatter(PercentFormatter(1))
fig.legend(*axes[0].get_legend_handles_labels(),loc='lower center',ncol=2,frameon=False)
fig.tight_layout(rect=(0,.13,1,1))
fig.savefig(root/'post-mobility.png',dpi=180,bbox_inches='tight',facecolor='white')
