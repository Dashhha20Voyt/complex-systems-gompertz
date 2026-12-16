from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import ListedColormap
from matplotlib.ticker import MultipleLocator
P=Path(__file__).parent
fig,ax=plt.subplots(figsize=(7.1,4.35),dpi=185)
fig.patch.set_alpha(0)
b=np.linspace(0,.42,401)
ax.fill_between(b,0,b,color='#ebbac0')
ax.fill_between(b,b,b+.15,color='#f5e1cf')
ax.fill_between(b,b+.15,.62,color='#c1d9d4')
ax.plot(b,b,color='#a52f40',lw=2.2);ax.plot(b,b+.15,color='#3a5756',lw=1.6,ls='--')
for x,y,t,c in [(.265,.095,'Amplification','#792433'),(.185,.255,'Rise to plateau','#6f473c'),(.064,.435,'Decline to plateau','#215351')]:
    ax.text(x,y,t,ha='center',va='center',fontsize=11.2,fontweight='bold',color=c)
ax.set(xlim=(0,.42),ylim=(0,.62),xlabel='Damage propagation, β (per time unit)',ylabel='Repair + growth dilution, δ + γ')
ax.spines[['right','top']].set_visible(False)
ax.tick_params(colors='#52464a',labelsize=9);ax.xaxis.set_major_locator(MultipleLocator(.1));ax.yaxis.set_major_locator(MultipleLocator(.1))
fig.tight_layout(pad=.5);fig.savefig(P/'phase.png',transparent=True);plt.close(fig)
