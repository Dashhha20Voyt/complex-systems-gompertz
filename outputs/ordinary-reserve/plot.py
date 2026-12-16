from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

w=Path(__file__).resolve().parent
p=pd.read_csv(w/"common_age_6_5.csv")
p=p[(p.offset==17)&(p.snow_group=="all")].sort_values("years")
fig,ax=plt.subplots(figsize=(7.1,4.7))
for herd,color in [("Jackson","#18796b"),("Whiskey - Dubois","#ae5a25")]:
    g=p[p.site==herd]
    ax.plot(g.years,100*g.pred,lw=2.3,color=color,label="Прогноз по стаду "+herd)
g=p[(p.site=="Jackson")&(p.years.isin([1.,2.,3.]))]
ax.errorbar(g.years,100*g.obs,yerr=[100*(g.obs-g.ci_low),100*(g.ci_high-g.obs)],
            fmt="o",color="#212c47",capsize=4,label="Наблюдаемое дожитие, 95%-й ДИ")
ax.set(xlim=(-.05,3.13),ylim=(0,104),xticks=[0,1,2,3],ylabel="Доля живых, %",xlabel="Лет от 1 января после декабрьского измерения")
ax.set_title("26 олених одного исходного возраста",loc="left",weight="bold")
ax.spines[["top","right"]].set_visible(False)
ax.grid(axis="y",alpha=.17);ax.legend(loc="lower left",frameon=False,fontsize=9)
fig.tight_layout()
fig.savefig(w/"deer_transfer.png",dpi=165,bbox_inches="tight")
