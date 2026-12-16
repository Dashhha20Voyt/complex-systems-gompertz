from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

out=Path(__file__).resolve().parent
data=pd.read_csv(out/"summary.csv").set_index("diet").loc[["AL","1D","2D","20","40"]]
fig,ax=plt.subplots(figsize=(8,4.2),layout="constrained")
y=np.arange(5)
for key,shift,color,title,marker in [("rho",-.11,"#176A73","Прогноз по дефицитам","o"),
                                    ("slope",.11,"#8C4329","По исходам отложенных когорт","s")]:
    val=data[key].to_numpy()
    widths=np.vstack([val-data[key+"_lo"],data[key+"_hi"]-val])
    ax.errorbar(val,y+shift,xerr=widths,fmt=marker,color=color,ms=6,capsize=3,
                lw=1.5,label=title,zorder=3)
ax.axvline(0,color="#666666",lw=.9)
ax.set_yticks(y,["Свободное питание","Голодание 1 день/нед.","Голодание 2 дня/нед.",
                 "Ограничение на 20%","Ограничение на 40%"])
ax.invert_yaxis()
ax.set_xlabel("Изменение логарифма интенсивности смертности за 180 дней")
ax.set_title("DRiDO · Возраст 720–1080 дней",loc="left",fontweight="bold")
ax.legend(loc="lower center",bbox_to_anchor=(.43,-.32),frameon=False,ncol=2,fontsize=9)
ax.spines[["top","right","left"]].set_visible(False)
ax.tick_params(axis="y",length=0)
ax.grid(axis="x",alpha=.14)
fig.savefig(out/"slopes.png",dpi=180,bbox_inches="tight",facecolor="white")
