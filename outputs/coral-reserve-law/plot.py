"""Compare observed and predicted changes across the eight eligible tanks."""
from pathlib import Path
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

root=Path(__file__).resolve().parent
x=pd.read_csv(root/"calendar.csv")
order={"Current":0,"Medium":1,"High":2}
x["rank"]=x.climate.map(order)
x=x.sort_values(["rank","tank"]).reset_index(drop=True)
fig,ax=plt.subplots(figsize=(8,4.4),layout="constrained")
for field,label,color,marker,offset in [
    ("change_constant","Постоянные скорости","#98512c","s",-.16),
    ("change_calendar","Скорости по месяцам","#20746f","^",0),
    ("observed_change","Наблюдение","#222639","o",.16),
]:
    ax.scatter(x.index+offset,100*x[field],label=label,c=color,marker=marker,s=52,zorder=3)
names={"Current":"Совр.","Medium":"Промеж.","High":"Тёплый"}
ax.set_xticks(x.index,[f"{names[c]}\n№ {t}" for c,t in zip(x.climate,x.tank)])
ax.axhline(0,color="#69737a",lw=.8)
ax.grid(axis="y",alpha=.22)
ax.set_ylabel("Изменение месячной смертности, п.п.")
ax.set_xlabel("Климатический режим и отложенный аквариум")
ax.set_title("Как меняется риск от 1–2 к 2–3 месяцам у молодых кораллов")
ax.legend(loc="upper center",ncol=3,fontsize=8,bbox_to_anchor=(.5,1.005))
ax.set_ylim(-6,56)
for side in ("top","right"):
    ax.spines[side].set_visible(False)
fig.savefig(root/"coral.png",dpi=165)
