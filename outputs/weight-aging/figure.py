"""Plot the age profile and the external calibration using the saved estimates."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from pathlib import Path

root=Path(__file__).resolve().parent
curve=pd.read_csv(root/"pooled_180_profile.csv")
external=pd.read_csv(root/"external_scores.csv").query("model == 'dynamic'").sort_values("horizon")
fig,(a,b)=plt.subplots(1,2,figsize=(10.7,4.35),layout="constrained")
styles={"observed":("По исходам","#202830","o"),"dynamic":("По массе и её изменению","#126e71","s")}
for field,(label,color,marker) in styles.items():
    a.plot(curve.landmark,100*curve[field],label=label,color=color,marker=marker,lw=2.2)
a.set(title="DRiDO, риск за следующие 180 дней",xlabel="Возраст в начале прогноза, дни",
      ylabel="Риск, %",ylim=(0,64),xticks=curve.landmark)
a.legend(loc="upper left",frameon=False)
x=np.arange(len(external))
b.bar(x-.17,100*external.observed,.34,color="#202830",label="По исходам")
b.bar(x+.17,100*external.pred,.34,color="#126e71",label="Прогноз DRiDO")
for i,row in enumerate(external.itertuples()):
    b.text(i-.17,row.observed*100+2,f"{row.events}/{row.n}",ha="center",fontsize=9)
b.set(title="AKR/J, прогноз с возраста 300 дней",xlabel="Горизонт прогноза, дни",ylabel="Риск, %",
      xticks=x,xticklabels=external.horizon.tolist(),ylim=(0,112))
b.legend(loc="upper left",frameon=False)
for ax in (a,b):
    ax.spines[["right","top"]].set_visible(False)
    ax.grid(axis="y",alpha=.22)
    ax.set_axisbelow(True)
fig.savefig(root/"weight_risk.png",dpi=180)
