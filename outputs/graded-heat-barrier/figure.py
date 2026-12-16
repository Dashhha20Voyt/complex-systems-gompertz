from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

p=Path(__file__).resolve().parent
s=pd.read_csv(p/"scores.csv")
s=s[(s.model=="p")&(s.temp!="all")]
c=pd.read_csv(p/"second_species_curves.csv")
fig,(a,b)=plt.subplots(1,2,figsize=(10,4.2),layout="constrained")
for end,title,color in [("coma","Потеря движения","#176f75"),("mortality","Гибель через двое суток","#9b4a2d")]:
    z=s[s.endpoint==end]
    a.plot(z.temp.astype(int),100*z.mae,"o-",label=title,color=color)
a.set(title="D. suzukii · независимый эксперимент",xlabel="Температура нагрузки, °C",
      ylabel="Средняя абсолютная ошибка, п.п.",ylim=(0,52),xticks=[34,35,36,37,38])
a.legend(frameon=False,fontsize=9)
for diet,title,color in [("control","Обычный рацион","#176f75"),("restricted","Ограниченный рацион","#9b4a2d")]:
    z=c[(c.diet==diet)&(c.horizon==9)]
    b.plot(z.landmark,100*z.observed_conditional_S,"o-",label=title,color=color)
b.axhline(100,ls="--",color="#50575e",label="Прогноз по теплостойкости")
b.set(title="D. melanogaster · обычные 23 °C",xlabel="Возраст в начале прогноза, дни",
      ylabel="Дожили ещё девять дней, %",ylim=(0,106),xticks=[7,16],xlim=(5.5,17.5))
b.legend(frameon=False,fontsize=9,loc="lower left")
for ax in [a,b]:
    ax.spines[["top","right"]].set_visible(False)
    ax.grid(axis="y",alpha=.14)
fig.savefig(p/"result.png",dpi=160,facecolor="white",bbox_inches="tight")
