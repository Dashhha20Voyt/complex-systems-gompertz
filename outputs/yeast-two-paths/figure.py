from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
import numpy as np
import pandas as pd

root = Path(__file__).resolve().parent
data = pd.read_csv(root/"forecast.csv")
fig, axes = plt.subplots(1, 3, figsize=(10.8, 3.8), sharex=True, sharey=True)
for ax, name in zip(axes, ["sir2", "fob1", "sis2"]):
    p = data[(data.setting=="main") & (data.genotype==name+"D")]
    x = np.r_[5, p.divisions]
    for column, color, label, style in [
        ("observed", "#172e45", "Наблюдаемое дожитие", "-"),
        ("forecast", "#ae4226", "Прогноз по двум сигналам", "-"),
        ("wt_survival", "#697a73", "Перенос дожития дикого типа", "--")
    ]:
        ax.step(x, np.r_[1, p[column]], where="post", label=label, color=color,
                linewidth=2.2 if style=="-" else 1.5, linestyle=style)
    ax.set_title(name+"Δ")
    ax.grid(axis="y", alpha=.2)
    ax.spines[["top","right"]].set_visible(False)
    ax.set_xticks([5,10,15,20,25,30])
    ax.set_xlim(5,30)
    ax.set_ylim(0,1.02)
axes[0].yaxis.set_major_formatter(PercentFormatter(1))
axes[0].set_ylabel("Доля продолжающихся траекторий")
fig.supxlabel("Репликативный возраст, число делений", y=.16, fontsize=11)
fig.legend(*axes[0].get_legend_handles_labels(), loc="lower center", ncol=3, frameon=False, fontsize=9)
fig.subplots_adjust(left=.085,right=.985,top=.89,bottom=.32,wspace=.10)
fig.savefig(root/"survival.png", dpi=180, bbox_inches="tight")
