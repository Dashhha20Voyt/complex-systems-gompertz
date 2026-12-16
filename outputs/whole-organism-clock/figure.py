"""Reproduce the two panels from saved leave-one-species-out results."""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

root = Path(__file__).resolve().parent
scores = pd.read_csv(root / "species_errors.csv")
q = pd.read_csv(root / "quantiles.csv")
fig, (ax, bx) = plt.subplots(1, 2, figsize=(11,6.6),
                            gridspec_kw={"width_ratios":[1.25,1]})
for series, color in [("tree", "#23634e"), ("primate", "#aa5527")]:
    subset = scores[scores.series == series].sort_values("sp")
    offset = 0 if series == "tree" else 12
    labels = subset.sp.str.split().map(lambda s: s[0][0] + ". " + s[1])
    diff = 100 * (subset.clock - subset.environment)
    y = np.arange(len(subset)) + offset
    ax.hlines(y, 0, diff, lw=1.5, color=color)
    ax.scatter(diff, y, s=28, color=color, label="Деревья" if series=="tree" else "Приматы")
    ax.set_yticks(list(ax.get_yticks()) + list(y) if series=="primate" else y,
                  list(ax.get_yticklabels()[i].get_text() for i in range(len(ax.get_yticks()))) + list(labels)
                  if series=="primate" else labels)
ax.axvline(0, color="0.5", lw=1)
ax.invert_yaxis()
ax.set_xlabel("Ошибка правила минус ошибка ориентира, п.п.\nСправа от нуля правило ошибается сильнее")
ax.set_title("Перенос на каждый вид", loc="left", fontweight="bold")
ax.legend(loc="lower right", frameon=False)
z = q[(q.series=="primate")&(q.sp=="Propithecus coquereli")].sort_values("prob")
x = np.arange(3)
bx.plot(x, z.predicted, "o-", color="#23634e", label="Прогноз по размеру и росту")
bx.plot(x, z.ql, "o-", color="#324c82", label="Оценка по дожитию")
for i, (pred, observed) in enumerate(zip(z.predicted, z.ql)):
    bx.annotate(f"{pred:.1f}", (i,pred), xytext=(0,8), textcoords="offset points", ha="center")
    bx.annotate(f"{observed:.1f}", (i,observed), xytext=(0,-16), textcoords="offset points", ha="center")
bx.set_xticks(x, ["25%","50%","75%"])
bx.set_xlim(-.16,2.18)
bx.set_ylim(0,20.5)
bx.set_xlabel("Доля погибших в группе")
bx.set_ylabel("Лет после достижения возраста одного года")
bx.set_title("Сифака Кокереля", loc="left", fontweight="bold")
bx.legend(frameon=False, loc="upper left")
for a in (ax,bx):
    a.spines[["top","right"]].set_visible(False)
    a.grid(axis="x" if a==ax else "y", alpha=.13)
fig.tight_layout(w_pad=2.2)
fig.savefig(root / "comparison.png", dpi=160, bbox_inches="tight")
