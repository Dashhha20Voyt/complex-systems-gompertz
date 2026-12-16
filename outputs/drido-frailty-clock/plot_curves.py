"""Self-contained held-out survival curves; uses the saved validation outputs."""
from pathlib import Path

import pandas as pd
import plotly.graph_objects as go
from plotly.subplots import make_subplots

out = Path(__file__).resolve().parent
data = pd.read_csv(out / "curves.csv")
titles = ["Голодание 1 день · 188 мышей", "Голодание 2 дня · 190 мышей",
          "Ограничение на 20% · 157 мышей, 10 когорт", "Ограничение на 40% · 182 мыши"]
fig = make_subplots(rows=2, cols=2, shared_xaxes=True, shared_yaxes=True,
                    subplot_titles=titles, horizontal_spacing=.06, vertical_spacing=.14)
styles = [("observed", "Наблюдение", "#171d25", "solid"),
          ("frailty", "Темп по хрупкости", "#c64826", "solid"),
          ("control", "Без поправки на рацион", "#637081", "dot"),
          ("median", "Темп по медианам обучения", "#137e83", "dash")]
for i, diet in enumerate(["1D", "2D", "20", "40"]):
    p = data[data.diet == diet]
    for col, label, color, dash in styles:
        fig.add_trace(go.Scatter(x=p.day, y=p[col], name=label, mode="lines",
                                 legendgroup=col, showlegend=(i == 0),
                                 line=dict(color=color, dash=dash, width=2.3, shape="hv"),
                                 hovertemplate="День %{x} · %{y:.1%}<extra>%{fullData.name}</extra>"),
                      row=i//2+1, col=i%2+1)
fig.update_yaxes(range=[0, 1.02], tickformat=".0%")
fig.update_xaxes(range=[0, 900])
fig.update_xaxes(title_text="Дни после начала диеты", row=2)
fig.update_yaxes(title_text="Доля живых", col=1)
fig.update_layout(title="DRiDO · Прогноз дожития в отложенных когортах", template="plotly_white",
                  height=790, hovermode="x", margin=dict(t=104, l=75, r=28, b=118),
                  legend=dict(orientation="h", x=0, y=-.15))
html = fig.to_html(full_html=True, include_plotlyjs=True, config={"displaylogo": False, "responsive": True})
(out / "survival.html").write_text(html.replace("<head>", '<head><meta charset="utf-8"><title>DRiDO — дожитие</title>'),
                                   encoding="utf-8")
