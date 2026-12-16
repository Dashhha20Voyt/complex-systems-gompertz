# Run from the project root using base R.
out <- "outputs/aging-axes"
d <- read.csv(file.path(out, "item_screen.csv"))
labels <- c("Температура тела", "Масса тела", "Алопеция", "Поседение шерсти",
  "Дерматит", "Потеря вибрисс", "Состояние шерсти", "Опухоли", "Вздутие живота",
  "Кифоз", "Ригидность хвоста", "Нарушение походки", "Тремор", "Слабый хват",
  "Упитанность", "Вестибулярное нарушение", "Снижение слуха", "Катаракта",
  "Состояние роговицы", "Отёк или выделения из глаз", "Микрофтальмия",
  "Снижение зрения", "Реакция на угрозу", "Выделения из носа", "Нарушение прикуса",
  "Выпадение прямой кишки", "Генитальный пролапс", "Диарея", "Нарушение дыхания",
  "Гримаса боли", "Пилоэрекция")
stopifnot(length(labels) == nrow(d), d$item[1] == "Temp_score", tail(d$item, 1) == "Piloerection")
png(file.path(out, "clinical-signs.png"), width=1770, height=1530, res=148)
layout(matrix(1:2, nrow=1), widths=c(1.3,1))
par(oma=c(3,0,3.8,1), family="sans", col.axis="#26394a", fg="#6b7781",
    col.lab="#26394a", xaxs="i", yaxs="i")
y <- rev(seq_len(nrow(d)))
panel <- function(lim) {
  plot(NA, xlim=lim, ylim=c(0.3,max(y)+0.7), type="n", xlab="", ylab="", axes=FALSE)
  abline(h=y, col="#eef0f2", lwd=0.8)
  axis(1, las=1, cex.axis=.83, tck=-.009)
}
par(mar=c(3.2,12.6,2.4,.9))
panel(c(0,100))
axis(2, at=y, labels=labels, las=1, tick=FALSE, cex.axis=.72, line=-.15)
segments(100*(1-d$rec_hi1),y,100*(1-d$rec_lo1),y,col="#216777",lwd=2)
points(100*(1-d$rec_hi1),y,pch="|",col="#216777")
points(100*(1-d$rec_lo1),y,pch="|",col="#216777")
title("Признак сохранился или мышь погибла, %", cex.main=.9, adj=0)
par(mar=c(3.2,1.1,2.4,1))
panel(c(-60,110))
abline(v=0,col="#83909a",lty=2)
segments(0,y,-d$days_diff,y,col="#c0c8ce",lwd=1.8)
points(-d$days_diff,y,pch=16,cex=.65,col="#8b4b37")
title("Разность среднего дожития, дни",cex.main=.9,adj=0)
mtext("Восстановление признака и оставшаяся жизнь",side=3,outer=TRUE,
      line=1.8,adj=.04,font=2,cex=1.15,col="#172c3c")
mtext("Шесть когорт мышей с известными датами смерти. Каждый признак сопоставлен с его отсутствием при равном фоновом балле.",
      side=3,outer=TRUE,line=.35,adj=.04,cex=.71,col="#304857")
mtext("Слева концы отрезка задают крайние исходы пропущенных осмотров. Справа положительное значение означает более короткую жизнь при признаке.",
      side=1,outer=TRUE,line=.45,adj=.04,cex=.69,col="#304857")
mtext("У каждого признака свой набор сопоставимых животных. Неопределённость выборочных средних на рисунке не показана.",
      side=1,outer=TRUE,line=1.65,adj=.04,cex=.69,col="#304857")
dev.off()
