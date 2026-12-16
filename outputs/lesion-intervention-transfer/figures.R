args <- commandArgs(trailingOnly=TRUE)
out <- args[1]
dat <- read.csv(file.path(out, "clinical-curves.csv"))
png(file.path(out, "survival-transfer.png"), width=1050, height=610, res=115)
par(mar=c(4.5,4.7,1.3,1.2), las=1, bty="l")
d <- subset(dat, mode=="1" & reversed_split==0)
plot(c(0,d$month), c(100,100*d$observed), type="s", lwd=3, col="#172c48", ylim=c(55,101),
     xlab="\u041c\u0435\u0441\u044f\u0446\u044b \u043f\u043e\u0441\u043b\u0435 \u0438\u0441\u0445\u043e\u0434\u043d\u043e\u0433\u043e \u0443\u0434\u0430\u043b\u0435\u043d\u0438\u044f \u043e\u043f\u0443\u0445\u043e\u043b\u0435\u0439", ylab="\u0414\u043e\u043b\u044f \u0436\u0438\u0432\u044b\u0445, %")
lines(c(0,d$month), c(100,100*d$prediction), lwd=3, col="#bc4628")
lines(c(0,d$month), c(100,100*d$placebo), type="s", lwd=2, lty=2, col="#517767")
legend("bottomleft", c("\u041f\u0438\u0440\u0438\u0434\u043e\u043a\u0441\u0438\u043d: \u043f\u0440\u043e\u0432\u0435\u0440\u043e\u0447\u043d\u044b\u0435 \u043f\u0430\u0446\u0438\u0435\u043d\u0442\u044b (15)","\u041f\u0440\u043e\u0433\u043d\u043e\u0437 \u043f\u043e \u043a\u043e\u044d\u0444\u0444\u0438\u0446\u0438\u0435\u043d\u0442\u0443 \u0442\u0438\u043e\u0442\u0435\u043f\u044b",
       "\u041f\u0440\u043e\u0433\u043d\u043e\u0437 \u043f\u043e \u043f\u043b\u0430\u0446\u0435\u0431\u043e"), col=c("#172c48","#bc4628","#517767"), lwd=c(3,3,2), lty=c(1,1,2), bty="n")
dev.off()
