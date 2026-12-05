RDIR <- "restart"; x <- readRDS(file.path(RDIR, "results/13_var_es.rds")); y <- x$y; d <- x$dates
pl <- function(v, a) { p <- 1 - a; q <- -v; ((y < q) - p) * (q - y) }
nw <- function(z, lag = 5) { z <- z[!is.na(z)]; n <- length(z); mu <- mean(z); v <- mean((z - mu)^2); for (l in 1:lag) v <- v + 2 * (1 - l / (lag + 1)) * mean((z[(l + 1):n] - mu) * (z[1:(n - l)] - mu)); zt <- mu / sqrt(v / n); c(diff_x1e4 = mu * 1e4, z = zt, p_ML_better = pnorm(zt)) }
cat("Diebold-Mariano on pinball loss: ML (FHS) minus other model (negative = ML better; one-sided p that ML is better)\n")
for (a in c("0.95", "0.99")) { cat("\nLevel", a, "\n"); base <- pl(x$VAR[[a]][["ML (FHS)"]], as.numeric(a))
  for (m in setdiff(names(x$VAR[[a]]), "ML (FHS)")) { r <- nw(base - pl(x$VAR[[a]][[m]], as.numeric(a))); cat(sprintf("  vs %-26s diff %+7.3f (x1e-4)  z %+5.2f  p(ML better) %.3f\n", m, r[1], r[2], r[3])) } }
png(file.path(RDIR, "figs/13_var99.png"), width = 1500, height = 750, res = 160, family = "sans"); par(mar = c(3, 4.5, 3, 1))
plot(d, y * 100, type = "h", col = "grey70", xlab = "", ylab = "Daily return (%)", main = "BRK-B 99% 1-day VaR: ML (FHS) vs Historical Simulation 252d", ylim = c(-12, 8))
lines(d, -x$VAR[["0.99"]][["ML (FHS)"]] * 100, col = "#1F3864", lwd = 2); lines(d, -x$VAR[["0.99"]][["Historical Sim. 252d"]] * 100, col = "#C0392B", lwd = 1.5, lty = 2)
e1 <- y < -x$VAR[["0.99"]][["ML (FHS)"]]; e2 <- y < -x$VAR[["0.99"]][["Historical Sim. 252d"]]; points(d[e1], y[e1] * 100, pch = 19, col = "#1F3864", cex = 0.9); points(d[e2 & !e1], y[e2 & !e1] * 100, pch = 4, col = "#C0392B", cex = 1.1, lwd = 2)
legend("bottomleft", c(sprintf("ML (FHS) VaR 99%% - %d breaches (%.2f%%)", sum(e1), mean(e1) * 100), sprintf("Historical Sim. 252d - %d breaches (%.2f%%)", sum(e2), mean(e2) * 100), "target 1.00%"), col = c("#1F3864", "#C0392B", NA), lty = c(1, 2, NA), lwd = c(2, 1.5, NA), pch = c(19, 4, NA), bty = "n", cex = 0.8); grid(col = "grey92"); dev.off(); cat("\nfigure saved\n")
