# STEP 1 — look at the raw data: is BRK-B's daily return predictable from its own past? is its volatility?
source("restart/common.R"); suppressMessages(library(tseries))
x <- r[-1]; d <- dates[-1]
cat(sprintf("Data: %s -> %s | %d daily returns\n\n", d[1], d[length(d)], length(x)))
cat("── Basic facts ──\n")
cat(sprintf("  mean daily return   %.4f%%  (annual ~%.1f%%)\n  daily st.dev.       %.3f%%  (annual ~%.1f%%)\n  share of UP days    %.1f%%   <- 'always predict up' gets this\n  skewness %.2f | excess kurtosis %.2f (normal = 0 => fat tails)\n",
            mean(x)*100, mean(x)*252*100, sd(x)*100, sd(x)*sqrt(252)*100, mean(x > 0)*100, mean((x-mean(x))^3)/sd(x)^3, mean((x-mean(x))^4)/sd(x)^4 - 3))
lb <- function(z, k) Box.test(z, lag = k, type = "Ljung-Box")$p.value
cat("\n── Is the RETURN predictable from its own past? (Ljung-Box, H0 = no autocorrelation) ──\n")
for (k in c(1, 5, 10, 20)) cat(sprintf("  lags 1..%-2d  p = %.3f %s\n", k, lb(x, k), ifelse(lb(x, k) < 0.05, "<- autocorrelation", "(none detected)")))
cat(sprintf("  lag-1 autocorrelation of return = %.3f\n", acf(x, plot = FALSE, lag.max = 1)$acf[2]))
rt <- runs.test(factor(x > 0)); cat(sprintf("  runs test on up/down signs: p = %.3f  (H0: signs are random)\n", rt$p.value))
cat("\n── Is the VOLATILITY predictable from its own past? ──\n")
for (k in c(1, 5, 10, 20)) cat(sprintf("  squared returns, lags 1..%-2d  p = %.2e %s\n", k, lb(x^2, k), ifelse(lb(x^2, k) < 0.05, "<- strong clustering", "")))
cat(sprintf("  lag-1 autocorrelation of squared return = %.3f   | of |return| = %.3f\n", acf(x^2, plot = FALSE, lag.max = 1)$acf[2], acf(abs(x), plot = FALSE, lag.max = 1)$acf[2]))
e2 <- x^2; q <- 5; Y <- e2[(q+1):length(e2)]; X <- sapply(1:q, function(j) e2[(q+1-j):(length(e2)-j)]); a <- summary(lm(Y ~ X)); lm_stat <- length(Y) * a$r.squared
cat(sprintf("  ARCH-LM test (5 lags): statistic %.1f, p = %.2e  (H0: no ARCH effect)\n", lm_stat, 1 - pchisq(lm_stat, 5)))
yrs <- format(d, "%Y"); cat("\n── Same facts by year (stability) ──\n")
print(do.call(rbind, lapply(sort(unique(yrs)), function(Y) { k <- yrs == Y; data.frame(Year = Y, days = sum(k), up_share = round(mean(x[k] > 0)*100, 1), ann_vol = round(sd(x[k])*sqrt(252)*100, 1), lag1_acf = round(acf(x[k], plot = FALSE, lag.max = 1)$acf[2], 3)) })), row.names = FALSE)
pdf(file.path(RDIR, "figs/01_raw_data.pdf"), width = 10, height = 8); par(mfrow = c(2, 2), mar = c(4, 4, 3, 1))
plot(d, adj[-1], type = "l", log = "y", xlab = "", ylab = "Adjusted price (log scale)", main = "BRK-B price")
plot(d, x * 100, type = "h", col = "grey40", xlab = "", ylab = "Daily return (%)", main = "Daily returns: calm and stormy periods")
hist(x * 100, breaks = 80, freq = FALSE, col = "grey80", xlab = "Daily return (%)", main = "Return distribution (fat tails)", xlim = c(-8, 8)); mu_ <- mean(x*100); sd_ <- sd(x*100); curve(dnorm(z, mu_, sd_), from = -12, to = 12, xname = "z", add = TRUE, col = "red", lwd = 2); legend("topright", "normal curve", lty = 1, col = "red", bty = "n")
acf(x, lag.max = 30, main = "Autocorrelation of RETURNS", ylim = c(-0.1, 0.4))
dev.off(); pdf(file.path(RDIR, "figs/01_squared_returns_acf.pdf"), width = 6, height = 4); acf(x^2, lag.max = 60, main = "Autocorrelation of SQUARED returns (volatility IS predictable)"); dev.off()
cat("\nFigures saved in restart/figs/\n")
