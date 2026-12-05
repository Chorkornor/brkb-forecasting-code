source("restart/common.R"); x <- readRDS(file.path(RDIR, "results/17_hmm.rds")); ti <- x$test_idx; ph <- x$phigh[ti]; rn <- c(r[-1], NA)[ti]; ok <- !is.na(rn)
hi <- as.numeric(Hi(ohl)); lo <- as.numeric(Lo(ohl)); pv <- pmax((log(hi / lo))^2 / (4 * log(2)), 1e-7); pv <- ifelse(is.na(pv), r^2, pv); m5 <- as.numeric(runMean(pv, 5)); med252 <- as.numeric(runMedian(log(m5), 252)); pers <- as.integer(log(m5) > med252)[ti]
v3 <- readRDS(file.path(RDIR, "results/10_vol_regime.rds")); lg <- v3$P[[2]][match(dates[ti], as.Date(v3$td))]
sh <- function(z) (mean(z) * 252 - .04) / (sd(z) * sqrt(252)); mdd <- function(z) { c <- cumsum(z); min(c - cummax(c)) }
ovl <- function(flag, wlow = .3) { w <- ifelse(flag, wlow, 1); w[is.na(w)] <- 1; tn <- c(abs(w[1] - 1), abs(diff(w))); w * rn - tn * 5e-4 }
rows <- list(c("BRK-B Buy & Hold", rn), c("HMM filtered P(high) > 0.5", ovl(ph > .5)), c("Persistence rule (5d var > 252d median)", ovl(pers == 1)), c("Logistic regime classifier P(high) > 0.5", ovl(lg > .5)))
for (rw in rows) { z <- as.numeric(rw[-1])[ok]; fl <- rw[1]; cat(sprintf("%-45s Ret %5.2f%% Vol %5.2f%% Sharpe %.3f MaxDD %6.1f%% | share of days de-risked %s\n", fl, mean(z) * 252 * 100, sd(z) * sqrt(252) * 100, sh(z), mdd(z) * 100,
  if (fl == "BRK-B Buy & Hold") "-" else sprintf("%.1f%%", mean(switch(fl, "HMM filtered P(high) > 0.5" = ph > .5, "Persistence rule (5d var > 252d median)" = pers == 1, "Logistic regime classifier P(high) > 0.5" = lg > .5), na.rm = TRUE) * 100))) }
