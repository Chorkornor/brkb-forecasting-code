# 08_obj2_aligned.R — Objective 2 main table with the evaluation window defined on the RETURN date (same convention as Objective 1 / bootstrap)
suppressMessages(library(xts)); RDIR <- "restart"
R7 <- readRDS(file.path(RDIR, "data/returns7.rds")); Rm <- coredata(R7); rd <- as.Date(index(R7)); N <- nrow(Rm); RF <- 0.04
WIN <- list(W1 = as.Date(c("2024-05-23", "2026-05-29")), W2 = as.Date(c("2019-01-02", "2026-10-01"))); v3 <- readRDS(file.path(RDIR, "results/03_volatility_ladder.rds"))
td3 <- as.Date(v3$td); ix <- match(td3, rd); okx <- !is.na(ix) & ix < N; rb <- Rm[ix[okx] + 1, "BRK-B"]; dn <- rd[ix[okx] + 1]; tv <- 0.12 / sqrt(252)
ev <- function(x, lab) { a <- mean(x) * 252; v <- sd(x) * sqrt(252); cum <- cumsum(x); data.frame(Strategy = lab, Ret = round(a * 100, 2), Vol = round(v * 100, 2), Sharpe = round((a - RF) / v, 3), MaxDD = round(min(cum - cummax(cum)) * 100, 1)) }
nm <- c("V0  naive (last 5 days)", "V1  EWMA (RiskMetrics 0.94)", "V3  HAR (vol lags 1/5/21 days)", "V4  HAR-X (+ VIX)", "V5  ML (+ technical & market inputs)")
for (cash in c(0, 0.04)) for (w in names(WIN)) { ok <- Reduce(`&`, lapply(nm, function(n_) !is.na(v3$Fc[[n_]][okx]))) & dn >= WIN[[w]][1] & dn <= WIN[[w]][2]; rows <- list(ev(rb[ok], "BRK-B Buy & Hold"))
  for (n_ in nm) { f <- v3$Fc[[n_]][okx]; wt <- pmin(1, tv / sqrt(f)); tn <- c(abs(wt[1] - 1), abs(diff(wt))); pnl <- wt * rb + (1 - wt) * cash / 252 - tn * 5e-4; e <- ev(pnl[ok][!is.na(pnl[ok])], sub("^V[0-9]  ", "", n_)); e$AvgW <- round(mean(wt[ok]) * 100); rows[[length(rows) + 1]] <- e }
  rows[[1]]$AvgW <- 100; cat(sprintf("\n── Objective 2, window %s (%d days), idle cash %.0f%% ──\n", w, sum(ok), cash * 100)); print(do.call(rbind, rows), row.names = FALSE) }
