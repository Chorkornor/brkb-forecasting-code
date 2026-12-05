# 19b_moe_current_regime.R (variant of 19) — Mixture of Experts for next-day DIRECTION: Expert A (trending regime), Expert B (sideways / mean-reverting), Gate C (predicts the regime ahead).
# PRE-SPECIFIED: regime label = forward 10-day Efficiency Ratio ER = |sum r| / sum|r| above its past expanding median (labels known only after 10 days -> purged).
# Gate C = XGBoost P(trending over next 10d | info at t). Experts = XGBoost direction classifiers trained only on rows whose realized regime is trending (A) / sideways (B).
# Final probability p = g*pA + (1-g)*pB (soft) ; also hard routing (g>0.5). Benchmarks: single XGB (same inputs), always-UP, rank-average ensemble of the earlier ladder scores, shuffled-label control, and an ORACLE gate (true regime; diagnostic upper bound, NOT usable).
# Walk-forward 2019-01-02.., refit every 20 days, 3 seeds, no tuning on test results. Metrics: Balanced Accuracy, PT test, IC, AUC (+ accuracy inside each regime).
source("restart/common.R"); suppressMessages(library(xgboost))
lag <- function(x, k) c(rep(NA, k), x[seq_len(length(x) - k)]); hi <- as.numeric(Hi(ohl)); lo <- as.numeric(Lo(ohl)); cl <- as.numeric(Cl(ohl)); op <- as.numeric(Op(ohl)); vo <- as.numeric(Vo(ohl))
vix <- lvl("VIX"); spy <- lvl("SPY"); tnx <- lvl("TNX"); H <- 10
fwd_er <- rep(NA_real_, n); for (t in seq_len(n - H)) { z <- r[(t + 1):(t + H)]; fwd_er[t] <- abs(sum(z)) / sum(abs(z)) }
er20 <- rep(NA_real_, n); for (t in 21:n) { z <- r[(t - 19):t]; er20[t] <- abs(sum(z)) / sum(abs(z)) }
F <- data.frame(Date = dates, ret_0 = r, ret_1 = lag(r, 1), ret_2 = lag(r, 2), ret_3 = lag(r, 3), ret_4 = lag(r, 4), mean5 = as.numeric(runMean(r, 5)), mean20 = as.numeric(runMean(r, 20)), sd5 = as.numeric(runSD(r, 5)), sd20 = as.numeric(runSD(r, 20)),
  rsi14 = as.numeric(RSI(adj, 14)), macd_sig = as.numeric(MACD(adj, 12, 26, 9)[, "signal"]), range = (hi - lo) / cl, vol_anom = log(vo / as.numeric(runMean(vo, 20))), gap = op / lag(cl, 1) - 1, vix_lvl = vix, vix_d1 = c(NA, diff(vix)), spy_r0 = c(NA, diff(log(spy))), tnx_d1 = c(NA, diff(tnx)),
  er20 = er20, tstat20 = as.numeric(runMean(r, 20)) / (as.numeric(runSD(r, 20)) / sqrt(20)), y = as.integer(c(r[-1], NA) > 0), r_next = c(r[-1], NA), fwd_er = fwd_er)
bb <- BBands(adj, 20); F$bb_pct <- (adj - bb[, "dn"]) / (bb[, "up"] - bb[, "dn"])
IN <- c(paste0("ret_", 0:4), "mean5", "mean20", "sd5", "sd20", "rsi14", "macd_sig", "bb_pct", "range", "vol_anom", "gap", "vix_lvl", "vix_d1", "spy_r0", "tnx_d1", "er20", "tstat20")
F <- F[complete.cases(F[, IN]) & !is.na(F$y), ]; N <- nrow(F); n0 <- sum(F$Date < TEST_FROM); nt <- N - n0
# VARIANT: Gate C classifies the CURRENT regime with a causal rule: trending if the 20-day Efficiency Ratio (ER20) is above the expanding median of past ER20 values. Experts are trained on rows by their own current regime.
lab <- rep(NA_integer_, N); for (t in 60:N) lab[t] <- as.integer(F$er20[t] > median(F$er20[1:(t - 1)])); F$trend <- lab
cat(sprintf("rows %d | test days %d | share 'trending' (current regime): %.1f%%\n", N, nt, mean(F$trend, na.rm = TRUE) * 100))
pd <- list(objective = "binary:logistic", eta = 0.05, max_depth = 4, subsample = 0.8, colsample_bytree = 0.8, lambda = 1, alpha = 0.1, nthread = 4)
fitx <- function(X, y, seed) { set.seed(seed); xgb.train(pd, xgb.DMatrix(as.matrix(X), label = y), nrounds = 200, verbose = 0) }
SEEDS <- c(42, 123, 456); pA <- numeric(nt); pB <- numeric(nt); pS <- numeric(nt); cA <- numeric(nt); cB <- numeric(nt)
for (i in seq(1, nt, by = 20)) { k <- i:min(i + 19, nt); trd <- 1:(n0 + i - 1); trl <- trd[!is.na(F$trend[trd])]; Xk <- as.matrix(F[n0 + k, IN, drop = FALSE]); ia <- trl[F$trend[trl] == 1]; ib <- trl[F$trend[trl] == 0]
  pA[k] <- rowMeans(sapply(SEEDS, function(s) predict(fitx(F[ia, IN], F$y[ia], s), xgb.DMatrix(Xk)))); pB[k] <- rowMeans(sapply(SEEDS, function(s) predict(fitx(F[ib, IN], F$y[ib], s), xgb.DMatrix(Xk))))
  pS[k] <- rowMeans(sapply(SEEDS, function(s) predict(fitx(F[trd, IN], F$y[trd], s), xgb.DMatrix(Xk)))); set.seed(k[1]); cA[k] <- predict(fitx(F[ia, IN], sample(F$y[ia]), 1), xgb.DMatrix(Xk)); cB[k] <- predict(fitx(F[ib, IN], sample(F$y[ib]), 1), xgb.DMatrix(Xk)) }
idx <- (n0 + 1):N; y <- F$y[idx]; rn <- F$r_next[idx]; tl <- F$trend[idx]; td <- F$Date[idx]; hard <- ifelse(tl == 1, pA, pB); ctrl <- ifelse(tl == 1, cA, cB)
pt_test <- function(y, pr) { nn <- length(y); py <- mean(y); px <- mean(pr); if (px %in% c(0, 1)) return(NA); P <- mean(pr == y); Ps <- py * px + (1 - py) * (1 - px); vP <- Ps * (1 - Ps) / nn; vPs <- ((2 * py - 1)^2 * px * (1 - px)) / nn + ((2 * px - 1)^2 * py * (1 - py)) / nn + 4 * py * px * (1 - py) * (1 - px) / nn^2; 1 - pnorm((P - Ps) / sqrt(vP - vPs)) }
auc <- function(s, y) { n1 <- sum(y == 1); n2 <- sum(y == 0); (sum(rank(s)[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n2) }
mrow <- function(nm, s, k = rep(TRUE, length(y))) { yy <- y[k]; ss <- s[k]; pr <- as.integer(ss > 0); tpr <- mean(pr[yy == 1] == 1); tnr <- mean(pr[yy == 0] == 0); data.frame(Model = nm, n = sum(k), DirAcc = round(mean(pr == yy) * 100, 2), BalancedAcc = round((tpr + tnr) / 2 * 100, 2), PT_p = round(pt_test(yy, pr), 3), IC = round(cor(ss, rn[k], method = "spearman"), 3), AUC = round(auc(ss, yy), 3)) }
res <- rbind(data.frame(Model = "always UP", n = length(y), DirAcc = round(mean(y) * 100, 2), BalancedAcc = 50, PT_p = NA, IC = NA, AUC = NA), mrow("Single XGB (same inputs)", pS - .5), mrow("MoE: gate = current regime (ER20 rule)", hard - .5), mrow("CONTROL: MoE with shuffled labels", ctrl - .5))
options(width = 200); cat(sprintf("\n════ MoE with CURRENT-REGIME gate — next-day direction, %s -> %s ════\n", td[1], tail(td, 1))); print(res, row.names = FALSE)
cat("\nInside each regime:\n"); for (nm in c("trending", "sideways")) { k <- if (nm == "trending") tl == 1 else tl == 0; print(rbind(cbind(Regime = nm, mrow("Single XGB", pS - .5, k)), cbind(Regime = nm, mrow("MoE expert", hard - .5, k))), row.names = FALSE) }

saveRDS(list(pS = pS, hard = hard, tl = tl, y = y, td = td, rn = rn), file.path(RDIR, "results/19b_moe.rds"))
