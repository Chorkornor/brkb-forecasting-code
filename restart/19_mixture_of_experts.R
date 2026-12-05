# 19_mixture_of_experts.R — Mixture of Experts for next-day DIRECTION: Expert A (trending regime), Expert B (sideways / mean-reverting), Gate C (predicts the regime ahead).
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
# regime label: ER_fwd10 above the median of PAST fully-known ER values (expanding, only rows <= t-10)
lab <- rep(NA_integer_, N); for (t in 60:N) { past <- F$fwd_er[1:(t - H)]; past <- past[!is.na(past)]; if (length(past) > 100 && !is.na(F$fwd_er[t])) lab[t] <- as.integer(F$fwd_er[t] > median(past)) }; F$trend <- lab
cat(sprintf("rows %d | test days %d | share 'trending' among labelled rows: %.1f%%\n", N, nt, mean(F$trend, na.rm = TRUE) * 100))
pd <- list(objective = "binary:logistic", eta = 0.05, max_depth = 4, subsample = 0.8, colsample_bytree = 0.8, lambda = 1, alpha = 0.1, nthread = 4)
fitx <- function(X, y, seed) { set.seed(seed); xgb.train(pd, xgb.DMatrix(as.matrix(X), label = y), nrounds = 200, verbose = 0) }
SEEDS <- c(42, 123, 456); gate <- numeric(nt); pA <- numeric(nt); pB <- numeric(nt); pS <- numeric(nt); cA <- numeric(nt); cB <- numeric(nt)    # c* = control (shuffled labels)
for (i in seq(1, nt, by = 20)) { k <- i:min(i + 19, nt); tr <- 1:(n0 + i - H); trl <- tr[!is.na(F$trend[tr])]; trd <- 1:(n0 + i - 1); Xk <- as.matrix(F[n0 + k, IN, drop = FALSE])
  gate[k] <- rowMeans(sapply(SEEDS, function(s) predict(fitx(F[trl, IN], F$trend[trl], s), xgb.DMatrix(Xk))))
  ia <- trl[F$trend[trl] == 1]; ib <- trl[F$trend[trl] == 0]
  pA[k] <- rowMeans(sapply(SEEDS, function(s) predict(fitx(F[ia, IN], F$y[ia], s), xgb.DMatrix(Xk)))); pB[k] <- rowMeans(sapply(SEEDS, function(s) predict(fitx(F[ib, IN], F$y[ib], s), xgb.DMatrix(Xk))))
  pS[k] <- rowMeans(sapply(SEEDS, function(s) predict(fitx(F[trd, IN], F$y[trd], s), xgb.DMatrix(Xk))))
  set.seed(k[1]); cA[k] <- predict(fitx(F[ia, IN], sample(F$y[ia]), 1), xgb.DMatrix(Xk)); cB[k] <- predict(fitx(F[ib, IN], sample(F$y[ib]), 1), xgb.DMatrix(Xk)); if (i %% 200 == 1) cat(sprintf("  step %d / %d\n", i, nt)) }
idx <- (n0 + 1):N; y <- F$y[idx]; rn <- F$r_next[idx]; tl <- F$trend[idx]; td <- F$Date[idx]
soft <- gate * pA + (1 - gate) * pB; hard <- ifelse(gate > .5, pA, pB); oracle <- ifelse(tl == 1, pA, pB); ctrl <- gate * cA + (1 - gate) * cB
x2 <- readRDS(file.path(RDIR, "results/02_direction_ladder.rds")); mm <- match(td, as.Date(x2$td)); sc <- x2$scores; rk <- function(s) rank(s) / length(s)
ens <- (rk(sc[[grep("^R1", names(sc))]][mm]) + rk(sc[[grep("^R2", names(sc))]][mm]) + rk(sc[[grep("^R3", names(sc))]][mm]) + rk(sc[[grep("^R4", names(sc))]][mm])) / 4 - .5
pt_test <- function(y, pr) { nn <- length(y); py <- mean(y); px <- mean(pr); if (px %in% c(0, 1)) return(NA); P <- mean(pr == y); Ps <- py * px + (1 - py) * (1 - px); vP <- Ps * (1 - Ps) / nn; vPs <- ((2 * py - 1)^2 * px * (1 - px)) / nn + ((2 * px - 1)^2 * py * (1 - py)) / nn + 4 * py * px * (1 - py) * (1 - px) / nn^2; 1 - pnorm((P - Ps) / sqrt(vP - vPs)) }
auc <- function(s, y) { n1 <- sum(y == 1); n2 <- sum(y == 0); (sum(rank(s)[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n2) }
mrow <- function(nm, s, k = rep(TRUE, length(y))) { yy <- y[k]; ss <- s[k]; pr <- as.integer(ss > 0); tpr <- mean(pr[yy == 1] == 1); tnr <- mean(pr[yy == 0] == 0); data.frame(Model = nm, n = sum(k), DirAcc = round(mean(pr == yy) * 100, 2), BalancedAcc = round((tpr + tnr) / 2 * 100, 2), PT_p = round(pt_test(yy, pr), 3), IC = round(cor(ss, rn[k], method = "spearman"), 3), AUC = round(auc(ss, yy), 3)) }
res <- rbind(data.frame(Model = "always UP", n = length(y), DirAcc = round(mean(y) * 100, 2), BalancedAcc = 50, PT_p = NA, IC = NA, AUC = NA), mrow("Single XGB (same inputs)", pS - .5), mrow("Ensemble: rank-average of AR + 3 XGB variants", ens), mrow("MoE soft: g*A + (1-g)*B", soft - .5), mrow("MoE hard routing (g > 0.5)", hard - .5),
  mrow("CONTROL: MoE with shuffled labels", ctrl - .5), mrow("ORACLE gate (uses true future regime) [diagnostic only]", oracle - .5))
options(width = 200); cat(sprintf("\n════ MIXTURE OF EXPERTS — next-day direction, %s -> %s ════\n", td[1], tail(td, 1))); print(res, row.names = FALSE)
okg <- !is.na(tl); gacc <- mean((gate[okg] > .5) == (tl[okg] == 1)); cat(sprintf("\nGate C: accuracy of predicting the 10-day regime = %.1f%%, AUC = %.3f, majority class %.1f%%, share routed to A (trending) = %.1f%%\n", gacc * 100, auc(gate[okg], tl[okg]), max(mean(tl[okg]), 1 - mean(tl[okg])) * 100, mean(gate > .5) * 100))
cat("\nBalanced accuracy inside each (predicted) regime — does specialisation help?\n"); for (nm in c("trending (gate>0.5)", "sideways (gate<=0.5)")) { k <- if (grepl("^trending", nm)) gate > .5 else gate <= .5
  print(rbind(cbind(Regime = nm, mrow("Single XGB", pS - .5, k)), cbind(Regime = nm, mrow("MoE hard routing", hard - .5, k)), cbind(Regime = nm, mrow("MoE oracle", oracle - .5, k & okg))), row.names = FALSE) }
saveRDS(list(res = res, gate = gate, pA = pA, pB = pB, pS = pS, td = td, y = y, tl = tl), file.path(RDIR, "results/19_moe.rds"))
