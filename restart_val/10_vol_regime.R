# 10_vol_regime.R — classifier for the volatility REGIME: will next-5-day variance be ABOVE its trailing 252-day median? (high-vol regime)
# PRE-SPECIFIED: success = beats the PERSISTENCE baseline (current 5d variance above its 252d median -> regime stays high) with a paired test.
# Inputs known at the close of day t only (incl. calendar facts known in advance). Walk-forward 2019-01-02..end, refit every 20 days, purge 5 days, 3 seeds, no feature selection.
source("restart_val/common.R"); suppressMessages(library(xgboost))
lag <- function(x, k) c(rep(NA, k), x[seq_len(length(x) - k)])
hi <- as.numeric(Hi(ohl)); lo <- as.numeric(Lo(ohl)); cl <- as.numeric(Cl(ohl)); vo <- as.numeric(Vo(ohl))
pv <- pmax((log(hi / lo))^2 / (4 * log(2)), 1e-7); pv <- ifelse(is.na(pv), r^2, pv); m5 <- as.numeric(runMean(pv, 5)); m21 <- as.numeric(runMean(pv, 21)); fwd5 <- c(m5[-(1:5)], rep(NA, 5))
vix <- lvl("VIX"); v9 <- lvl("V9D"); v3m <- lvl("V3M"); vvix <- lvl("VVIX"); skew <- lvl("SKEW"); spy <- lvl("SPY"); tnx <- lvl("TNX")
w <- log(m5); med60 <- as.numeric(runMedian(w, 252)); fwd_log <- log(fwd5)
ym <- format(dates, "%Y-%m"); from_end <- ave(seq_len(n), ym, FUN = function(i) rev(seq_along(i))); from_start <- ave(seq_len(n), ym, FUN = seq_along)
third_fri <- function(y, m) { x <- as.Date(sprintf("%d-%02d-01", y, m)); x + ((5 - as.integer(format(x, "%u"))) %% 7) + 14 }
opx <- as.character(unlist(lapply(2000:2026, function(y) sapply(1:12, function(m) as.character(third_fri(y, m)))))); opex <- as.integer(as.character(dates) %in% opx)
sat <- function(y, m, last = FALSE) { if (!last) { x <- as.Date(sprintf("%d-%02d-01", y, m)); x + ((6 - as.integer(format(x, "%u"))) %% 7) } else { x <- seq(as.Date(sprintf("%d-%02d-01", y, m)), by = "day", length.out = 31); x <- x[format(x, "%m") == sprintf("%02d", m)]; max(x[format(x, "%u") == "6"]) } }
esat <- as.Date(unlist(lapply(2015:2030, function(y) c(as.character(sat(y, 2, TRUE)), as.character(sat(y, 5)), as.character(sat(y, 8)), as.character(sat(y, 11))))))
earn_next <- as.integer(sapply(seq_len(n), function(i) if (i == n) 0L else any(esat > dates[i] & esat < dates[i + 1])))
D <- data.frame(Date = dates, y = as.integer(fwd_log > med60), rule = as.integer(w > med60),
  d1 = log(pv), w = w, m = log(m21), vol_rank60 = w - med60, w_minus_m = w - log(m21), logvix = log((vix / 100)^2 / 252), vix_minus_w = log((vix / 100)^2 / 252) - w, vix_d1 = c(NA, diff(vix)),
  ts_9d = log(v9 / vix), ts_3m = log(vix / v3m), vvix = vvix, skew = skew, ret_0 = r, ret_1 = lag(r, 1), sd5 = as.numeric(runSD(r, 5)), sd20 = as.numeric(runSD(r, 20)), range = (hi - lo) / cl, vol_anom = log(vo / as.numeric(runMean(vo, 20))),
  spy_r0 = c(NA, diff(log(spy))), tnx_d1 = c(NA, diff(tnx)), dow = as.integer(format(dates, "%u")), month_end = as.integer(from_end <= 2), tom = as.integer(from_start <= 3), opex_next = c(opex[-1], 0), earn_next = earn_next)
CORE <- c("vol_rank60", "w_minus_m", "vix_minus_w")  # here vol_rank60 = current log-variance minus its 252d median
ALL <- setdiff(names(D), c("Date", "y", "rule"))
D <- D[complete.cases(D[, c(ALL, "rule")]) & !is.na(D$y), ]; n0 <- sum(D$Date < TEST_FROM); N <- nrow(D); nt <- N - n0; td <- D$Date[(n0 + 1):N]; yt <- D$y[(n0 + 1):N]
cat(sprintf("rows %d | test %d days (%s -> %s) | P(vol rises) = %.1f%%\n", N, nt, td[1], td[nt], mean(yt) * 100))
params <- list(objective = "binary:logistic", eval_metric = "logloss", eta = 0.05, max_depth = 3, subsample = 0.8, colsample_bytree = 0.8, lambda = 2, alpha = 0.1, nthread = 4)
run_xgb <- function(feats, seeds = c(42, 123, 456)) { Pm <- matrix(NA, nt, length(seeds)); for (si in seq_along(seeds)) { set.seed(seeds[si]); m <- NULL
    for (i in seq_len(nt)) { if (i == 1L || i %% 20 == 1L) { tr <- 1:(n0 + i - 5); m <- xgb.train(params, xgb.DMatrix(as.matrix(D[tr, feats]), label = D$y[tr]), nrounds = 250, verbose = 0) }
      Pm[i, si] <- predict(m, xgb.DMatrix(as.matrix(D[n0 + i, feats, drop = FALSE]))) } }; rowMeans(Pm) }
run_glm <- function(feats) { p <- numeric(nt); m <- NULL; for (i in seq_len(nt)) { if (i == 1L || i %% 20 == 1L) { tr <- 1:(n0 + i - 5); m <- glm(reformulate(feats, "y"), D[tr, ], family = binomial) }; p[i] <- predict(m, D[n0 + i, , drop = FALSE], type = "response") }; p }
P <- list(`M1 XGB: all inputs (incl. VIX term structure, calendar)` = run_xgb(ALL), `M2 Logistic: 3 core inputs` = run_glm(CORE), `M3 XGB: core + VIX family only` = run_xgb(c(CORE, "logvix", "ts_9d", "ts_3m", "vvix", "skew", "vix_d1")))
cat("models done\n"); rule <- D$rule[(n0 + 1):N]; idx <- seq_len(nt); no <- idx[seq(1, nt, by = 5)]
auc <- function(s, y) { n1 <- sum(y == 1); n2 <- sum(y == 0); (sum(rank(s)[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n2) }
acc_row <- function(lbl, pr, sc = NULL) { h_all <- pr == yt; hit <- h_all[no]; ci <- wil(sum(hit), length(no)); data.frame(Model = lbl, Acc_all_days = round(mean(h_all) * 100, 1), Acc_nonoverlap = round(mean(hit) * 100, 1), CI95 = sprintf("%.0f-%.0f", ci[1] * 100, ci[2] * 100), AUC = if (is.null(sc)) NA else round(auc(sc, yt), 3)) }
res <- rbind(acc_row("Majority class", rep(as.integer(mean(yt) > .5), nt)), acc_row("PERSISTENCE: current 5d variance above 252d median -> stays high", rule), do.call(rbind, lapply(names(P), function(nm) acc_row(nm, as.integer(P[[nm]] > .5), P[[nm]]))))
cat("\n════ 'Will next-5-day volatility be ABOVE its 1-year median (high-vol regime)?'  (non-overlapping = every 5th day, n =", length(no), ") ════\n"); print(res, row.names = FALSE)
set.seed(5); B <- 3000; blk <- 20; nn <- nt
bootd <- function(pr) { d <- numeric(B); a <- as.integer(pr == yt); b <- as.integer(rule == yt); for (i in seq_len(B)) { st <- sample(seq_len(nn - blk + 1), ceiling(nn / blk), replace = TRUE); ii <- unlist(lapply(st, function(s) s:(s + blk - 1)))[1:nn]; d[i] <- mean(a[ii]) - mean(b[ii]) }; c(obs = (mean(a) - mean(b)) * 100, lo = quantile(d, .025) * 100, hi = quantile(d, .975) * 100) }
cat("\nPaired block bootstrap on ALL days (20-day blocks): accuracy of model MINUS persistence (percentage points)\n")
for (nm in names(P)) { b <- bootd(as.integer(P[[nm]] > .5)); cat(sprintf("  %-62s %+.2f pts  CI [%+.2f, %+.2f] %s\n", nm, b[1], b[2], b[3], ifelse(b[2] > 0, "<- BEATS persistence", ifelse(b[3] < 0, "<- WORSE than persistence", "(no difference)")))) }
yr <- format(td, "%Y"); byyr <- sapply(c(list(rule = rule), lapply(P, function(p) as.integer(p > .5))), function(pr) tapply(pr == yt, yr, mean) * 100); colnames(byyr)[2:4] <- c("M1_xgb_all", "M2_logit_core", "M3_xgb_vix"); cat("\nAccuracy by year (%), all days:\n"); print(round(byyr, 1))
saveRDS(list(res = res, P = P, td = td, yt = yt, rule = rule), file.path(RDIR, "results/10_vol_regime.rds"))
