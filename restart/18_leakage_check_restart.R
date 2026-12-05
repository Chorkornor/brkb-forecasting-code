# 18_leakage_check_restart.R — (1) TRUNCATION TEST for the restart feature sets (02 direction features, 03 volatility inputs, 09/10 extras)
#                              (2) POSITIVE CONTROL: deliberately leak tomorrow's return into the model and confirm the pipeline lights up (accuracy -> ~100%)
source("restart/common.R"); suppressMessages(library(xgboost))
T_CUT <- as.Date("2024-05-22")
lagv <- function(x, k) c(rep(NA, k), x[seq_len(length(x) - k)])
build <- function(ohl_, extra_) {      # same recipes as 02 / 03 / 09, parameterised by the raw data available
  d <- as.Date(index(ohl_)); nn <- length(d); ad <- as.numeric(Ad(ohl_)); rr <- c(NA, diff(log(ad))); hi <- as.numeric(Hi(ohl_)); lo <- as.numeric(Lo(ohl_)); cl <- as.numeric(Cl(ohl_)); op <- as.numeric(Op(ohl_)); vo <- as.numeric(Vo(ohl_))
  lv <- function(nm) { z <- zoo::na.locf(merge(xts(rep(NA, nn), d), extra_[[nm]])[, 2], maxgap = 3, na.rm = FALSE); as.numeric(z[d]) }
  vix <- lv("VIX"); spy <- lv("SPY"); tnx <- lv("TNX"); v9 <- lv("V9D"); v3m <- lv("V3M"); vvix <- lv("VVIX"); skw <- lv("SKEW")
  pv <- pmax((log(hi / lo))^2 / (4 * log(2)), 1e-7); pv <- ifelse(is.na(pv), rr^2, pv); m5 <- as.numeric(runMean(pv, 5)); m21 <- as.numeric(runMean(pv, 21)); bb <- BBands(ad, 20)
  ym <- format(d, "%Y-%m"); fe <- ave(seq_len(nn), ym, FUN = function(i) rev(seq_along(i))); fs <- ave(seq_len(nn), ym, FUN = seq_along)
  data.frame(Date = d, ret_0 = rr, ret_1 = lagv(rr, 1), ret_4 = lagv(rr, 4), mean5 = as.numeric(runMean(rr, 5)), mean20 = as.numeric(runMean(rr, 20)), sd5 = as.numeric(runSD(rr, 5)), sd20 = as.numeric(runSD(rr, 20)), rsi14 = as.numeric(RSI(ad, 14)),
    macd_sig = as.numeric(MACD(ad, 12, 26, 9)[, "signal"]), bb_pct = (ad - bb[, "dn"]) / (bb[, "up"] - bb[, "dn"]), range = (hi - lo) / cl, vol_anom = log(vo / as.numeric(runMean(vo, 20))), gap = op / lagv(cl, 1) - 1,
    vix_lvl = vix, vix_d1 = c(NA, diff(vix)), spy_r0 = c(NA, diff(log(spy))), tnx_d1 = c(NA, diff(tnx)), har_d1 = log(pv), har_w = log(m5), har_m = log(m21), logvix = log((vix / 100)^2 / 252), ts_9d = log(v9 / vix), ts_3m = log(vix / v3m), vvix = vvix, skew = skw,
    vol_rank_w = log(m5) - as.numeric(runMedian(log(m5), 252)), month_end = as.integer(fe <= 2), tom = as.integer(fs <= 3)) }
full <- build(ohl, extra); keep <- as.Date(index(ohl)) <= T_CUT
trunc <- build(ohl[keep], lapply(extra, function(x) if (is.null(x)) NULL else x[index(x) <= T_CUT]))
m <- merge(full, trunc, by = "Date", suffixes = c(".f", ".t")); m <- m[m$Date <= T_CUT - 3, ]
cols <- setdiff(names(full), "Date"); res <- t(sapply(cols, function(cn) { a <- m[[paste0(cn, ".f")]]; b <- m[[paste0(cn, ".t")]]; ok <- !is.na(a) & !is.na(b); c(max_abs_diff = if (any(ok)) max(abs(a[ok] - b[ok])) else NA, n_compared = sum(ok)) }))
cat(sprintf("TRUNCATION TEST: %d features rebuilt from data <= %s and compared with the full-data build on dates <= %s\n", length(cols), T_CUT, T_CUT - 3)); print(signif(res, 3)); cat(sprintf("\nMax difference over all features: %.3e  (0 = no feature uses future data)\n", max(res[, 1], na.rm = TRUE)))
bad <- rownames(res)[res[, 1] > 1e-9]; cat("Features with differences:", if (length(bad)) paste(bad, collapse = ", ") else "none", "\n")
# ---- POSITIVE CONTROL ----
F <- full; F$y <- as.integer(c(r[-1], NA) > 0); F$LEAK_r_next <- c(r[-1], NA)                                             # LEAK: tomorrow's return
base <- c("ret_0", "ret_1", "ret_4", "mean5", "mean20", "sd5", "sd20", "rsi14", "macd_sig", "bb_pct", "range", "vol_anom", "gap", "vix_lvl", "vix_d1", "spy_r0", "tnx_d1")
F <- F[complete.cases(F[, c(base, "LEAK_r_next", "y")]), ]; n0 <- sum(F$Date < TEST_FROM); nt <- nrow(F) - n0; yt <- F$y[(n0 + 1):nrow(F)]
params <- list(objective = "binary:logistic", eta = 0.05, max_depth = 4, subsample = 0.8, colsample_bytree = 0.8, lambda = 1, alpha = 0.1, nthread = 4)
runp <- function(feats) { set.seed(42); p <- numeric(nt); m <- NULL; for (i in seq_len(nt)) { if (i == 1L || i %% 20 == 1L) m <- xgb.train(params, xgb.DMatrix(as.matrix(F[1:(n0 + i - 1), feats]), label = F$y[1:(n0 + i - 1)]), nrounds = 150, verbose = 0); p[i] <- predict(m, xgb.DMatrix(as.matrix(F[n0 + i, feats, drop = FALSE]))) }; p }
pc <- data.frame(Model = c("honest features", "honest + LEAK (tomorrow's return)"), DirAcc = NA); pc$DirAcc[1] <- round(mean((runp(base) > .5) == yt) * 100, 1); pc$DirAcc[2] <- round(mean((runp(c(base, "LEAK_r_next")) > .5) == yt) * 100, 1)
cat("\nPOSITIVE CONTROL (the pipeline must light up when a leak exists):\n"); print(pc, row.names = FALSE)
