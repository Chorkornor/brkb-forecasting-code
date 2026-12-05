# STEP 2 — the "ladder": how well can we predict NEXT-DAY DIRECTION, adding information one rung at a time?
# Same rules for every rung: walk-forward (expanding window, refit every 20 days), test 2019-01-02 -> 2026-09-29,
# only data up to the close of day t is used to predict r[t+1]. No feature selection, no tuning on results.
source("restart_val/common.R"); suppressMessages(library(xgboost))
lag <- function(x, k) c(rep(NA, k), x[seq_len(length(x) - k)])
cl <- as.numeric(Cl(ohl)); hi <- as.numeric(Hi(ohl)); lo <- as.numeric(Lo(ohl)); op <- as.numeric(Op(ohl)); vo <- as.numeric(Vo(ohl))
F <- data.frame(Date = dates, ret_0 = r, ret_1 = lag(r, 1), ret_2 = lag(r, 2), ret_3 = lag(r, 3), ret_4 = lag(r, 4))
F$y <- as.integer(c(r[-1], NA) > 0); F$r_next <- c(r[-1], NA)
F$mean5 <- as.numeric(runMean(r, 5)); F$mean20 <- as.numeric(runMean(r, 20)); F$sd5 <- as.numeric(runSD(r, 5)); F$sd20 <- as.numeric(runSD(r, 20))
F$rsi14 <- as.numeric(RSI(adj, 14)); F$macd_sig <- as.numeric(MACD(adj, 12, 26, 9)[, "signal"]); bb <- BBands(adj, 20); F$bb_pct <- (adj - bb[, "dn"]) / (bb[, "up"] - bb[, "dn"])
F$range <- (hi - lo) / cl; F$vol_anom <- log(vo / as.numeric(runMean(vo, 20))); F$gap <- op / lag(cl, 1) - 1
vix <- lvl("VIX"); spy <- lvl("SPY"); tnx <- lvl("TNX"); F$vix_lvl <- vix; F$vix_d1 <- c(NA, diff(vix)); F$spy_r0 <- c(NA, diff(log(spy))); F$tnx_d1 <- c(NA, diff(tnx))
LAGS <- paste0("ret_", 0:4); TECH <- c(LAGS, "mean5", "mean20", "sd5", "sd20", "rsi14", "macd_sig", "bb_pct", "range", "vol_anom", "gap"); MKT <- c(TECH, "vix_lvl", "vix_d1", "spy_r0", "tnx_d1")
F <- F[complete.cases(F[, MKT]) & !is.na(F$y), ]; n0 <- sum(F$Date < TEST_FROM); nt <- nrow(F) - n0; td <- F$Date[(n0 + 1):nrow(F)]; yt <- F$y[(n0 + 1):nrow(F)]
cat(sprintf("rows %d | history before test %d | test days %d (%s -> %s) | up-share in test %.1f%%\n\n", nrow(F), n0, nt, td[1], td[nt], mean(yt) * 100))
params <- list(objective = "binary:logistic", eval_metric = "logloss", eta = 0.05, max_depth = 4, subsample = 0.8, colsample_bytree = 0.8, lambda = 1, alpha = 0.1, nthread = 4)
run_xgb <- function(feats, shuffle = FALSE, seeds = c(42, 123, 456)) { Pm <- matrix(NA, nt, length(seeds))
  for (si in seq_along(seeds)) { set.seed(seeds[si]); m <- NULL
    for (i in seq_len(nt)) { if (i == 1L || i %% 20 == 1L) { lab <- F$y[1:(n0 + i - 1)]; if (shuffle) lab <- sample(lab)
        m <- xgb.train(params, xgb.DMatrix(as.matrix(F[1:(n0 + i - 1), feats]), label = lab), nrounds = 300, verbose = 0) }
      Pm[i, si] <- predict(m, xgb.DMatrix(as.matrix(F[n0 + i, feats, drop = FALSE]))) } }
  rowMeans(Pm) }
run_ar <- function() { s <- numeric(nt); m <- NULL
  for (i in seq_len(nt)) { if (i == 1L || i %% 20 == 1L) m <- lm(r_next ~ ret_0 + ret_1 + ret_2 + ret_3 + ret_4, data = F[1:(n0 + i - 1), ]); s[i] <- predict(m, F[n0 + i, ]) }; s }
auc <- function(s, y) { n1 <- sum(y == 1); n2 <- sum(y == 0); (sum(rank(s)[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n2) }
scores <- list(`R0a  always UP` = rep(1, nt), `R0b  same direction as today (momentum)` = F$ret_0[(n0 + 1):nrow(F)], `R0c  opposite of today (reversal)` = -F$ret_0[(n0 + 1):nrow(F)],
               `R1   AR(5) regression on past returns` = run_ar())
cat("running ML rungs...\n"); scores[["R2   ML: past 5 returns only"]] <- run_xgb(LAGS) - .5; cat(" R2 done\n")
scores[["R3   ML: + technical indicators, volume, range, gap"]] <- run_xgb(TECH) - .5; cat(" R3 done\n")
scores[["R4   ML: + VIX, SPY, 10y yield (market info)"]] <- run_xgb(MKT) - .5; cat(" R4 done\n")
scores[["CTRL ML on R4 inputs, labels SHUFFLED (should be ~50%)"]] <- run_xgb(MKT, shuffle = TRUE) - .5; cat(" control done\n")
res <- do.call(rbind, lapply(names(scores), function(nm) { s <- scores[[nm]]; pr <- as.integer(s > 0); h <- sum(pr == yt); ci <- wil(h, nt)
  data.frame(Rung = nm, DirAcc = round(h / nt * 100, 2), CI95 = sprintf("%.1f-%.1f", ci[1]*100, ci[2]*100), p_vs_50 = round(binom.test(h, nt, .5)$p.value, 4), AUC = if (length(unique(s)) > 1) round(auc(s, yt), 4) else NA) }))
cat("\n════ NEXT-DAY DIRECTION, test 2019-2026 ════\n"); print(res, row.names = FALSE)
yr <- format(td, "%Y"); byyr <- sapply(names(scores)[c(1, 5, 6, 7)], function(nm) tapply(as.integer(scores[[nm]] > 0) == yt, yr, mean) * 100)
cat("\nAccuracy by year (%):\n"); print(round(byyr, 1)); saveRDS(list(res = res, byyr = byyr, scores = scores, td = td, yt = yt), file.path(RDIR, "results/02_direction_ladder.rds"))
