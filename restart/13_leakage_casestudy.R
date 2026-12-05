# STEP 13 — STUDY CASE ONLY: reproduce common "too good to be true" mistakes on our own data, next to the clean result.
# Nothing here is a valid result. Every FLAWED case is labelled; the point is to see how much each flaw inflates accuracy.
source("restart/common.R"); suppressMessages(library(xgboost))
lag <- function(x, k) c(rep(NA, k), x[seq_len(length(x) - k)]); lead <- function(x, k) c(x[-seq_len(k)], rep(NA, k))
cl <- as.numeric(Cl(ohl)); hi <- as.numeric(Hi(ohl)); lo <- as.numeric(Lo(ohl)); vo <- as.numeric(Vo(ohl))
F <- data.frame(Date = dates, adj = adj, r0 = r); for (k in 1:4) F[[paste0("r", k)]] <- lag(r, k)
F$m5 <- as.numeric(runMean(r, 5)); F$m20 <- as.numeric(runMean(r, 20)); F$s5 <- as.numeric(runSD(r, 5)); F$s20 <- as.numeric(runSD(r, 20))
F$rsi <- as.numeric(RSI(adj, 14)); F$rng <- (hi - lo) / cl; F$vola <- log(vo / as.numeric(runMean(vo, 20)))
F$vix <- lvl("VIX"); F$spy0 <- c(NA, diff(log(lvl("SPY"))))
FEAT <- c("r0", paste0("r", 1:4), "m5", "m20", "s5", "s20", "rsi", "rng", "vola", "vix", "spy0")
F$y1 <- as.integer(lead(r, 1) > 0)                                   # clean label: next-day up?
F$y2_leaky <- as.integer((r + lead(r, 1)) > 0)                       # FLAW 3: label contains r[t], which is already known
F$y5 <- as.integer(vapply(seq_len(n), function(i) if (i + 5 <= n) sum(r[(i + 1):(i + 5)]) else NA_real_, 0) > 0)  # 5-day-ahead label (overlapping)
F <- F[complete.cases(F[, FEAT]) & !is.na(F$y1) & !is.na(F$y5) & !is.na(F$y2_leaky), ]
n0 <- sum(F$Date < TEST_FROM); nt <- nrow(F) - n0; ti <- (n0 + 1):nrow(F)
P <- list(objective = "binary:logistic", eta = 0.05, max_depth = 4, subsample = 0.8, colsample_bytree = 0.8, nthread = 4)
fit <- function(X, y, nr = 100) xgb.train(P, xgb.DMatrix(as.matrix(X), label = y), nrounds = nr, verbose = 0)
wf <- function(feats, ylab, purge = 0, step = 60, shuffle = FALSE) { p <- numeric(nt); m <- NULL; set.seed(1)
  for (i in seq_len(nt)) { if (i == 1L || i %% step == 1L) { idx <- 1:(n0 + i - 1 - purge); yy <- F[[ylab]][idx]; if (shuffle) yy <- sample(yy); m <- fit(F[idx, feats], yy) }
    p[i] <- predict(m, xgb.DMatrix(as.matrix(F[n0 + i, feats, drop = FALSE]))) }; p }
acc <- function(p, y) mean((p > .5) == y)
rep1 <- function(nm, a, nn, base) { ci <- wil(round(a * nn), nn); cat(sprintf("%-62s %5.1f%%  CI %.1f-%.1f  (baseline always-UP %.1f%%)\n", nm, a * 100, ci[1]*100, ci[2]*100, base * 100)) }
out <- list(); b1 <- mean(F$y1[ti]); b5 <- mean(F$y5[ti]); b2 <- mean(F$y2_leaky[ti])
cat(sprintf("test days %d (%s -> %s)\n\n", nt, F$Date[ti[1]], F$Date[nrow(F)]))

cat("── CLEAN ──\n")
p <- wf(FEAT, "y1"); out$clean1 <- acc(p, F$y1[ti]); rep1("CLEAN  1-day direction, walk-forward", out$clean1, nt, b1)
p <- wf(FEAT, "y5", purge = 5); out$clean5 <- acc(p, F$y5[ti]); rep1("CLEAN  5-day direction, walk-forward + purge 5", out$clean5, nt, b5)
p <- wf(FEAT, "y1", shuffle = TRUE); out$ctrl <- acc(p, F$y1[ti]); rep1("CONTROL  shuffled labels (should be ~50%)", out$ctrl, nt, b1)

cat("\n── FLAWED (do not use) ──\n")
# FLAW 1: random train/test split on overlapping 5-day labels (neighbouring days share the label)
set.seed(7); tst <- sample(nrow(F), round(.2 * nrow(F))); m <- fit(F[-tst, FEAT], F$y5[-tst])
out$f1 <- acc(predict(m, xgb.DMatrix(as.matrix(F[tst, FEAT]))), F$y5[tst]); rep1("FLAW 1  random 80/20 split, 5-day label", out$f1, length(tst), mean(F$y5[tst]))
# FLAW 3: look-ahead label (2-day sum includes today's known return) — the original 65% mistake
p <- wf(FEAT, "y2_leaky"); out$f3 <- acc(p, F$y2_leaky[ti]); rep1("FLAW 3  2-day label = r[t]+r[t+1] (includes known r[t])", out$f3, nt, b2)
# FLAW 4/5: pick the 'best' 10 of 200 junk features using labels over the WHOLE sample incl. test, then walk-forward
set.seed(11); J <- matrix(rnorm(nrow(F) * 200), nrow(F)); colnames(J) <- paste0("junk", 1:200); F2 <- cbind(F, J)
sel <- names(sort(abs(cor(J[ti, ], F$y1[ti])[, 1]), decreasing = TRUE))[1:10]            # selection peeks at test labels
F_bak <- F; F <- F2; p <- wf(sel, "y1"); out$f4 <- acc(p, F$y1[ti]); F <- F_bak
rep1("FLAW 4  pick 10 best of 200 PURE-NOISE features using test labels", out$f4, nt, b1)
# FLAW 5: tune on the test set — try 40 seeds/configs, report the best one
set.seed(3); best <- 0; accs <- numeric(40)
for (k in 1:40) { Pk <- P; Pk$max_depth <- sample(2:6, 1); Pk$eta <- sample(c(.02, .05, .1), 1); Pk$seed <- k; Pk$colsample_bytree <- runif(1, .4, 1)
  idx <- 1:n0; mk <- xgb.train(Pk, xgb.DMatrix(as.matrix(F[idx, FEAT]), label = F$y1[idx]), nrounds = sample(c(50, 100, 200), 1), verbose = 0)
  accs[k] <- acc(predict(mk, xgb.DMatrix(as.matrix(F[ti, FEAT]))), F$y1[ti]) }
out$f5 <- max(accs); rep1("FLAW 5  best of 40 configs chosen on the test set (1-day)", out$f5, nt, b1); cat(sprintf("        (median of the same 40 configs: %.1f%%)\n", median(accs) * 100))
# FLAW 2: predict the price LEVEL, report R^2 — looks perfect because tomorrow's price ~ today's price
tr <- 1:n0; fl <- lm(lead(adj, 1) ~ adj + r0 + m5 + m20 + vix, data = F, subset = tr)
yt <- lead(F$adj, 1)[ti[-nt]]; pr <- predict(fl, F[ti[-nt], ]); r2 <- 1 - sum((yt - pr)^2) / sum((yt - mean(yt))^2); r2n <- 1 - sum((yt - F$adj[ti[-nt]])^2) / sum((yt - mean(yt))^2)
cat(sprintf("FLAW 2  price-LEVEL regression, out-of-sample R^2 = %.3f  (naive 'tomorrow = today' R^2 = %.3f)\n", r2, r2n))
cat(sprintf("        …but its NEXT-DAY DIRECTION accuracy is only %.1f%%\n", mean((pr > F$adj[ti[-nt]]) == (yt > F$adj[ti[-nt]])) * 100))
saveRDS(out, file.path(RDIR, "results/13_leakage_casestudy.rds"))
