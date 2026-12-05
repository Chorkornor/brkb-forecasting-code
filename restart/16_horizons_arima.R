# 16_horizons_arima.R — direction at horizons 1, 2, 5, 10 days under ONE rule set: always-up | AR(5) | ARIMA (auto, refit every 60d) | XGBoost (R4-type inputs)
# Target for horizon h: sign of r[t+1]+...+r[t+h]; walk-forward 2019-01-02.., train rows <= t-h (purged); metrics on NON-OVERLAPPING days (every h-th test day): BalancedAcc, PT p, IC, AUC.
source("restart/common.R"); suppressMessages({library(xgboost); library(forecast)})
lag <- function(x, k) c(rep(NA, k), x[seq_len(length(x) - k)]); hi <- as.numeric(Hi(ohl)); lo <- as.numeric(Lo(ohl)); cl <- as.numeric(Cl(ohl)); op <- as.numeric(Op(ohl)); vo <- as.numeric(Vo(ohl))
vix <- lvl("VIX"); spy <- lvl("SPY"); tnx <- lvl("TNX"); H <- c(1, 2, 5, 10)
fsum <- function(h) { x <- rep(NA_real_, n); for (t in seq_len(n - h)) x[t] <- sum(r[(t + 1):(t + h)]); x }
F <- data.frame(Date = dates, ret_0 = r, ret_1 = lag(r, 1), ret_2 = lag(r, 2), ret_3 = lag(r, 3), ret_4 = lag(r, 4), mean5 = as.numeric(runMean(r, 5)), mean20 = as.numeric(runMean(r, 20)), sd5 = as.numeric(runSD(r, 5)), sd20 = as.numeric(runSD(r, 20)),
  rsi14 = as.numeric(RSI(adj, 14)), macd_sig = as.numeric(MACD(adj, 12, 26, 9)[, "signal"]), range = (hi - lo) / cl, vol_anom = log(vo / as.numeric(runMean(vo, 20))), gap = op / lag(cl, 1) - 1, vix_lvl = vix, vix_d1 = c(NA, diff(vix)), spy_r0 = c(NA, diff(log(spy))), tnx_d1 = c(NA, diff(tnx)))
bb <- BBands(adj, 20); F$bb_pct <- (adj - bb[, "dn"]) / (bb[, "up"] - bb[, "dn"]); for (h in H) F[[paste0("s", h)]] <- fsum(h)
MKT <- c(paste0("ret_", 0:4), "mean5", "mean20", "sd5", "sd20", "rsi14", "macd_sig", "bb_pct", "range", "vol_anom", "gap", "vix_lvl", "vix_d1", "spy_r0", "tnx_d1")
F <- F[complete.cases(F[, MKT]), ]; n0 <- sum(F$Date < TEST_FROM); N <- nrow(F); nt <- N - n0; rr <- r[match(F$Date, dates)]
params <- list(objective = "binary:logistic", eta = 0.05, max_depth = 4, subsample = 0.8, colsample_bytree = 0.8, lambda = 1, alpha = 0.1, nthread = 4)
res <- list(); cat(sprintf("test days %d (%s -> %s)\n", nt, F$Date[n0 + 1], F$Date[N]))
# ARIMA: refit every 60 days on the last 1000 daily returns; h-step mean forecasts (sum over horizon)
arima_sc <- matrix(NA, nt, length(H)); fit <- NULL
for (i in seq_len(nt)) { if (i == 1L || i %% 60 == 1L) { ti <- n0 + i - 1; fit <- tryCatch(auto.arima(rr[max(2, ti - 999):ti], max.p = 3, max.q = 3, max.d = 0, seasonal = FALSE, stepwise = TRUE, approximation = TRUE), error = function(e) NULL) }
  if (!is.null(fit)) { ti <- n0 + i; xx <- rr[max(2, ti - 999):ti]; f10 <- tryCatch(as.numeric(forecast(Arima(xx, model = fit), h = 10)$mean), error = function(e) rep(0, 10)); arima_sc[i, ] <- sapply(H, function(h) sum(f10[1:h])) } }
cat("ARIMA done\n")
pt_test <- function(y, pr) { nn <- length(y); py <- mean(y); px <- mean(pr); if (px %in% c(0, 1)) return(NA); P <- mean(pr == y); Ps <- py * px + (1 - py) * (1 - px); vP <- Ps * (1 - Ps) / nn; vPs <- ((2 * py - 1)^2 * px * (1 - px)) / nn + ((2 * px - 1)^2 * py * (1 - py)) / nn + 4 * py * px * (1 - py) * (1 - px) / nn^2; 1 - pnorm((P - Ps) / sqrt(vP - vPs)) }
auc <- function(s, y) { n1 <- sum(y == 1); n2 <- sum(y == 0); (sum(rank(s)[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n2) }
for (hi_ in seq_along(H)) { h <- H[hi_]; ycol <- paste0("s", h); yv <- F[[ycol]]; yb <- as.integer(yv > 0)
  xs <- matrix(NA, nt, 3); for (si in 1:3) { set.seed(c(42, 123, 456)[si]); m <- NULL; for (i in seq_len(nt)) { if (i == 1L || i %% 20 == 1L) { tr <- 1:(n0 + i - h); tr <- tr[!is.na(yb[tr])]; m <- xgb.train(params, xgb.DMatrix(as.matrix(F[tr, MKT]), label = yb[tr]), nrounds = 250, verbose = 0) }; xs[i, si] <- predict(m, xgb.DMatrix(as.matrix(F[n0 + i, MKT, drop = FALSE]))) } }
  ar <- numeric(nt); m <- NULL; for (i in seq_len(nt)) { if (i == 1L || i %% 20 == 1L) { tr <- 1:(n0 + i - h); tr <- tr[!is.na(yv[tr])]; m <- lm(reformulate(paste0("ret_", 0:4), ycol), F[tr, ]) }; ar[i] <- predict(m, F[n0 + i, , drop = FALSE]) }
  idx <- (n0 + 1):N; ytest <- yb[idx]; yret <- yv[idx]; ok <- !is.na(ytest); no <- which(ok)[seq(1, sum(ok), by = h)]
  sc <- list(`always UP` = rep(1, nt), `AR(5)` = ar, `ARIMA (auto)` = arima_sc[, hi_], `XGBoost` = rowMeans(xs) - .5)
  for (nm in names(sc)) { s <- sc[[nm]][no]; pr <- as.integer(s > 0); y <- ytest[no]; tpr <- mean(pr[y == 1] == 1); tnr <- mean(pr[y == 0] == 0)
    res[[length(res) + 1]] <- data.frame(Horizon = paste0(h, "d"), Model = nm, n_nonovl = length(no), DirAcc = round(mean(pr == y) * 100, 1), BalancedAcc = round((tpr + tnr) / 2 * 100, 1), PT_p = round(pt_test(y, pr), 3),
      IC = if (length(unique(s)) > 1) round(cor(s, yret[no], method = "spearman"), 3) else NA, AUC = if (length(unique(s)) > 1) round(auc(s, y), 3) else NA) }
  cat(sprintf("horizon %dd done\n", h)) }
tab <- do.call(rbind, res); options(width = 200); print(tab, row.names = FALSE); saveRDS(tab, file.path(RDIR, "results/16_horizons.rds"))
