# STEP 3 — the same kind of ladder for VOLATILITY: predict the average daily variance of the NEXT 5 days.
# Rungs: naive (last 5 days) -> EWMA -> GARCH -> HAR (lags of vol) -> HAR-X (+VIX) -> ML (+technical/market inputs).
# Same walk-forward rules, test 2019-01-02 -> end; labels purged (a training row's label must be fully known before the test day).
source("restart_s11/common.R"); suppressMessages({library(xgboost); library(rugarch)})
lag <- function(x, k) c(rep(NA, k), x[seq_len(length(x) - k)])
hi <- as.numeric(Hi(ohl)); lo <- as.numeric(Lo(ohl)); cl <- as.numeric(Cl(ohl)); op <- as.numeric(Op(ohl)); vo <- as.numeric(Vo(ohl))
pv <- pmax((log(hi / lo))^2 / (4 * log(2)), 1e-7); pv <- ifelse(is.na(pv), r^2, pv)                 # Parkinson daily variance (uses the day's high & low)
m5 <- as.numeric(runMean(pv, 5)); m21 <- as.numeric(runMean(pv, 21)); fwd5 <- c(m5[-(1:5)], rep(NA, 5))   # fwd5[t] = mean variance of days t+1..t+5
ew <- numeric(n); ew[1] <- 1e-4; for (t in 2:n) ew[t] <- 0.94 * ew[t - 1] + 0.06 * ifelse(is.na(r[t]), 0, r[t])^2
ret_ts <- xts(r[-1], dates[-1]); gfit <- ugarchfit(ugarchspec(variance.model = list(model = "gjrGARCH", garchOrder = c(1, 1)), mean.model = list(armaOrder = c(0, 0)), distribution.model = "sstd"),
                                                   data = ret_ts[index(ret_ts) < TEST_FROM & index(ret_ts) >= START_S11], solver = "hybrid")
cf <- coef(gfit); sf <- ugarchspec(variance.model = list(model = "gjrGARCH", garchOrder = c(1, 1)), mean.model = list(armaOrder = c(0, 0)), distribution.model = "sstd"); setfixed(sf) <- as.list(cf)
sg <- c(NA, as.numeric(sigma(ugarchfilter(sf, data = ret_ts)))); pers <- unname(cf["alpha1"] + cf["beta1"] + 0.5 * cf["gamma1"]); Vlr <- unname(cf["omega"]) / (1 - pers)
s2n <- c(sg[-1]^2, NA); f_garch <- Vlr + (s2n - Vlr) * mean(pers^(0:4))                               # GARCH: parameters fitted ONLY on pre-test data
vix <- lvl("VIX"); spy <- lvl("SPY"); tnx <- lvl("TNX")
D <- data.frame(Date = dates, d1 = log(pv), w = log(m5), m = log(m21), logvix = log((vix / 100)^2 / 252), y5 = log(fwd5), fwd5 = fwd5, m5 = m5, f_naive = m5, f_ewma = ew, f_garch = f_garch,
                ret_0 = r, ret_1 = lag(r, 1), sd5 = as.numeric(runSD(r, 5)), sd20 = as.numeric(runSD(r, 20)), rsi14 = as.numeric(RSI(adj, 14)), range = (hi - lo) / cl, vol_anom = log(vo / as.numeric(runMean(vo, 20))),
                vix_lvl = vix, vix_d1 = c(NA, diff(vix)), spy_r0 = c(NA, diff(log(spy))), tnx_d1 = c(NA, diff(tnx)))
INP_HAR <- c("d1", "w", "m"); INP_HARX <- c(INP_HAR, "logvix"); INP_ML <- c(INP_HARX, "ret_0", "ret_1", "sd5", "sd20", "rsi14", "range", "vol_anom", "vix_lvl", "vix_d1", "spy_r0", "tnx_d1")
D <- D[complete.cases(D[, INP_ML]) & !is.na(D$f_garch), ]; n0 <- sum(D$Date < TEST_FROM); N <- nrow(D); nt <- N - n0; td <- D$Date[(n0 + 1):N]
params <- list(objective = "reg:squarederror", eta = 0.05, max_depth = 4, subsample = 0.8, colsample_bytree = 0.8, lambda = 1, alpha = 0.1, nthread = 4)
run_lm <- function(inp) { o <- numeric(nt); m <- NULL; for (i in seq_len(nt)) { if (i == 1L || i %% 20 == 1L) { tr <- 1:(n0 + i - 5); tr <- tr[!is.na(D$y5[tr])]; m <- lm(reformulate(inp, "y5"), D[tr, ]) }; o[i] <- predict(m, D[n0 + i, , drop = FALSE]) }; o }
run_ml <- function(inp, seeds = c(42, 123, 456)) { Pm <- matrix(NA, nt, length(seeds)); for (si in seq_along(seeds)) { set.seed(seeds[si]); m <- NULL
    for (i in seq_len(nt)) { if (i == 1L || i %% 20 == 1L) { tr <- 1:(n0 + i - 5); tr <- tr[!is.na(D$y5[tr])]; m <- xgb.train(params, xgb.DMatrix(as.matrix(D[tr, inp]), label = D$y5[tr]), nrounds = 300, verbose = 0) }
      Pm[i, si] <- predict(m, xgb.DMatrix(as.matrix(D[n0 + i, inp, drop = FALSE]))) } }; rowMeans(Pm) }
sl <- (n0 + 1):N; yh <- list(`V0  naive (last 5 days)` = log(D$f_naive[sl]), `V1  EWMA (RiskMetrics 0.94)` = log(D$f_ewma[sl]), `V2  GARCH(1,1)-GJR` = log(D$f_garch[sl]),
                             `V3  HAR (vol lags 1/5/21 days)` = run_lm(INP_HAR), `V4  HAR-X (+ VIX)` = run_lm(INP_HARX)); cat("linear rungs done\n"); yh[["V5  ML (+ technical & market inputs)"]] <- run_ml(INP_ML); cat("ML done\n")
y5 <- D$y5[sl]; RV <- D$fwd5[sl]; m5t <- D$m5[sl]; ok <- !is.na(RV)
smear <- function(res) sapply(seq_along(res), function(i) { j <- (i - 5 - 249):(i - 5); j <- j[j >= 1]; if (i - 5 < 60) NA else mean(exp(res[j]), na.rm = TRUE) })
Fc <- lapply(names(yh), function(nm) { f <- exp(yh[[nm]]); if (grepl("V3|V4|V5", nm)) f <- f * smear(y5 - yh[[nm]]); f }); names(Fc) <- names(yh)
qlike <- function(f) RV / f - log(RV / f) - 1; k <- ok & !is.na(Fc[[4]]); idx <- which(k)
r2 <- function(p) 1 - sum((y5 - p)[idx]^2) / sum((y5 - mean(y5[idx]))^2)
med60 <- as.numeric(runMedian(D$m5, 60))[sl]; truth <- RV > m5t; no <- idx[seq(1, length(idx), by = 5)]
res <- do.call(rbind, lapply(names(Fc), function(nm) { hit <- (Fc[[nm]] > m5t)[no] == truth[no]; ci <- wil(sum(hit), length(no))
  data.frame(Rung = nm, QLIKE = round(mean(qlike(Fc[[nm]])[idx]), 4), R2_log = round(r2(yh[[nm]]), 3), VolUp_acc = round(mean(hit) * 100, 1), CI95 = sprintf("%.0f-%.0f", ci[1]*100, ci[2]*100)) }))
rule <- as.integer(m5t < med60)[no] == truth[no]; res <- rbind(res, data.frame(Rung = "Rule (no model): vol below its 60d median -> will rise", QLIKE = NA, R2_log = NA, VolUp_acc = round(mean(rule) * 100, 1), CI95 = sprintf("%.0f-%.0f", wil(sum(rule), length(no))[1]*100, wil(sum(rule), length(no))[2]*100)))
cat(sprintf("\n════ VOLATILITY, next 5 days; test %s -> %s (%d days; accuracy uses %d non-overlapping 5-day blocks; majority class %.1f%%) ════\n", td[1], td[length(td)], length(idx), length(no), max(mean(truth[no]), 1 - mean(truth[no])) * 100))
cat("(QLIKE: lower = better. R2_log: higher = better. VolUp_acc: 'will vol be higher over the next 5 days than the last 5?')\n"); print(res, row.names = FALSE)
yr <- format(td, "%Y"); cat("\nQLIKE by year (lower = better):\n"); print(round(sapply(names(Fc)[c(1, 3, 4, 5, 6)], function(nm) tapply(qlike(Fc[[nm]])[ok & !is.na(Fc[[4]])], yr[ok & !is.na(Fc[[4]])], mean)), 3))
saveRDS(list(res = res, Fc = Fc, td = td, RV = RV), file.path(RDIR, "results/03_volatility_ladder.rds"))
