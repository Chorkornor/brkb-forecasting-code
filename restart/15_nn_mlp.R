# 15_nn_mlp.R — Neural network (MLP, 1 hidden layer, R package nnet; no downloads) in the same walk-forward rules as the XGBoost/AR ladders.
# Pre-specified: size = 5 hidden units, weight decay 0.05, 300 iterations, inputs standardised with TRAINING-window mean/sd, refit every 20 days, 3 random starts averaged, no tuning on test results.
# (a) next-day direction with the R4 inputs (returns, indicators, VIX/SPY/10y)   (b) next-5-day log variance with the same inputs as the ML rung of the volatility ladder; compared with saved XGB / HAR-X results.
source("restart/common.R"); suppressMessages(library(nnet))
lag <- function(x, k) c(rep(NA, k), x[seq_len(length(x) - k)]); hi <- as.numeric(Hi(ohl)); lo <- as.numeric(Lo(ohl)); cl <- as.numeric(Cl(ohl)); op <- as.numeric(Op(ohl)); vo <- as.numeric(Vo(ohl))
vix <- lvl("VIX"); spy <- lvl("SPY"); tnx <- lvl("TNX")
# ---------- (a) direction ----------
F <- data.frame(Date = dates, ret_0 = r, ret_1 = lag(r, 1), ret_2 = lag(r, 2), ret_3 = lag(r, 3), ret_4 = lag(r, 4), y = as.integer(c(r[-1], NA) > 0), r_next = c(r[-1], NA), mean5 = as.numeric(runMean(r, 5)), mean20 = as.numeric(runMean(r, 20)), sd5 = as.numeric(runSD(r, 5)), sd20 = as.numeric(runSD(r, 20)),
  rsi14 = as.numeric(RSI(adj, 14)), macd_sig = as.numeric(MACD(adj, 12, 26, 9)[, "signal"]), range = (hi - lo) / cl, vol_anom = log(vo / as.numeric(runMean(vo, 20))), gap = op / lag(cl, 1) - 1, vix_lvl = vix, vix_d1 = c(NA, diff(vix)), spy_r0 = c(NA, diff(log(spy))), tnx_d1 = c(NA, diff(tnx)))
bb <- BBands(adj, 20); F$bb_pct <- (adj - bb[, "dn"]) / (bb[, "up"] - bb[, "dn"])
MKT <- c(paste0("ret_", 0:4), "mean5", "mean20", "sd5", "sd20", "rsi14", "macd_sig", "bb_pct", "range", "vol_anom", "gap", "vix_lvl", "vix_d1", "spy_r0", "tnx_d1")
F <- F[complete.cases(F[, MKT]) & !is.na(F$y), ]; n0 <- sum(F$Date < TEST_FROM); nt <- nrow(F) - n0; td <- F$Date[(n0 + 1):nrow(F)]; yt <- F$y[(n0 + 1):nrow(F)]
fit_nn <- function(Xtr, ytr, reg, seeds = 1:3) { mu <- colMeans(Xtr); sg <- apply(Xtr, 2, sd); sg[sg == 0] <- 1; A <- scale(Xtr, mu, sg); ym <- if (reg) mean(ytr) else 0; ys <- if (reg) sd(ytr) else 1; yy <- (ytr - ym) / ys
  list(mu = mu, sg = sg, ym = ym, ys = ys, reg = reg, models = lapply(seeds, function(sd_) { set.seed(sd_); nnet(A, yy, size = 5, decay = 0.05, maxit = 300, linout = reg, entropy = !reg, trace = FALSE, MaxNWts = 5000) })) }
pred_nn <- function(o, Xte) { B <- scale(Xte, o$mu, o$sg); p <- rowMeans(sapply(o$models, function(m) as.numeric(predict(m, B)))); p * o$ys + o$ym }
cat("(a) direction MLP ...\n"); pdir <- numeric(nt)
for (i in seq(1, nt, by = 20)) { tr <- 1:(n0 + i - 1); o <- fit_nn(as.matrix(F[tr, MKT]), F$y[tr], FALSE); k <- i:min(i + 19, nt); pdir[k] <- pred_nn(o, as.matrix(F[n0 + k, MKT, drop = FALSE])) }
x2 <- readRDS(file.path(RDIR, "results/02_direction_ladder.rds")); xgb_sc <- x2$scores[[grep("^R4", names(x2$scores))]]; ctrl_sc <- x2$scores[[grep("^CTRL", names(x2$scores))]]; td2 <- as.Date(x2$td); mm <- match(td, td2)
pt_test <- function(y, pr) { n <- length(y); py <- mean(y); px <- mean(pr); if (px %in% c(0, 1)) return(NA); P <- mean(pr == y); Ps <- py * px + (1 - py) * (1 - px); vP <- Ps * (1 - Ps) / n; vPs <- ((2 * py - 1)^2 * px * (1 - px)) / n + ((2 * px - 1)^2 * py * (1 - py)) / n + 4 * py * px * (1 - py) * (1 - px) / n^2; 1 - pnorm((P - Ps) / sqrt(vP - vPs)) }
auc <- function(s, y) { n1 <- sum(y == 1); n2 <- sum(y == 0); (sum(rank(s)[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n2) }
rn <- F$r_next[(n0 + 1):nrow(F)]; mrow <- function(nm, sc) { pr <- as.integer(sc > 0); tpr <- mean(pr[yt == 1] == 1); tnr <- mean(pr[yt == 0] == 0); data.frame(Model = nm, DirAcc = round(mean(pr == yt) * 100, 2), BalancedAcc = round((tpr + tnr) / 2 * 100, 2), PT_p = round(pt_test(yt, pr), 3), IC = round(cor(sc, rn, method = "spearman"), 3), AUC = round(auc(sc, yt), 3)) }
dres <- rbind(data.frame(Model = "always UP", DirAcc = round(mean(yt) * 100, 2), BalancedAcc = 50, PT_p = NA, IC = NA, AUC = NA), mrow("XGBoost (R4 inputs, saved)", xgb_sc[mm]), mrow("MLP neural net (R4 inputs)", pdir - 0.5), mrow("XGB control: shuffled labels", ctrl_sc[mm]))
cat(sprintf("\n════ (a) NEXT-DAY DIRECTION, %s -> %s (%d days) ════\n", td[1], td[nt], nt)); print(dres, row.names = FALSE)
# ---------- (b) volatility ----------
pv <- pmax((log(hi / lo))^2 / (4 * log(2)), 1e-7); pv <- ifelse(is.na(pv), r^2, pv); m5 <- as.numeric(runMean(pv, 5)); m21 <- as.numeric(runMean(pv, 21)); fwd5 <- c(m5[-(1:5)], rep(NA, 5))
D <- data.frame(Date = dates, d1 = log(pv), w = log(m5), m = log(m21), logvix = log((vix / 100)^2 / 252), y5 = log(fwd5), fwd5 = fwd5, ret_0 = r, ret_1 = lag(r, 1), sd5 = as.numeric(runSD(r, 5)), sd20 = as.numeric(runSD(r, 20)), rsi14 = as.numeric(RSI(adj, 14)), range = (hi - lo) / cl, vol_anom = log(vo / as.numeric(runMean(vo, 20))), vix_lvl = vix, vix_d1 = c(NA, diff(vix)), spy_r0 = c(NA, diff(log(spy))), tnx_d1 = c(NA, diff(tnx)))
INP <- c("d1", "w", "m", "logvix", "ret_0", "ret_1", "sd5", "sd20", "rsi14", "range", "vol_anom", "vix_lvl", "vix_d1", "spy_r0", "tnx_d1"); D <- D[complete.cases(D[, INP]), ]; m0 <- sum(D$Date < TEST_FROM); M <- nrow(D); mt <- M - m0; tdv <- D$Date[(m0 + 1):M]
cat("(b) volatility MLP ...\n"); yv <- numeric(mt)
for (i in seq(1, mt, by = 20)) { tr <- 1:(m0 + i - 5); tr <- tr[!is.na(D$y5[tr])]; o <- fit_nn(as.matrix(D[tr, INP]), D$y5[tr], TRUE); k <- i:min(i + 19, mt); yv[k] <- pred_nn(o, as.matrix(D[m0 + k, INP, drop = FALSE])) }
y5 <- D$y5[(m0 + 1):M]; smear <- function(res) sapply(seq_along(res), function(i) { j <- (i - 5 - 249):(i - 5); j <- j[j >= 1]; if (i - 5 < 60) NA else mean(exp(res[j]), na.rm = TRUE) }); Fnn <- exp(yv) * smear(y5 - yv)
v3 <- readRDS(file.path(RDIR, "results/03_volatility_ladder.rds")); d3 <- as.Date(v3$td); jj <- match(d3, tdv); RV <- v3$RV; fx <- v3$Fc[["V4  HAR-X (+ VIX)"]]; fm <- v3$Fc[["V5  ML (+ technical & market inputs)"]]; fn <- Fnn[jj]
ok <- !is.na(RV) & !is.na(fx) & !is.na(fm) & !is.na(fn); ql <- function(f) RV / f - log(RV / f) - 1
nw_dm <- function(d, lag = 4) { d <- d[!is.na(d)]; n <- length(d); mu <- mean(d); v <- mean((d - mu)^2); for (l in 1:lag) v <- v + 2 * (1 - l / (lag + 1)) * mean((d[(l + 1):n] - mu) * (d[1:(n - l)] - mu)); z <- mu / sqrt(v / n); c(z = z, p = pnorm(z)) }
vres <- data.frame(Model = c("HAR-X (saved)", "XGBoost (saved)", "MLP neural net"), QLIKE = round(c(mean(ql(fx)[ok]), mean(ql(fm)[ok]), mean(ql(fn)[ok])), 4))
cat(sprintf("\n════ (b) NEXT-5-DAY VOLATILITY, %d days ════\n", sum(ok))); print(vres, row.names = FALSE)
for (pair in list(list("MLP", "HAR-X", fn, fx), list("MLP", "XGBoost", fn, fm))) { d <- (ql(pair[[3]]) - ql(pair[[4]]))[ok]; r_ <- nw_dm(d); cat(sprintf("DM: %s minus %s: dQLIKE %+.4f, z %+.2f, one-sided p(%s better) = %.3f\n", pair[[1]], pair[[2]], mean(d), r_[1], pair[[1]], r_[2])) }
cat("\nDone.\n")
