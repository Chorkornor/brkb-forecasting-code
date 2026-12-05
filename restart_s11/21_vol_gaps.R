# 21_vol_gaps.R — closes Proposal gaps for the VOLATILITY part: (i) EGARCH, (ii) Random Forest, (iii) MLP in the same ladder, (iv) fairness check: GARCH/EWMA/EGARCH with a SCALE calibration like HAR/ML get,
# (v) Diebold-Mariano tests XGBoost vs HAR-X etc., (vi) QLIKE in high-vol vs calm regimes and in stress windows.
# Same rules as 03_volatility_ladder.R: walk-forward from 2019-01-02, refit every 20 days, purge 5 days, parameters of GARCH-type models fitted ONLY on pre-test data; no tuning on test results.
# Why (iv): EWMA/GJR forecast the variance of close-to-close returns, but the target is the Parkinson (high-low) variance, which has a different average level; QLIKE punishes level bias heavily.
#   The calibrated version multiplies the forecast by the mean of (realised/forecast) over the last 250 days whose 5-day outcome is already known (the same information the HAR/ML 'smearing' step uses).
SRC <- "restart_s11/"
eval(parse(text = readLines(paste0(SRC, "03_volatility_ladder.R"))[1:20]), envir = globalenv()); suppressMessages({library(ranger); library(nnet)})
sl <- (n0 + 1):N; v3 <- readRDS(paste0(SRC, "results/03_volatility_ladder.rds")); stopifnot(length(v3$RV) == nt, all(abs(v3$RV - D$fwd5[sl]) < 1e-12 | is.na(v3$RV)))
RV <- D$fwd5[sl]; y5 <- D$y5[sl]
# ---- EGARCH(1,1)-sstd, parameters from pre-test data only; 5-step expected variance via the log-variance recursion ----
espec <- ugarchspec(variance.model = list(model = "eGARCH", garchOrder = c(1, 1)), mean.model = list(armaOrder = c(0, 0)), distribution.model = "sstd")
efit <- ugarchfit(espec, data = ret_ts[index(ret_ts) < TEST_FROM & index(ret_ts) >= START_S11], solver = "hybrid"); ecf <- coef(efit); sfe <- espec; setfixed(sfe) <- as.list(ecf)
sge <- c(NA, as.numeric(sigma(ugarchfilter(sfe, data = ret_ts)))); L <- log(c(sge[-1]^2, NA)); fe <- exp(L); Lh <- L
for (h in 2:5) { Lh <- unname(ecf["omega"]) + unname(ecf["beta1"]) * Lh; fe <- fe + exp(Lh) }; fe_all <- fe / 5; D$f_egarch <- fe_all[match(D$Date, dates)]
cat("EGARCH parameters (pre-test fit):\n"); print(round(ecf, 4))
# ---- scale calibration (uses only outcomes known >= 5 days before the forecast date) ----
calib <- function(fraw, win = 250) { ratio <- D$fwd5 / fraw; out <- rep(NA_real_, N)
  for (t in (n0 + 1):N) { j <- max(1, t - 5 - win + 1):(t - 5); rj <- ratio[j]; rj <- rj[is.finite(rj)]; if (length(rj) >= 60) out[t] <- fraw[t] * mean(rj) }; out[sl] }
# ---- Random Forest and MLP for log 5-day variance (same inputs as the ML rung) ----
smear <- function(res) sapply(seq_along(res), function(i) { j <- (i - 5 - 249):(i - 5); j <- j[j >= 1]; if (i - 5 < 60) NA else mean(exp(res[j]), na.rm = TRUE) })
cat("RF ...\n"); prf <- matrix(NA, nt, 3)
for (si in 1:3) for (i in seq(1, nt, by = 20)) { tr <- 1:(n0 + i - 5); tr <- tr[!is.na(D$y5[tr])]; m <- ranger(y5 ~ ., data = D[tr, c("y5", INP_ML)], num.trees = 300, min.node.size = 5, seed = c(42, 123, 456)[si], num.threads = 4)
  k <- i:min(i + 19, nt); prf[k, si] <- predict(m, D[n0 + k, INP_ML, drop = FALSE])$predictions }
yh_rf <- rowMeans(prf)
fit_nn <- function(Xtr, ytr, seeds = 1:3) { mu <- colMeans(Xtr); sg_ <- apply(Xtr, 2, sd); sg_[sg_ == 0] <- 1; A <- scale(Xtr, mu, sg_); ym <- mean(ytr); ys <- sd(ytr); yy <- (ytr - ym) / ys
  list(mu = mu, sg = sg_, ym = ym, ys = ys, models = lapply(seeds, function(s) { set.seed(s); nnet(A, yy, size = 5, decay = 0.05, maxit = 300, linout = TRUE, entropy = FALSE, trace = FALSE, MaxNWts = 5000) })) }
pred_nn <- function(o, Xte) { B <- scale(Xte, o$mu, o$sg); rowMeans(sapply(o$models, function(m) as.numeric(predict(m, B)))) * o$ys + o$ym }
cat("MLP ...\n"); yh_nn <- numeric(nt)
for (i in seq(1, nt, by = 20)) { tr <- 1:(n0 + i - 5); tr <- tr[!is.na(D$y5[tr])]; o <- fit_nn(as.matrix(D[tr, INP_ML]), D$y5[tr]); k <- i:min(i + 19, nt); yh_nn[k] <- pred_nn(o, as.matrix(D[n0 + k, INP_ML, drop = FALSE])) }
# ---- assemble forecasts (variance units) ----
Fc <- list(`Naive (last 5 days)` = v3$Fc[[1]], `EWMA 0.94 (raw)` = v3$Fc[[2]], `GJR-GARCH (raw)` = v3$Fc[[3]], `EGARCH (raw)` = D$f_egarch[sl],
  `EWMA 0.94 (calibrated)` = calib(D$f_ewma), `GJR-GARCH (calibrated)` = calib(D$f_garch), `EGARCH (calibrated)` = calib(D$f_egarch),
  `HAR` = v3$Fc[[4]], `HAR-X (+VIX)` = v3$Fc[[5]], `XGBoost` = v3$Fc[[6]], `Random Forest` = exp(yh_rf) * smear(y5 - yh_rf), `MLP neural net` = exp(yh_nn) * smear(y5 - yh_nn))
ok <- !is.na(RV); for (f in Fc) ok <- ok & is.finite(f) & f > 0; ql <- function(f) RV / f - log(RV / f) - 1; idx <- which(ok)
tab <- data.frame(Model = names(Fc), QLIKE = sapply(Fc, function(f) round(mean(ql(f)[idx]), 4)), row.names = NULL); tab$Improve_vs_naive_pct <- round((1 - tab$QLIKE / tab$QLIKE[1]) * 100, 1)
tab$Mean_bias <- sapply(Fc, function(f) round(mean(f[idx]) / mean(RV[idx]), 3))   # mean forecast / mean realised (1 = unbiased level)
cat(sprintf("\n════ NEXT-5-DAY VOLATILITY, QLIKE (lower = better); %d days, %s -> %s ════\n", length(idx), td[idx[1]], td[idx[length(idx)]])); print(tab, row.names = FALSE)
nw_dm <- function(d, lag = 4) { d <- d[!is.na(d)]; n_ <- length(d); mu <- mean(d); v <- mean((d - mu)^2); for (l in 1:lag) v <- v + 2 * (1 - l / (lag + 1)) * mean((d[(l + 1):n_] - mu) * (d[1:(n_ - l)] - mu)); z <- mu / sqrt(v / n_); c(d = mu, z = z, p_better = pnorm(z), p_two = 2 * pnorm(-abs(z))) }
pairs <- list(c("XGBoost", "HAR-X (+VIX)"), c("Random Forest", "HAR-X (+VIX)"), c("MLP neural net", "HAR-X (+VIX)"), c("Random Forest", "XGBoost"), c("MLP neural net", "XGBoost"), c("HAR-X (+VIX)", "HAR"),
              c("EGARCH (calibrated)", "GJR-GARCH (calibrated)"), c("EGARCH (calibrated)", "HAR-X (+VIX)"), c("GJR-GARCH (calibrated)", "HAR-X (+VIX)"), c("HAR-X (+VIX)", "Naive (last 5 days)"), c("GJR-GARCH (calibrated)", "Naive (last 5 days)"), c("EGARCH (calibrated)", "Naive (last 5 days)"))
dm <- do.call(rbind, lapply(pairs, function(p) { o <- nw_dm((ql(Fc[[p[1]]]) - ql(Fc[[p[2]]]))[idx]); data.frame(A = p[1], B = p[2], dQLIKE = round(o["d"], 4), z = round(o["z"], 2), p_A_better = round(o["p_better"], 3), p_two_sided = round(o["p_two"], 3)) }))
cat("\nDiebold-Mariano (Newey-West lag 4): dQLIKE = A minus B (negative = A better); one-sided p for 'A better':\n"); print(dm, row.names = FALSE)
# ---- regimes and stress windows ----
wlog <- D$w; med252 <- as.numeric(runMedian(wlog, 252)); reg <- ifelse(wlog[sl] > med252[sl], "high-vol regime", "calm regime"); dtt <- td
show <- c("Naive (last 5 days)", "EWMA 0.94 (calibrated)", "GJR-GARCH (calibrated)", "EGARCH (calibrated)", "HAR-X (+VIX)", "XGBoost", "Random Forest", "MLP neural net")
grp <- function(mask, lab) { m <- idx[mask[idx]]; data.frame(Period = lab, Days = length(m), t(sapply(show, function(nm) round(mean(ql(Fc[[nm]])[m]), 4)))) }
rg <- rbind(grp(reg == "high-vol regime", "High-vol regime (current 5d var above its 252d median)"), grp(reg == "calm regime", "Calm regime"),
            grp(dtt >= as.Date("2020-02-15") & dtt <= as.Date("2020-06-30"), "COVID crash 2020-02-15..06-30"), grp(dtt >= as.Date("2022-01-01") & dtt <= as.Date("2022-12-31"), "2022 bear market"))
colnames(rg)[3:ncol(rg)] <- show; cat("\nQLIKE by market state:\n"); print(rg, row.names = FALSE, right = FALSE)
yr <- format(td, "%Y"); byyr <- sapply(show, function(nm) tapply(ql(Fc[[nm]])[idx], yr[idx], mean)); cat("\nQLIKE by year:\n"); print(round(byyr, 3))
saveRDS(list(tab = tab, dm = dm, rg = rg, byyr = byyr, Fc = Fc, td = td, RV = RV, idx = idx, ecf = ecf), paste0(SRC, "results/21_vol_gaps.rds")); cat("\nDone.\n")
