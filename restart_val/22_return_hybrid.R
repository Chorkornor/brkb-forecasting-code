# 22_return_hybrid.R — Proposal gaps for hypotheses 5.1 and 5.3.
# PART 1 (5.1): next-day RETURN forecasts: zero, expanding mean, AR(5), ARIMA, XGBoost, Random Forest, MLP -> RMSE, MAE, MAPE (of next-day PRICE), OOS R2, direction metrics, Diebold-Mariano vs the expanding-mean forecast. Plus a Random Forest direction classifier.
#   MAPE note: MAPE of the return itself is undefined/explosive because returns are close to 0, so MAPE is reported for the implied next-day price (price_hat = price_t * exp(r_hat)).
# PART 2 (5.3): Hybrid = ML return signal (XGBoost sign) + volatility forecast (GJR-GARCH calibrated, or ML) vs return-only and vol-only: Sharpe, MaxDD, VaR(99%) coverage (Kupiec) on days with a position.
# Same rules as before: walk-forward from 2019-01-02, refit every 20 days, no tuning on test results; costs 5 bp per unit of turnover; long-only, no leverage.
SRC <- "restart_val/"
eval(parse(text = readLines(paste0(SRC, "02_direction_ladder.R"))[1:15]), envir = globalenv()); suppressMessages({library(ranger); library(nnet); library(forecast)})
rn <- F$r_next[(n0 + 1):nrow(F)]; NR <- nrow(F); blocks <- seq(1, nt, by = 20)
auc <- function(s, y) { n1 <- sum(y == 1); n2 <- sum(y == 0); (sum(rank(s)[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n2) }
pt_test <- function(y, pr) { n_ <- length(y); py <- mean(y); px <- mean(pr); if (px %in% c(0, 1)) return(NA); P <- mean(pr == y); Ps <- py * px + (1 - py) * (1 - px); vP <- Ps * (1 - Ps) / n_; vPs <- ((2 * py - 1)^2 * px * (1 - px)) / n_ + ((2 * px - 1)^2 * py * (1 - py)) / n_ + 4 * py * px * (1 - py) * (1 - px) / n_^2; 1 - pnorm((P - Ps) / sqrt(vP - vPs)) }
nw_dm <- function(d, lag = 0) { d <- d[!is.na(d)]; n_ <- length(d); mu <- mean(d); v <- mean((d - mu)^2); if (lag > 0) for (l in 1:lag) v <- v + 2 * (1 - l / (lag + 1)) * mean((d[(l + 1):n_] - mu) * (d[1:(n_ - l)] - mu)); z <- mu / sqrt(v / n_); c(d = mu, z = z, p_better = pnorm(z)) }
# ---------- return forecasts ----------
RH <- list(); RH[["No-change (r_hat = 0)"]] <- rep(0, nt)
RH[["Expanding mean"]] <- sapply(seq_len(nt), function(i) mean(F$r_next[1:(n0 + i - 1)]))
ar <- numeric(nt); for (i in blocks) { m <- lm(r_next ~ ret_0 + ret_1 + ret_2 + ret_3 + ret_4, data = F[1:(n0 + i - 1), ]); k <- i:min(i + 19, nt); ar[k] <- predict(m, F[n0 + k, ]) }; RH[["AR(5)"]] <- ar
# ARIMA: order chosen ONCE by AIC on pre-test returns; parameters re-estimated every 20 days; one-step forecasts via the Kalman filter with frozen parameters
s_all <- c(F$ret_0, F$r_next[NR]); ao <- auto.arima(F$ret_0[1:n0], d = 0, max.p = 5, max.q = 5, seasonal = FALSE, ic = "aic", stepwise = TRUE); ord <- arimaorder(ao); cat("ARIMA order chosen on pre-test data (p,d,q):", ord, "\n")
ari <- numeric(nt); for (i in blocks) { fit <- Arima(s_all[1:(n0 + i)], order = ord[1:3], include.mean = TRUE); k <- i:min(i + 19, nt); fl <- Arima(s_all[1:(n0 + max(k) + 1)], model = fit); ari[k] <- as.numeric(fitted(fl))[n0 + k + 1] }; RH[["ARIMA (AIC-chosen)"]] <- ari
params_r <- list(objective = "reg:squarederror", eta = 0.05, max_depth = 4, subsample = 0.8, colsample_bytree = 0.8, lambda = 1, alpha = 0.1, nthread = 4)
cat("XGB ...\n"); px <- matrix(NA, nt, 3); for (si in 1:3) { set.seed(c(42, 123, 456)[si]); for (i in blocks) { m <- xgb.train(params_r, xgb.DMatrix(as.matrix(F[1:(n0 + i - 1), MKT]), label = F$r_next[1:(n0 + i - 1)]), nrounds = 300, verbose = 0); k <- i:min(i + 19, nt); px[k, si] <- predict(m, xgb.DMatrix(as.matrix(F[n0 + k, MKT, drop = FALSE]))) } }; RH[["XGBoost"]] <- rowMeans(px)
cat("RF ...\n"); prr <- matrix(NA, nt, 3); pcl <- matrix(NA, nt, 3)
for (si in 1:3) for (i in blocks) { k <- i:min(i + 19, nt); tr <- 1:(n0 + i - 1); sd_ <- c(42, 123, 456)[si]
  m <- ranger(r_next ~ ., data = F[tr, c("r_next", MKT)], num.trees = 300, min.node.size = 5, seed = sd_, num.threads = 4); prr[k, si] <- predict(m, F[n0 + k, MKT, drop = FALSE])$predictions
  d <- F[tr, c("y", MKT)]; d$y <- factor(d$y, levels = c(0, 1)); mc <- ranger(y ~ ., data = d, probability = TRUE, num.trees = 300, min.node.size = 5, seed = sd_, num.threads = 4); pcl[k, si] <- predict(mc, F[n0 + k, MKT, drop = FALSE])$predictions[, "1"] }
RH[["Random Forest"]] <- rowMeans(prr); p_rfcls <- rowMeans(pcl)
fit_nn <- function(Xtr, ytr, seeds = 1:3) { mu <- colMeans(Xtr); sg_ <- apply(Xtr, 2, sd); sg_[sg_ == 0] <- 1; A <- scale(Xtr, mu, sg_); ym <- mean(ytr); ys <- sd(ytr); yy <- (ytr - ym) / ys
  list(mu = mu, sg = sg_, ym = ym, ys = ys, models = lapply(seeds, function(s) { set.seed(s); nnet(A, yy, size = 5, decay = 0.05, maxit = 300, linout = TRUE, entropy = FALSE, trace = FALSE, MaxNWts = 5000) })) }
pred_nn <- function(o, Xte) { B <- scale(Xte, o$mu, o$sg); rowMeans(sapply(o$models, function(m) as.numeric(predict(m, B)))) * o$ys + o$ym }
cat("MLP ...\n"); pnn <- numeric(nt); for (i in blocks) { o <- fit_nn(as.matrix(F[1:(n0 + i - 1), MKT]), F$r_next[1:(n0 + i - 1)]); k <- i:min(i + 19, nt); pnn[k] <- pred_nn(o, as.matrix(F[n0 + k, MKT, drop = FALSE])) }; RH[["MLP neural net"]] <- pnn
rmean <- RH[["Expanding mean"]]
row_r <- function(nm, rh) { e <- rn - rh; const <- length(unique(round(rh, 12))) == 1; up <- as.integer(rh > 0); dirok <- nm != "No-change (r_hat = 0)"
  tpr <- if (dirok) mean(up[yt == 1] == 1) else NA; tnr <- if (dirok) mean(up[yt == 0] == 0) else NA
  data.frame(Model = nm, RMSE_pct = round(sqrt(mean(e^2)) * 100, 4), MAE_pct = round(mean(abs(e)) * 100, 4), MAPE_price_pct = round(mean(abs(exp(rh - rn) - 1)) * 100, 4), R2_oos_vs_mean_pct = round((1 - sum(e^2) / sum((rn - rmean)^2)) * 100, 3),
    DirAcc = if (dirok) round(mean(up == yt) * 100, 2) else NA, BalAcc = if (dirok) round((tpr + tnr) / 2 * 100, 2) else NA, PT_p = if (dirok) round(pt_test(yt, up), 3) else NA, IC = if (const) NA else round(cor(rh, rn, method = "spearman"), 3), AUC = if (const) NA else round(auc(rh, yt), 3)) }
t51 <- do.call(rbind, lapply(names(RH), function(nm) row_r(nm, RH[[nm]]))); cat(sprintf("\n════ 5.1  NEXT-DAY RETURN FORECASTS, %s -> %s (%d days) ════\n", td[1], td[nt], nt)); print(t51, row.names = FALSE)
dm_r <- do.call(rbind, lapply(setdiff(names(RH), "Expanding mean"), function(nm) { o <- nw_dm((rn - RH[[nm]])^2 - (rn - rmean)^2); data.frame(Model = nm, vs = "Expanding mean", d_sqerr_x1e4 = round(o["d"] * 1e4, 4), z = round(o["z"], 2), p_model_better = round(o["p_better"], 3)) }))
for (pr in list(c("XGBoost", "ARIMA (AIC-chosen)"), c("Random Forest", "ARIMA (AIC-chosen)"), c("Random Forest", "XGBoost"), c("MLP neural net", "ARIMA (AIC-chosen)"))) { o <- nw_dm((rn - RH[[pr[1]]])^2 - (rn - RH[[pr[2]]])^2); dm_r <- rbind(dm_r, data.frame(Model = pr[1], vs = pr[2], d_sqerr_x1e4 = round(o["d"] * 1e4, 4), z = round(o["z"], 2), p_model_better = round(o["p_better"], 3))) }
cat("\nDiebold-Mariano on squared error (negative d = Model better); one-sided p for 'Model better':\n"); print(dm_r, row.names = FALSE)
cls <- data.frame(Model = "Random Forest classifier (R4 inputs)", DirAcc = round(mean((p_rfcls > .5) == yt) * 100, 2), BalAcc = round((mean(p_rfcls[yt == 1] > .5) + mean(p_rfcls[yt == 0] <= .5)) / 2 * 100, 2), PT_p = round(pt_test(yt, as.integer(p_rfcls > .5)), 3), AUC = round(auc(p_rfcls, yt), 3)); cat("\nRF direction classifier (always-UP = ", round(mean(yt) * 100, 2), "):\n"); print(cls, row.names = FALSE)
# ---------- PART 2: hybrid ----------
R21 <- readRDS(paste0(SRC, "results/21_vol_gaps.rds")); rr <- r; nn <- n; nxt <- c(rr[-1], NA)
sig_from <- function(f) { s <- rep(NA_real_, nn); s[match(R21$td, dates)] <- sqrt(f); s }; SIGML <- sig_from(R21$Fc[["XGBoost"]]); SIGGJR <- sig_from(R21$Fc[["GJR-GARCH (calibrated)"]])
fhs <- function(sig, a) { v <- rep(NA_real_, nn); z <- rr[-1] / sig[-nn]; zz <- c(NA, z)
  for (t in 2:(nn - 1)) { if (is.na(sig[t])) next; idx <- max(2, t - 499):t; zs <- zz[idx]; zs <- zs[!is.na(zs)]; if (length(zs) < 120) next; q <- quantile(zs, 1 - a, names = FALSE); v[t] <- -q * sig[t] }; v }
vh <- rep(NA_real_, nn); for (t in 253:(nn - 1)) vh[t] <- -quantile(rr[(t - 251):t], 0.01, names = FALSE)
VAR <- list(HS252 = vh, FHS_ML = fhs(SIGML, 0.99), FHS_GJR = fhs(SIGGJR, 0.99))
rh_d <- rep(NA_real_, nn); rh_d[match(F$Date[(n0 + 1):NR], dates)] <- RH[["XGBoost"]]; sg_ret <- as.integer(rh_d > 0)
tv <- 0.12 / sqrt(252); wv <- function(sig) pmin(1, tv / sig)
STR <- list(`Buy & hold` = list(w = rep(1, nn), var = "HS252"), `Return-only (XGBoost sign, long/flat)` = list(w = sg_ret, var = "HS252"), `Vol-only (GJR-GARCH calibrated)` = list(w = wv(SIGGJR), var = "FHS_GJR"), `Vol-only (ML/XGBoost vol)` = list(w = wv(SIGML), var = "FHS_ML"),
            `Hybrid: XGBoost sign x GJR-GARCH vol` = list(w = sg_ret * wv(SIGGJR), var = "FHS_GJR"), `Hybrid: XGBoost sign x ML vol` = list(w = sg_ret * wv(SIGML), var = "FHS_ML"))
common <- !is.na(nxt) & !is.na(rh_d) & !is.na(SIGML) & !is.na(SIGGJR) & !is.na(VAR$HS252) & !is.na(VAR$FHS_ML) & !is.na(VAR$FHS_GJR); ix <- which(common); cat(sprintf("\nHybrid evaluation window: %s -> %s (%d days)\n", dates[ix[1]], dates[ix[length(ix)]], length(ix)))
kupiec <- function(x, nn_, p) { ll0 <- (nn_ - x) * log(1 - p) + x * log(p); ph <- x / nn_; ll1 <- if (x == 0 || x == nn_) 0 else (nn_ - x) * log(1 - ph) + x * log(ph); 1 - pchisq(-2 * (ll0 - ll1), 1) }
rs <- exp(nxt) - 1; maxdd <- function(x) { cum <- cumsum(x); min(cum - cummax(cum)) }
evalstr <- function(cash) { out <- list(); pn <- list(); for (nm in names(STR)) { w <- STR[[nm]]$w[ix]; w[is.na(w)] <- 0; x <- rs[ix]; tn <- c(abs(w[1] - 1), abs(diff(w))); pnl <- w * x + (1 - w) * cash / 252 - tn * 5e-4; pn[[nm]] <- pnl
    a <- mean(pnl) * 252; v <- sd(pnl) * sqrt(252); vr <- VAR[[STR[[nm]]$var]][ix]; pos <- w > 0; vio <- sum(x[pos] < -vr[pos]); np <- sum(pos)
    out[[nm]] <- data.frame(Strategy = nm, AnnRet_pct = round(a * 100, 2), AnnVol_pct = round(v * 100, 2), Sharpe = round((a - cash) / v, 3), MaxDD_pct = round(maxdd(pnl) * 100, 2), AvgTurnover_pct = round(mean(tn) * 100, 2), DaysInvested_pct = round(mean(pos) * 100, 1), VaR99_exceed = vio, Days_with_position = np, Exceed_rate_pct = round(vio / np * 100, 2), Kupiec_p = round(kupiec(vio, np, 0.01), 3)) }
  list(tab = do.call(rbind, out), pnl = pn) }
H0 <- evalstr(0); H4 <- evalstr(0.04); rownames(H0$tab) <- NULL; rownames(H4$tab) <- NULL
cat("\n════ 5.3 HYBRID vs SINGLE-COMPONENT strategies, cash earns 0% ════\n"); print(H0$tab, row.names = FALSE); cat("\n════ same, cash earns 4% p.a. (Sharpe = (ret - 4%) / vol) ════\n"); print(H4$tab, row.names = FALSE)
set.seed(11); B <- 2000; blk <- 20; nx <- length(ix); sh <- function(p, cash) (mean(p) * 252 - cash) / (sd(p) * sqrt(252))
bt <- function(nmA, nmB, cash) { P <- evalstr(cash)$pnl; d <- numeric(B); for (b in seq_len(B)) { st <- sample(seq_len(nx - blk + 1), ceiling(nx / blk), replace = TRUE); ii <- unlist(lapply(st, function(s) s:(s + blk - 1)))[1:nx]; d[b] <- sh(P[[nmA]][ii], cash) - sh(P[[nmB]][ii], cash) }
  c(obs = sh(P[[nmA]], cash) - sh(P[[nmB]], cash), lo = unname(quantile(d, .025)), hi = unname(quantile(d, .975))) }
cmp <- list(c("Hybrid: XGBoost sign x ML vol", "Vol-only (ML/XGBoost vol)"), c("Hybrid: XGBoost sign x GJR-GARCH vol", "Vol-only (GJR-GARCH calibrated)"), c("Hybrid: XGBoost sign x ML vol", "Return-only (XGBoost sign, long/flat)"), c("Vol-only (ML/XGBoost vol)", "Buy & hold"), c("Return-only (XGBoost sign, long/flat)", "Buy & hold"))
bres <- do.call(rbind, lapply(cmp, function(p) { o <- bt(p[1], p[2], 0); data.frame(A = p[1], B = p[2], dSharpe = round(o["obs"], 3), CI95 = sprintf("[%+.3f, %+.3f]", o["lo"], o["hi"])) })); cat("\nPaired block-bootstrap (20-day blocks) Sharpe differences, cash 0%:\n"); print(bres, row.names = FALSE)
saveRDS(list(t51 = t51, dm_r = dm_r, cls = cls, H0 = H0$tab, H4 = H4$tab, bres = bres, RH = RH, p_rfcls = p_rfcls, td = td, rn = rn, ord = ord), paste0(SRC, "results/22_return_hybrid.rds")); cat("\nDone.\n")
