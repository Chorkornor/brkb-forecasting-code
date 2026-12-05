# 05_portfolio_rough.R — ROUGH first pass of the three Portfolio Optimization objectives on the clean "restart" signals
# Fixed in advance: cost 5 bp one-way, long-only (<=100% per sleeve), max 40% per asset in MVO, rf 4% only inside Sharpe,
#   main windows: W1 = 2024-05-23..2026-05-29 (advisor's 2-year / 504 days) ; W2 = 2019-01-02..2026-10-01 (robustness).
suppressMessages({library(xts); library(quadprog); library(TTR)})
RDIR <- "restart"; R7 <- readRDS(file.path(RDIR, "data/returns7.rds")); Rm <- coredata(R7); rd <- as.Date(index(R7)); N <- nrow(Rm); K <- ncol(Rm); tick <- colnames(Rm)
RF <- 0.04; COST <- 5e-4; MAXW <- 0.40; LB <- 756; REB <- 21
WIN <- list(W1 = as.Date(c("2024-05-23", "2026-05-29")), W2 = as.Date(c("2019-01-02", "2026-10-01")))
ev <- function(x, label) { x <- x[!is.na(x)]; a <- mean(x) * 252; v <- sd(x) * sqrt(252); cum <- cumsum(x)
  data.frame(Strategy = label, AnnRet = round(a * 100, 2), Vol = round(v * 100, 2), Sharpe = round((a - RF) / v, 3), MaxDD = round(min(cum - cummax(cum)) * 100, 2)) }
inwin <- function(d, w) d >= WIN[[w]][1] & d <= WIN[[w]][2]
# ── OBJECTIVE 1: Strategic MVO with different covariance estimates, monthly rebalance ─────────────────────────────
solve_mv <- function(Sig, mu = NULL, gamma = 0) { k <- ncol(Sig); Sig <- Sig + diag(1e-9, k)
  solve.QP(2 * Sig, if (is.null(mu)) rep(0, k) else gamma * mu, cbind(rep(1, k), diag(k), -diag(k)), c(1, rep(0, k), rep(-MAXW, k)), meq = 1)$solution }
tangency <- function(mu, Sig) { best <- NULL; bs <- -Inf; for (g in exp(seq(log(1e-3), log(1e3), length.out = 40))) { w <- tryCatch(solve_mv(Sig, mu - RF / 252, g), error = function(e) NULL); if (is.null(w)) next
    s <- (sum(w * mu) - RF / 252) / sqrt(max(t(w) %*% Sig %*% w, 1e-14)); if (s > bs) { bs <- s; best <- w } }; best }
lam <- 0.94; ewc <- array(NA, c(N, K, K)); S <- cov(Rm[1:60, ]); for (t in 61:N) { S <- lam * S + (1 - lam) * (Rm[t, ] %o% Rm[t, ]); ewc[t, , ] <- S }
v2 <- Rm^2; m5 <- apply(v2, 2, function(z) as.numeric(runMean(z, 5))); m21 <- apply(v2, 2, function(z) as.numeric(runMean(z, 21))); fl <- function(z) log(pmax(z, 1e-8))
fwd5 <- rbind(m5[-(1:5), ], matrix(NA, 5, K))
har_sd <- function(t) sapply(1:K, function(a) { D <- data.frame(d1 = fl(v2[, a]), w = fl(m5[, a]), m = fl(m21[, a]), y = fl(fwd5[, a])); tr <- 30:(t - 5); tr <- tr[!is.na(D$y[tr]) & !is.na(D$m[tr])]
  fit <- lm(y ~ d1 + w + m, D[tr, ]); sqrt(exp(predict(fit, D[t, ])) * mean(exp(residuals(fit)))) })
first <- max(LB + 1, which(rd >= as.Date("2017-12-01"))[1]); reb <- seq(first, N - 1, by = REB); cat(sprintf("Objective 1: %d monthly rebalances from %s\n", length(reb), rd[first]))
meths <- c("EqualWeight", "MinVar | sample cov (3y)", "Tangency | sample (3y)", "MinVar | EWMA cov", "MinVar | HAR vols x corr(1y)", "InvVol | EWMA")
Wts <- array(NA, c(length(reb), length(meths), K), dimnames = list(NULL, meths, tick))
for (j in seq_along(reb)) { t <- reb[j]; Ssamp <- cov(Rm[(t - LB + 1):t, ]); Se <- ewc[t, , ]; Cr <- cor(Rm[(t - 251):t, ]); Dh <- diag(har_sd(t)); Sh <- Dh %*% Cr %*% Dh
  Wts[j, 1, ] <- rep(1 / K, K); Wts[j, 2, ] <- solve_mv(Ssamp); Wts[j, 3, ] <- tangency(colMeans(Rm[(t - LB + 1):t, ]), Ssamp); Wts[j, 4, ] <- solve_mv(Se); Wts[j, 5, ] <- solve_mv(Sh)
  iv <- 1 / sqrt(diag(Se)); Wts[j, 6, ] <- pmin(iv / sum(iv), MAXW); Wts[j, 6, ] <- Wts[j, 6, ] / sum(Wts[j, 6, ]) }
pr <- matrix(NA, N, length(meths), dimnames = list(NULL, meths)); turn <- matrix(NA, length(reb), length(meths))
for (m in seq_along(meths)) { wprev <- rep(1 / K, K); for (j in seq_along(reb)) { t <- reb[j]; w <- Wts[j, m, ]; turn[j, m] <- sum(abs(w - wprev)); wprev <- w
    u <- (t + 1):min(t + REB, N); pr[u, m] <- as.numeric(Rm[u, ] %*% w); pr[t + 1, m] <- pr[t + 1, m] - turn[j, m] * COST } }
out1 <- list(); for (w in names(WIN)) { k <- inwin(rd, w) & !is.na(pr[, 1]); out1[[w]] <- rbind(do.call(rbind, lapply(seq_along(meths), function(m) { e <- ev(pr[k, m], meths[m]); e$AvgTurnover_pct <- round(mean(turn[, m][reb >= min(which(k)) - REB & reb <= max(which(k))]) * 100, 1); e })),
    cbind(ev(Rm[k, "SPY"], "SPY Buy & Hold"), AvgTurnover_pct = NA), cbind(ev(Rm[k, "BRK-B"], "BRK-B Buy & Hold"), AvgTurnover_pct = NA)); cat(sprintf("\n════ OBJECTIVE 1 — Strategic (MVO), window %s: %s -> %s (%d days) ════\n", w, WIN[[w]][1], WIN[[w]][2], sum(k))); print(out1[[w]], row.names = FALSE) }
# ── OBJECTIVE 2: Tactical = volatility targeting of BRK-B (rest in cash) with the clean vol forecasts ──────────────
v3 <- readRDS(file.path(RDIR, "results/03_volatility_ladder.rds")); td3 <- as.Date(v3$td); ix <- match(td3, rd); okx <- !is.na(ix) & ix < N
rb <- Rm[ix[okx] + 1, "BRK-B"]; d3 <- td3[okx]; tv <- 0.12 / sqrt(252)
cat("\nObjective 2 uses forecasts named:", paste(names(v3$Fc), collapse = " | "), "\n")
sel2 <- c("V0  naive (last 5 days)", "V1  EWMA (RiskMetrics 0.94)", "V3  HAR (vol lags 1/5/21 days)", "V4  HAR-X (+ VIX)", "V5  ML (+ technical & market inputs)")
out2 <- list()
for (cash in c(0, 0.04)) for (w in names(WIN)) { k <- which(inwin(d3, w) & !is.na(v3$Fc[[4]][okx])); rows <- list(ev(rb[k], "BRK-B Buy & Hold"))
  for (nm in sel2) { f <- v3$Fc[[nm]][okx][k]; wt <- pmin(1, tv / sqrt(f)); tn <- c(abs(wt[1] - 1), abs(diff(wt))); pnl <- wt * rb[k] + (1 - wt) * cash / 252 - tn * COST
    e <- ev(pnl, paste("VolTarget 12%:", sub("^V[0-9]  ", "", nm))); e$AvgWeight_pct <- round(mean(wt) * 100, 0); rows[[length(rows) + 1]] <- e }
  rows[[1]]$AvgWeight_pct <- 100; out2[[paste0(w, "_cash", cash * 100)]] <- do.call(rbind, rows)
  cat(sprintf("\n════ OBJECTIVE 2 — Tactical (vol targeting), window %s, idle cash earns %.0f%% (%d days) ════\n", w, cash * 100, length(k))); print(out2[[paste0(w, "_cash", cash * 100)]], row.names = FALSE) }
# ── OBJECTIVE 3: Active = Kelly sizing on the clean next-day DIRECTION signal (ML with market info), 1-day trades ───
v2r <- readRDS(file.path(RDIR, "results/02_direction_ladder.rds")); sc <- v2r$scores[[grep("^R4", names(v2r$scores))]]; td2 <- as.Date(v2r$td); ix2 <- match(td2, rd); ok2 <- !is.na(ix2) & ix2 < N
sg <- sign(sc[ok2]); rn <- Rm[ix2[ok2] + 1, "BRK-B"]; d2 <- td2[ok2]; n2 <- length(sg); trd <- sg * rn
kelly <- function() { f <- numeric(n2); for (i in 61:n2) { h <- trd[1:(i - 1)]; w <- h[h > 0]; l <- h[h < 0]; p <- length(w) / length(h); b <- mean(w) / mean(abs(l)); f[i] <- max(0, min(1, (p * b - (1 - p)) / b)) }; f }
fk <- kelly(); cat(sprintf("\nObjective 3: Kelly fraction (expanding): mean %.1f%%, last %.1f%%, share of days with f=0: %.0f%%\n", mean(fk[fk > 0]) * 100, tail(fk, 1) * 100, mean(fk[61:n2] == 0) * 100))
sim3 <- function(frac) { s <- sg * frac; B <- numeric(n2); rr <- numeric(n2); prev <- 0; for (i in seq_len(n2)) { rr[i] <- s[i] * rn[i] - abs(s[i] - prev) * COST; prev <- s[i] }; rr }
out3 <- list(); for (w in names(WIN)) { k <- which(inwin(d2, w) & seq_len(n2) > 60); rows <- list(ev(rn[k], "BRK-B Buy & Hold"), ev(sim3(rep(0.05, n2))[k], "Fixed 5% of capital"), ev(sim3(fk)[k], "Full Kelly"), ev(sim3(fk / 2)[k], "Half Kelly"), ev(sim3(fk / 4)[k], "Quarter Kelly"))
  out3[[w]] <- do.call(rbind, rows); cat(sprintf("\n════ OBJECTIVE 3 — Active (Kelly on clean direction signal), window %s (%d days), cash 0%% ════\n", w, length(k))); print(out3[[w]], row.names = FALSE) }
saveRDS(list(out1 = out1, out2 = out2, out3 = out3, Wts = Wts, reb = rd[reb], pr = pr, rd = rd, turn = turn, kelly_f = fk), file.path(RDIR, "results/05_portfolio_rough.rds")); cat("\nDone.\n")
