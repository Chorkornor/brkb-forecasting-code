# 07_sensitivity_tlt.R — (1) sensitivity of the Objective 1 and 2 conclusions to parameters I chose; (2) was TLT behind MinVar's 2022-23 drawdown?
suppressMessages({library(xts); library(quadprog)}); RDIR <- "restart"
R7 <- readRDS(file.path(RDIR, "data/returns7.rds")); Rm <- coredata(R7); rd <- as.Date(index(R7)); N <- nrow(Rm); K <- ncol(Rm); tick <- colnames(Rm); P5 <- readRDS(file.path(RDIR, "results/05_portfolio_rough.rds")); RF <- 0.04
WIN <- list(W1 = as.Date(c("2024-05-23", "2026-05-29")), W2 = as.Date(c("2019-01-02", "2026-10-01"))); inwin <- function(d, w) d >= WIN[[w]][1] & d <= WIN[[w]][2]
rnd <- function(x, digits = 3) { x[] <- lapply(x, function(z) if (is.numeric(z)) round(z, digits) else z); x }
met <- function(x) { x <- x[!is.na(x)]; c(Sharpe = (mean(x) * 252 - RF) / (sd(x) * sqrt(252)), Vol = sd(x) * sqrt(252) * 100, MaxDD = { c <- cumsum(x); min(c - cummax(c)) * 100 }, Ret = mean(x) * 252 * 100) }
# ═══ PART A: Objective 2 grid (vol targeting of BRK-B) ═══
v3 <- readRDS(file.path(RDIR, "results/03_volatility_ladder.rds")); td3 <- as.Date(v3$td); ix <- match(td3, rd); okx <- !is.na(ix) & ix < N; rb <- Rm[ix[okx] + 1, "BRK-B"]; d3 <- td3[okx]; dn <- rd[ix[okx] + 1]
fc <- list(naive = "V0  naive (last 5 days)", EWMA = "V1  EWMA (RiskMetrics 0.94)", `HAR-X` = "V4  HAR-X (+ VIX)")
grid <- expand.grid(target = c(8, 10, 12, 14, 16), cost = c(2, 5, 10), fc = names(fc), cash = c(0, 4), win = names(WIN), stringsAsFactors = FALSE); rows <- vector("list", nrow(grid))
for (g in seq_len(nrow(grid))) { p <- grid[g, ]; f <- v3$Fc[[fc[[p$fc]]]][okx]; ok <- !is.na(v3$Fc[[4]][okx]) & !is.na(f) & inwin(dn, p$win)
  wt <- pmin(1, p$target / 100 / sqrt(252) / sqrt(f)); tn <- c(abs(wt[1] - 1), abs(diff(wt))); pnl <- wt * rb + (1 - wt) * p$cash / 100 / 252 - tn * p$cost / 1e4
  m <- met(pnl[ok]); b <- met(rb[ok]); rows[[g]] <- data.frame(p, Sharpe = m["Sharpe"], dSharpe = m["Sharpe"] - b["Sharpe"], MaxDD = m["MaxDD"], dMaxDD = m["MaxDD"] - b["MaxDD"], Vol = m["Vol"], dVol = m["Vol"] - b["Vol"], AvgW = mean(wt[ok]) * 100) }
G <- do.call(rbind, rows); rownames(G) <- NULL
cat("════ A. OBJECTIVE 2 — vol targeting vs BRK-B buy & hold across", nrow(G) / 2, "settings per window ════\n")
cat("Main spec slice (HAR-X, cost 5bp, cash 0%): by target level\n"); print(rnd(G[G$fc == "HAR-X" & G$cost == 5 & G$cash == 0, c("win", "target", "Sharpe", "dSharpe", "MaxDD", "dMaxDD", "Vol", "dVol", "AvgW")], 3), row.names = FALSE)
sm <- do.call(rbind, lapply(split(G, G$win), function(d) data.frame(win = d$win[1], n = nrow(d), dSharpe_min = min(d$dSharpe), dSharpe_med = median(d$dSharpe), dSharpe_max = max(d$dSharpe), dMaxDD_min = min(d$dMaxDD), dMaxDD_med = median(d$dMaxDD), dMaxDD_max = max(d$dMaxDD), share_MaxDD_shallower = mean(d$dMaxDD > 0) * 100, share_Vol_lower = mean(d$dVol < 0) * 100)))
cat("\nSummary over the WHOLE grid (target 8-16%, cost 2/5/10 bp, forecast naive/EWMA/HAR-X, cash 0/4%):\n"); print(rnd(sm, 2), row.names = FALSE)
cat("\nBy forecast model (W2, cost 5bp, cash 0%, all targets) — does a better forecast give a better portfolio?\n"); print(rnd(aggregate(cbind(Sharpe, MaxDD, Vol) ~ fc, G[G$win == "W2" & G$cost == 5 & G$cash == 0, ], mean), 3), row.names = FALSE)
# ═══ PART B: Objective 1 MinVar (sample) grid ═══
solve_mv <- function(Sig, maxw) { k <- ncol(Sig); Sig <- Sig + diag(1e-9, k); solve.QP(2 * Sig, rep(0, k), cbind(rep(1, k), diag(k), -diag(k)), c(1, rep(0, k), rep(-maxw, k)), meq = 1)$solution }
minvar_series <- function(LB, maxw, REB, cols = seq_len(K)) { first <- max(LB + 1, which(rd >= as.Date("2017-12-01"))[1]); reb <- seq(first, N - 1, by = REB); gross <- rep(NA, N); tn <- rep(0, N); wp <- rep(1 / length(cols), length(cols)); Wd <- matrix(NA, N, K)
  for (t in reb) { w <- solve_mv(cov(Rm[(t - LB + 1):t, cols]), maxw); u <- (t + 1):min(t + REB, N); gross[u] <- as.numeric(Rm[u, cols] %*% w); tn[t + 1] <- sum(abs(w - wp)); wp <- w; Wd[u, cols] <- matrix(w, length(u), length(cols), byrow = TRUE) }
  list(gross = gross, tn = tn, Wd = Wd) }
ew <- rowMeans(Rm); spy <- Rm[, "SPY"]; cfgs <- expand.grid(LB = c(252, 504, 756), maxw = c(0.3, 0.4, 0.5), REB = c(21, 63)); outB <- list()
for (i in seq_len(nrow(cfgs))) { s <- minvar_series(cfgs$LB[i], cfgs$maxw[i], cfgs$REB[i]); for (cst in c(2, 5, 10)) { net <- s$gross - s$tn * cst / 1e4
    for (w in names(WIN)) { k <- inwin(rd, w) & !is.na(s$gross); m <- met(net[k]); e <- met(ew[k]); sp <- met(spy[k]); outB[[length(outB) + 1]] <- data.frame(cfgs[i, ], cost = cst, win = w, Sharpe = m["Sharpe"], Vol = m["Vol"], MaxDD = m["MaxDD"], dVol_vsEW = m["Vol"] - e["Vol"], dSharpe_vsEW = m["Sharpe"] - e["Sharpe"], dMaxDD_vsEW = m["MaxDD"] - e["MaxDD"], dSharpe_vsSPY = m["Sharpe"] - sp["Sharpe"]) } } }
B <- do.call(rbind, outB); rownames(B) <- NULL
cat("\n════ B. OBJECTIVE 1 — MinVar (sample cov) across", nrow(cfgs), "(lookback x max-weight x rebalance) x 3 cost levels ════\n")
smB <- do.call(rbind, lapply(split(B, B$win), function(d) data.frame(win = d$win[1], n = nrow(d), Sharpe_range = sprintf("%.2f..%.2f", min(d$Sharpe), max(d$Sharpe)), Vol_range = sprintf("%.1f..%.1f", min(d$Vol), max(d$Vol)), MaxDD_range = sprintf("%.1f..%.1f", min(d$MaxDD), max(d$MaxDD)),
  share_lower_vol_than_EW = mean(d$dVol_vsEW < 0) * 100, share_shallower_MaxDD_than_EW = mean(d$dMaxDD_vsEW > 0) * 100, share_higher_Sharpe_than_EW = mean(d$dSharpe_vsEW > 0) * 100, share_higher_Sharpe_than_SPY = mean(d$dSharpe_vsSPY > 0) * 100)))
print(smB, row.names = FALSE); cat("\nMain spec (LB 756, max 40%, rebalance 21d) by cost:\n"); print(rnd(B[B$LB == 756 & B$maxw == 0.4 & B$REB == 21, c("win", "cost", "Sharpe", "Vol", "MaxDD", "dSharpe_vsEW", "dMaxDD_vsEW")], 3), row.names = FALSE)
# ═══ PART C: was TLT behind MinVar's 2022-23 drawdown? ═══
main <- minvar_series(756, 0.4, 21); k <- inwin(rd, "W2") & !is.na(main$gross); idx <- which(k); r_mv <- main$gross[idx]; cum <- cumsum(r_mv); trough <- which.min(cum - cummax(cum)); peak <- which.max(cum[1:trough]); 
cat(sprintf("\n════ C. TLT check — MinVar (sample) worst drawdown in W2: peak %s -> trough %s (%.1f%%) ════\n", rd[idx[peak]], rd[idx[trough]], (cum[trough] - cum[peak]) * 100))
seg <- idx[(peak + 1):trough]; contrib <- colSums(main$Wd[seg, ] * Rm[seg, ], na.rm = TRUE) * 100; avgw <- colMeans(main$Wd[seg, ], na.rm = TRUE) * 100; asset_ret <- colSums(Rm[seg, ]) * 100
print(rnd(data.frame(asset = tick, avg_weight_pct = avgw, asset_return_pct = asset_ret, contribution_pct_pts = contrib), 2), row.names = FALSE); cat(sprintf("Total over the segment: %.1f pts\n", sum(contrib)))
nt <- minvar_series(756, 0.4, 21, cols = which(tick != "TLT")); r2 <- nt$gross[idx]; c2 <- cumsum(r2); cat(sprintf("\nMinVar WITHOUT TLT (6 assets): W2 MaxDD %.1f%% vs %.1f%% with TLT; Sharpe %.3f vs %.3f; vol %.1f vs %.1f\n", min(c2 - cummax(c2)) * 100, min(cum - cummax(cum)) * 100, met(r2)["Sharpe"], met(r_mv)["Sharpe"], met(r2)["Vol"], met(r_mv)["Vol"]))
yr <- format(rd, "%Y"); ytab <- do.call(rbind, lapply(2019:2026, function(Y) { kk <- yr == Y & k; data.frame(year = Y, TLT_return_pct = sum(Rm[kk, "TLT"]) * 100, SPY_return_pct = sum(Rm[kk, "SPY"]) * 100, MinVar_avg_TLT_weight_pct = mean(main$Wd[kk, which(tick == "TLT")], na.rm = TRUE) * 100, MinVar_return_pct = sum(main$gross[kk], na.rm = TRUE) * 100) }))
cat("\nBy calendar year:\n"); print(rnd(ytab, 1), row.names = FALSE)
saveRDS(list(G = G, B = B, sm = sm, smB = smB, ytab = ytab), file.path(RDIR, "results/07_sensitivity.rds")); cat("\nDone.\n")
