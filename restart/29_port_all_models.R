# 29_port_all_models.R — Portfolio applications with EVERY candidate volatility model (not only XGBoost), same window / costs / rules as tables 4.15-4.17 (24_common_window.R).
# Why: validation (2015-2018) shows RF, MLP, HAR-X and HAR tie, and XGBoost (the representative ML model of the main tables, fixed before validation) is worse; so every model is run through the
#   same portfolio code and reported side by side. No model is re-trained: forecasts are the saved walk-forward ones (21_vol_gaps.rds, 22_return_hybrid.rds). Nothing is tuned; all rules are fixed in advance:
#   window 2019-09-25 -> 2026-09-23 (forecast dates); cost 5 bp one-way; vol target 12%/yr, max weight 100%, idle cash 0%; direction signal = sign of the XGBoost return forecast (as in 22/24); VaR 99% by FHS with the model's own sigma.
# Part A: Vol-only volatility targeting per model (+ VaR99 of BRK-B with that model).  Part B: Hybrid (direction sign x vol-target weight) per model.
# Part C: MVO (min-variance, long-only, max 40%/asset, monthly) where ONLY the BRK-B volatility in the covariance matrix comes from the model (other assets: EWMA vol; correlation: 1-year sample) — per-asset ML volatility models do not exist.
SRC <- "restart/"; source(paste0(SRC, "common.R")); suppressMessages({library(jsonlite); library(quadprog); library(TTR)})
W0 <- as.Date("2019-09-25"); W1 <- as.Date("2026-09-23"); COST <- 5e-4; tv <- 0.12 / sqrt(252)
R21 <- readRDS(paste0(SRC, "results/21_vol_gaps.rds")); R22 <- readRDS(paste0(SRC, "results/22_return_hybrid.rds")); R05 <- readRDS(paste0(SRC, "results/05_portfolio_rough.rds"))
Fc <- R21$Fc; td21 <- as.Date(R21$td); nn <- n; nxt <- c(r[-1], NA); rs <- exp(nxt) - 1
mods <- c("Naive (last 5 days)", "EWMA 0.94 (raw)", "EWMA 0.94 (calibrated)", "GJR-GARCH (calibrated)", "EGARCH (calibrated)", "HAR", "HAR-X (+VIX)", "XGBoost", "Random Forest", "MLP neural net")
labs <- c("Naive 5 วัน", "EWMA (ดิบ)", "EWMA (ปรับสเกล)", "GJR-GARCH (ปรับสเกล)", "EGARCH (ปรับสเกล)", "HAR", "HAR-X", "XGBoost", "Random Forest", "MLP"); names(labs) <- mods
f2 <- function(x, d = 2) ifelse(is.na(x), "—", formatC(x, format = "f", digits = d)); f3 <- function(x) f2(x, 3)
sig_from <- function(f) { s <- rep(NA_real_, nn); s[match(td21, dates)] <- sqrt(f); s }; SIG <- lapply(Fc[mods], sig_from)
rh_d <- rep(NA_real_, nn); rh_d[match(as.Date(R22$td), dates)] <- R22$RH[["XGBoost"]]; sgn <- as.integer(rh_d > 0)
fhs <- function(sig, a) { v <- rep(NA_real_, nn); z <- r[-1] / sig[-nn]; zz <- c(NA, z); for (t in 2:(nn - 1)) { if (is.na(sig[t])) next; ii <- max(2, t - 499):t; zs <- zz[ii]; zs <- zs[!is.na(zs)]; if (length(zs) < 120) next; q <- quantile(zs, 1 - a, names = FALSE); v[t] <- -q * sig[t] }; v }
kupiec <- function(x, nn_, p) { ll0 <- (nn_ - x) * log(1 - p) + x * log(p); ph <- x / nn_; ll1 <- if (x == 0 || x == nn_) 0 else (nn_ - x) * log(1 - ph) + x * log(ph); 1 - pchisq(-2 * (ll0 - ll1), 1) }
vh <- rep(NA_real_, nn); for (t in 253:(nn - 1)) vh[t] <- -quantile(r[(t - 251):t], 0.01, names = FALSE)
cat("FHS VaR99 per model ...\n"); VAR99 <- lapply(SIG, fhs, a = 0.99)
ixw <- which(!is.na(nxt) & !is.na(rh_d) & !is.na(vh) & dates >= W0 & dates <= W1); for (m in mods) ixw <- ixw[!is.na(SIG[[m]][ixw]) & !is.na(VAR99[[m]][ixw])]
cat(sprintf("Common window (return dates): %s -> %s, %d days\n", dates[ixw[1]], tail(dates[ixw], 1), length(ixw))); nw <- length(ixw); x <- rs[ixw]; ylog <- nxt[ixw]   # VaR of BRK-B itself (Part A) is checked on log returns as in 13/24/28; strategy VaR (Part B) on the strategy simple-return P&L as in table 4.17
maxdd <- function(z) { cum <- cumsum(z); min(cum - cummax(cum)) }
metr <- function(pnl, w) { a <- mean(pnl) * 252; v <- sd(pnl) * sqrt(252); c(a * 100, v * 100, a / v, maxdd(pnl) * 100, mean(c(abs(w[1] - 1), abs(diff(w)))) * 100, mean(w) * 100) }
run <- function(w) { tn <- c(abs(w[1] - 1), abs(diff(w))); w * x - tn * COST }
wv <- function(s) pmin(1, tv / s)
PN <- list(); W <- list(); PN[["Buy & hold"]] <- x - c(0, rep(0, nw - 1)); W[["Buy & hold"]] <- rep(1, nw)
for (m in mods) { w <- wv(SIG[[m]])[ixw]; W[[paste0("V|", m)]] <- w; PN[[paste0("V|", m)]] <- run(w); wh <- sgn[ixw] * w; W[[paste0("H|", m)]] <- wh; PN[[paste0("H|", m)]] <- {tn <- c(abs(wh[1] - 1), abs(diff(wh))); wh * x - tn * COST} }
PN[["Return-only"]] <- {w <- sgn[ixw]; W[["Return-only"]] <- w; tn <- c(abs(w[1] - 1), abs(diff(w))); w * x - tn * COST}
# ---- Part A: Vol-only
rowA <- function(m) { k <- paste0("V|", m); me <- metr(PN[[k]], W[[k]]); v <- VAR99[[m]][ixw]; I <- sum(ylog < -v); kp <- kupiec(I, nw, 0.01); c(labs[[m]], f2(me[1]), f2(me[2]), f3(me[3]), f2(me[4]), f2(me[5], 1), f2(me[6], 0), f2(I / nw * 100), paste0(f3(kp), if (kp < .05) " ✗" else "")) }
bh <- metr(PN[["Buy & hold"]], W[["Buy & hold"]]); I0 <- sum(ylog < -vh[ixw]); kp0 <- kupiec(I0, nw, .01)
tA <- rbind(c("ตัวพยากรณ์ความผันผวน", "ผลตอบแทน (%/ปี)", "ความผันผวน (%)", "Sharpe", "MaxDD (%)", "Turnover/วัน (%)", "น้ำหนักเฉลี่ย (%)", "VaR 99% ทะลุ (%)", "Kupiec p"),
  c("ถือเฉยๆ (VaR: Historical 252 วัน)", f2(bh[1]), f2(bh[2]), f3(bh[3]), f2(bh[4]), "0.0", "100", f2(I0 / nw * 100), paste0(f3(kp0), if (kp0 < .05) " ✗" else "")), do.call(rbind, lapply(mods, rowA)))
# ---- Part B: Hybrid
rowB <- function(m) { k <- paste0("H|", m); w <- W[[k]]; me <- metr(PN[[k]], w); pos <- w > 0; v <- VAR99[[m]][ixw]; I <- sum(x[pos] < -v[pos]); np <- sum(pos); kp <- kupiec(I, np, 0.01); c(labs[[m]], f2(me[1]), f2(me[2]), f3(me[3]), f2(me[4]), f2(me[5], 1), f2(mean(pos) * 100, 0), f2(I / np * 100), paste0(f3(kp), if (kp < .05) " ✗" else "")) }
ro <- metr(PN[["Return-only"]], W[["Return-only"]])
tB <- rbind(c("ตัวพยากรณ์ความผันผวน (× สัญญาณทิศทาง ML)", "ผลตอบแทน (%/ปี)", "ความผันผวน (%)", "Sharpe", "MaxDD (%)", "Turnover/วัน (%)", "วันที่ลงทุน (%)", "VaR 99% ทะลุ (%)", "Kupiec p"),
  c("Return-only (ไม่ใช้ความผันผวน)", f2(ro[1]), f2(ro[2]), f3(ro[3]), f2(ro[4]), f2(ro[5], 1), f2(mean(W[["Return-only"]] > 0) * 100, 0), "—", "—"), do.call(rbind, lapply(mods, rowB)))
# ---- bootstrap (block 20, 2000 draws) on Sharpe differences
set.seed(11); B <- 2000; blk <- 20; shp <- function(p) mean(p) / sd(p) * sqrt(252)
draws <- lapply(seq_len(B), function(b) { st <- sample(seq_len(nw - blk + 1), ceiling(nw / blk), replace = TRUE); unlist(lapply(st, function(s) s:(s + blk - 1)))[1:nw] })
bd <- function(a, b) { d <- sapply(draws, function(ii) shp(PN[[a]][ii]) - shp(PN[[b]][ii])); c(mean = shp(PN[[a]]) - shp(PN[[b]]), lo = unname(quantile(d, .025)), hi = unname(quantile(d, .975))) }
fm <- function(o) sprintf("%+.3f [%+.3f, %+.3f]", o[1], o[2], o[3])
tBS1 <- rbind(c("Vol-only ของ", "ΔSharpe เทียบถือเฉยๆ [CI 95%]", "ΔSharpe เทียบ HAR-X [CI 95%]"), do.call(rbind, lapply(mods, function(m) c(labs[[m]], fm(bd(paste0("V|", m), "Buy & hold")), if (m == "HAR-X (+VIX)") "—" else fm(bd(paste0("V|", m), "V|HAR-X (+VIX)"))))))
tBS2 <- rbind(c("ตัวพยากรณ์", "ΔSharpe: Hybrid − Vol-only [CI 95%]", "ΔSharpe: Hybrid − Return-only [CI 95%]"), do.call(rbind, lapply(mods, function(m) c(labs[[m]], fm(bd(paste0("H|", m), paste0("V|", m))), fm(bd(paste0("H|", m), "Return-only"))))))
shV <- sapply(mods, function(m) shp(PN[[paste0("V|", m)]])); mdV <- sapply(mods, function(m) maxdd(PN[[paste0("V|", m)]]) * 100); shH <- sapply(mods, function(m) shp(PN[[paste0("H|", m)]]))
# ---- Part C: MVO with the model's BRK-B volatility
R7 <- readRDS(paste0(SRC, "data/returns7.rds")); Rm <- coredata(R7); rd <- as.Date(index(R7)); N <- nrow(Rm); K <- ncol(Rm); tick <- colnames(Rm); ib <- which(tick == "BRK-B"); LB <- 756; REB <- 21; MAXW <- 0.40
lam <- 0.94; ewc <- array(NA, c(N, K, K)); S <- cov(Rm[1:60, ]); for (t in 61:N) { S <- lam * S + (1 - lam) * (Rm[t, ] %o% Rm[t, ]); ewc[t, , ] <- S }
solve_mv <- function(Sig) { k <- ncol(Sig); Sig <- Sig + diag(1e-9, k); solve.QP(2 * Sig, rep(0, k), cbind(rep(1, k), diag(k), -diag(k)), c(1, rep(0, k), rep(-MAXW, k)), meq = 1)$solution }
first <- max(LB + 1, which(rd >= as.Date("2017-12-01"))[1]); reb <- seq(first, N - 1, by = REB); stopifnot(all(rd[reb] == as.Date(R05$reb)))
fvar <- function(m) { v <- rep(NA_real_, N); v[match(td21, rd)] <- Fc[[m]]; v }                       # forecast of BRK-B variance at rd index t
sd_model <- function(m, t) { f <- fvar(m); s <- (t - 250):(t - 1); s <- s[!is.na(f[s]) & s + 1 <= t]; if (length(s) < 120) return(NA_real_)
  c_t <- sum(Rm[s + 1, ib]^2) / sum(f[s]); sqrt(f[t] * c_t) }                                           # level-calibrated to close-to-close variance using only past outcomes
meth <- c("MinVar | sample cov", "MinVar | EWMA cov", mods); Wt <- array(NA, c(length(reb), length(meth), K))
for (j in seq_along(reb)) { t <- reb[j]; Cr <- cor(Rm[(t - 251):t, ]); Se <- ewc[t, , ]; dE <- sqrt(diag(Se)); Wt[j, 1, ] <- solve_mv(cov(Rm[(t - LB + 1):t, ])); Wt[j, 2, ] <- solve_mv(Se)
  for (mi in seq_along(mods)) { d <- dE; sm <- sd_model(mods[mi], t); d[ib] <- if (is.na(sm)) dE[ib] else sm; Wt[j, 2 + mi, ] <- solve_mv(diag(d) %*% Cr %*% diag(d)) } }
prm <- matrix(NA, N, length(meth)); turn <- matrix(NA, length(reb), length(meth))
for (m in seq_along(meth)) { wprev <- rep(1 / K, K); for (j in seq_along(reb)) { t <- reb[j]; w <- Wt[j, m, ]; turn[j, m] <- sum(abs(w - wprev)); wprev <- w; u <- (t + 1):min(t + REB, N); prm[u, m] <- as.numeric(Rm[u, ] %*% w); prm[t + 1, m] <- prm[t + 1, m] - turn[j, m] * COST } }
chk <- max(abs(prm[, 1] - R05$pr[, "MinVar | sample cov (3y)"]), abs(prm[, 2] - R05$pr[, "MinVar | EWMA cov"]), na.rm = TRUE); cat("check vs 05 (should be ~0):", chk, "\n"); stopifnot(chk < 1e-10)
iW0 <- match(W0, dates); iW1 <- match(W1, dates); r0 <- dates[iW0 + 1]; r1 <- dates[iW1 + 1]; kk <- which(rd >= r0 & rd <= r1 & !is.na(prm[, 1]) & rowSums(is.na(prm)) == 0); cat(sprintf("MVO window %s -> %s, %d days\n", rd[kk[1]], tail(rd[kk], 1), length(kk)))
evm <- function(z) { a <- mean(z) * 252; v <- sd(z) * sqrt(252); c(a * 100, v * 100, (a - 0.04) / v, maxdd(z) * 100) }
mr <- reb >= which(rd == rd[kk[1]]) - REB & reb <= tail(kk, 1); tuC <- colMeans(turn[mr, , drop = FALSE]) * 100
lb <- c("MinVar (sample cov 3 ปี)", "MinVar (EWMA cov)", paste0("MinVar: ความผันผวน BRK-B จาก ", labs)); rowsC <- lapply(seq_along(meth), function(m) { e <- evm(prm[kk, m]); c(lb[m], f2(e[1]), f2(e[2]), f3(e[3]), f2(e[4]), f2(tuC[m], 1)) })
eq <- evm(rowMeans(Rm[kk, , drop = FALSE])); sp <- evm(Rm[kk, "SPY"]); bk <- evm(Rm[kk, "BRK-B"]); wBRK <- sapply(seq_along(meth), function(m) mean(Wt[mr, m, ib]) * 100)
tC <- rbind(c("กลยุทธ์ (long-only, เพดาน 40%)", "ผลตอบแทน (%/ปี)", "ความผันผวน (%)", "Sharpe (เงินสด 4%)", "MaxDD (%)", "Turnover/เดือน (%)", "น้ำหนัก BRK-B เฉลี่ย (%)"),
  do.call(rbind, lapply(seq_along(meth), function(m) c(rowsC[[m]], f2(wBRK[m], 1)))), c("SPY ถือเฉยๆ", f2(sp[1]), f2(sp[2]), f3(sp[3]), f2(sp[4]), "—", "—"), c("BRK-B ถือเฉยๆ", f2(bk[1]), f2(bk[2]), f3(bk[3]), f2(bk[4]), "—", "—"))
shC <- sapply(seq_along(meth), function(m) evm(prm[kk, m])[3])
OUT <- list(tA = tA, tB = tB, tC = tC, tBS1 = tBS1, tBS2 = tBS2, meta = list(W0 = as.character(W0), W1 = as.character(W1), n_days = nw, mvo_days = length(kk), mvo_from = as.character(rd[kk[1]]), mvo_to = as.character(tail(rd[kk], 1))),
  summ = list(sharpe_vol_range = range(shV), maxdd_vol_range = range(mdV), sharpe_hyb_range = range(shH), sharpe_mvo_range = range(shC[-(1:2)])))
write_json(OUT, paste0(SRC, "results/29_port_all_models.json"), auto_unbox = TRUE, pretty = TRUE, na = "string"); saveRDS(list(OUT = OUT, PN = PN, W = W, dates = dates[ixw], prm = prm, kk = kk, rd = rd, meth = meth), paste0(SRC, "results/29_port_all_models.rds"))
for (nm in c("tA", "tB", "tBS1", "tBS2", "tC")) { cat("\n#####", nm, "\n"); print(noquote(OUT[[nm]])) }; cat("\nSharpe vol-only range:", round(range(shV), 3), "| MaxDD range:", round(range(mdV), 2), "| hybrid Sharpe range:", round(range(shH), 3), "| MVO Sharpe range:", round(range(shC[-(1:2)]), 3), "\nDone\n")
