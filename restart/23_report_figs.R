# 23_report_figs.R — figures for the written report (English labels inside figures; Thai captions are in the Word file).
source("restart/common.R")
FG <- paste0(RDIR, "/figs/"); NAVY <- "#1F2F4D"; TEAL <- "#0E7C86"; RED <- "#B8420F"; GREY <- "#8C9BA5"
box <- function(x, y, w, h, txt, fill = "#E8EEF3", col = NAVY, cex = 0.95) { rect(x - w/2, y - h/2, x + w/2, y + h/2, col = fill, border = col, lwd = 1.5); text(x, y, txt, cex = cex, col = col) }
arr <- function(x0, y0, x1, y1) arrows(x0, y0, x1, y1, length = 0.1, lwd = 1.5, col = NAVY)
# ---- Fig A: pipeline ----
png(paste0(FG, "23_pipeline.png"), 2000, 1000, res = 200); par(mar = c(0, 0, 0, 0)); plot.new(); plot.window(c(0, 100), c(0, 50))
box(12, 40, 21, 10, "Data\nBRK-B OHLCV, VIX, SPY,\n10y yield, news", cex = 0.78); box(37, 40, 21, 10, "Features\nknown at close of\nday t only", cex = 0.78); box(62, 40, 21, 10, "Models\nARIMA, GARCH, HAR,\nRF, XGBoost, MLP", cex = 0.78); box(87, 40, 21, 10, "Walk-forward forecast\n+ leakage audit", cex = 0.78)
for (x in c(22.5, 47.5, 72.5)) arr(x, 40, x + 4, 40)
box(24, 21, 38, 10, "Pillar A: return / direction\nRMSE, MAE, MAPE, DirAcc, PT, IC, AUC", fill = "#FBEDE5", col = RED, cex = 0.78); box(63, 21, 34, 10, "Pillar B: volatility\nQLIKE, Diebold-Mariano, F1 / FN", fill = "#DFF1F2", col = TEAL, cex = 0.78); box(90, 21, 17, 10, "Pillar C: risk\nVaR/ES, vol-target,\nhybrid", fill = "#DFF1F2", col = TEAL, cex = 0.72)
arrows(24, 34.8, 24, 26.2, length = 0.1, lwd = 1.5, col = NAVY); arrows(62, 34.8, 63, 26.2, length = 0.1, lwd = 1.5, col = NAVY); arrows(85, 34.8, 89, 26.2, length = 0.1, lwd = 1.5, col = NAVY)
box(50, 6, 92, 8, "Out-of-sample test 2019-01-02 to 2026-09-29 | refit every 20 days | 3 random seeds | baselines and controls | 5 bp cost", fill = "#F2F4F5", cex = 0.74); dev.off()
# ---- Fig B: walk-forward schematic ----
png(paste0(FG, "23_walkforward.png"), 2000, 800, res = 200); par(mar = c(3, 1, 2, 1)); plot.new(); plot.window(c(0, 100), c(0, 33))
for (k in 1:3) { y <- 24 - (k - 1) * 9; x0 <- 3; e <- 30 + (k - 1) * 17; rect(x0, y - 2.5, e, y + 2.5, col = "#C9D6E4", border = NAVY); rect(e, y - 2.5, e + 2, y + 2.5, col = "#FFFFFF", border = RED, lty = 2); rect(e + 2, y - 2.5, e + 19, y + 2.5, col = "#CFE9EB", border = TEAL)
  text((x0 + e)/2, y, "training window (expanding)", cex = 0.85, col = NAVY); text(e + 1, y + 4, "purge", cex = 0.7, col = RED); text(e + 10.5, y, "20-day test block", cex = 0.85, col = TEAL) }
arrows(3, 3, 97, 3, length = 0.1, col = NAVY); text(50, 0.8, "time", cex = 0.9, col = NAVY); text(50, 31.5, "Refit every 20 trading days; labels that overlap the test day are removed (5-day purge)", cex = 0.95, col = NAVY); dev.off()
# ---- Fig C: QLIKE of all models ----
R21 <- readRDS(paste0(RDIR, "/results/21_vol_gaps.rds")); tb <- R21$tab; keep <- c("Naive (last 5 days)", "EWMA 0.94 (raw)", "GJR-GARCH (raw)", "EGARCH (raw)", "GJR-GARCH (calibrated)", "EGARCH (calibrated)", "HAR", "HAR-X (+VIX)", "XGBoost", "Random Forest", "MLP neural net"); tb <- tb[match(keep, tb$Model), ]
png(paste0(FG, "23_qlike_all.png"), 2000, 1100, res = 200); par(mar = c(4.5, 13, 3, 3)); cols <- ifelse(grepl("raw|calib|EGARCH|GJR|EWMA", tb$Model), GREY, ifelse(tb$Model == "Naive (last 5 days)", "#B0B7BD", TEAL)); cols[grepl("GARCH|EWMA", tb$Model)] <- "#8C9BA5"
bp <- barplot(rev(tb$QLIKE), horiz = TRUE, names.arg = rev(tb$Model), las = 1, col = rev(cols), border = NA, xlim = c(0, 0.30), xlab = "QLIKE (lower = better)", main = "Next-5-day volatility forecast error, 2019-2026", cex.names = 0.9)
text(rev(tb$QLIKE) + 0.003, bp, sprintf("%.4f", rev(tb$QLIKE)), adj = 0, cex = 0.85); abline(v = tb$QLIKE[1], lty = 2, col = RED); dev.off()
# ---- Fig D: precision / recall vs threshold (high-vol regime classifier) ----
O <- readRDS(paste0(RDIR, "/results/20_vol_f1.rds")); S <- O[["B_high_vol_regime"]]$sens
png(paste0(FG, "23_pr_threshold.png"), 2000, 1000, res = 200); par(mar = c(4.5, 4.5, 3, 1)); plot(NA, xlim = c(0.3, 0.6), ylim = c(0.5, 0.9), xlab = "Decision threshold for 'high-volatility' (0.5 was fixed in advance)", ylab = "Precision (solid) / Recall (dashed)", main = "High-volatility regime classifier: precision-recall trade-off")
cl <- c("Logistic (3 core inputs)" = NAVY, "MLP neural net (all inputs)" = TEAL, "XGBoost (all inputs)" = RED)
for (nm in names(cl)) { d <- S[S$Model == nm, ]; lines(d$Threshold, d$Precision, col = cl[nm], lwd = 2.5, type = "b", pch = 16); lines(d$Threshold, d$Recall, col = cl[nm], lwd = 2.5, lty = 2, type = "b", pch = 1) }
legend("bottomleft", names(cl), col = cl, lwd = 2.5, bty = "n", cex = 0.9); abline(v = 0.5, lty = 3, col = GREY); grid(); dev.off()
# ---- Fig E: hybrid vs single-component strategies ----
R22 <- readRDS(paste0(RDIR, "/results/22_return_hybrid.rds")); rr <- r; nn <- n; nxt <- c(rr[-1], NA); rs <- exp(nxt) - 1
tdr <- as.Date(R22$td); rh_d <- rep(NA_real_, nn); rh_d[match(tdr, dates)] <- R22$RH[["XGBoost"]]; sgn <- as.integer(rh_d > 0)
sig_from <- function(f) { s <- rep(NA_real_, nn); s[match(R21$td, dates)] <- sqrt(f); s }; SG <- sig_from(R21$Fc[["GJR-GARCH (calibrated)"]]); SM <- sig_from(R21$Fc[["XGBoost"]]); tv <- 0.12 / sqrt(252); wv <- function(s) pmin(1, tv / s)
ix <- which(!is.na(nxt) & !is.na(rh_d) & !is.na(SG) & !is.na(SM) & dates >= as.Date("2019-09-25")); stopifnot(length(ix) == 1762)
W <- list(`Buy & hold` = rep(1, nn), `Return-only (XGBoost sign)` = sgn, `Vol-only (GJR-GARCH)` = wv(SG), `Hybrid (XGBoost sign x GJR-GARCH)` = sgn * wv(SG)); P <- lapply(W, function(w) { w <- w[ix]; tn <- c(abs(w[1] - 1), abs(diff(w))); w * rs[ix] - tn * 5e-4 })
cols <- c(GREY, RED, TEAL, NAVY); png(paste0(FG, "23_hybrid.png"), 2000, 1300, res = 200); par(mfrow = c(2, 1), mar = c(2.5, 4.5, 2.5, 1)); dd <- dates[ix]
plot(NA, xlim = range(dd), ylim = range(sapply(P, function(p) range(cumsum(p)))), ylab = "Cumulative return (sum of daily, 5 bp costs)", main = "Hybrid vs single-component strategies, 2019-09 to 2026-09", xaxt = "n"); axis.Date(1, dd); for (i in seq_along(P)) lines(dd, cumsum(P[[i]]), col = cols[i], lwd = 2); grid(); legend("topleft", names(P), col = cols, lwd = 2, bty = "n", cex = 0.8)
plot(NA, xlim = range(dd), ylim = range(sapply(P, function(p) range(cumsum(p) - cummax(cumsum(p))))), ylab = "Drawdown from peak", xaxt = "n"); axis.Date(1, dd); for (i in seq_along(P)) lines(dd, cumsum(P[[i]]) - cummax(cumsum(P[[i]])), col = cols[i], lwd = 2); grid(); dev.off()
cat("figs ok\n")
