# 29b_fig.R — figure for section 4.11: Sharpe and MaxDD of Vol-only and Hybrid for every volatility model (reads 29_port_all_models.rds). Run after 29_port_all_models.R.
RDIR <- "restart"; FG <- paste0(RDIR, "/figs/"); NAVY <- "#1F2F4D"; TEAL <- "#0E7C86"; RED <- "#B8420F"; GREY <- "#8C9BA5"
Z <- readRDS(paste0(RDIR, "/results/29_port_all_models.rds")); PN <- Z$PN; mods <- c("Naive (last 5 days)", "EWMA 0.94 (raw)", "EWMA 0.94 (calibrated)", "GJR-GARCH (calibrated)", "EGARCH (calibrated)", "HAR", "HAR-X (+VIX)", "XGBoost", "Random Forest", "MLP neural net")
nm <- c("Naive 5-day", "EWMA (raw)", "EWMA (calibrated)", "GJR-GARCH (cal.)", "EGARCH (cal.)", "HAR", "HAR-X", "XGBoost", "Random Forest", "MLP")
shp <- function(p) mean(p) / sd(p) * sqrt(252); mdd <- function(p) { cm <- cumsum(p); min(cm - cummax(cm)) * 100 }
sV <- sapply(mods, function(m) shp(PN[[paste0("V|", m)]])); sH <- sapply(mods, function(m) shp(PN[[paste0("H|", m)]])); dV <- sapply(mods, function(m) mdd(PN[[paste0("V|", m)]])); dH <- sapply(mods, function(m) mdd(PN[[paste0("H|", m)]]))
bhS <- shp(PN[["Buy & hold"]]); roS <- shp(PN[["Return-only"]]); bhD <- mdd(PN[["Buy & hold"]]); roD <- mdd(PN[["Return-only"]])
png(paste0(FG, "29_models_port.png"), 2000, 1000, res = 200); par(mfrow = c(1, 2), mar = c(4.5, 9.5, 3, 1))
M <- rbind(rev(sV), rev(sH)); bp <- barplot(M, beside = TRUE, horiz = TRUE, names.arg = rev(nm), las = 1, col = c(TEAL, GREY), border = NA, xlim = c(0, 1.05), xlab = "Sharpe ratio (cash 0%)", main = "Sharpe by volatility model", cex.names = 0.8)
abline(v = bhS, lty = 2, col = RED); abline(v = roS, lty = 3, col = "grey30"); text(bhS, max(bp) + 1.2, "Buy & hold", col = RED, cex = 0.7, xpd = NA); text(roS, max(bp) + 1.2, "Return-only", col = "grey30", cex = 0.7, xpd = NA)
M2 <- rbind(rev(dV), rev(dH)); barplot(M2, beside = TRUE, horiz = TRUE, names.arg = rep("", length(nm)), las = 1, col = c(TEAL, GREY), border = NA, xlim = c(-50, 0), xlab = "Maximum drawdown (%)", main = "Maximum drawdown")
abline(v = bhD, lty = 2, col = RED); abline(v = roD, lty = 3, col = "grey30"); text(bhD, 31.5, "Buy & hold", col = RED, cex = 0.7, xpd = NA); text(roD, 31.5, "Return-only", col = "grey30", cex = 0.7, xpd = NA)
legend("bottomleft", c("Vol-only", "Hybrid (direction x vol)"), fill = c(TEAL, GREY), border = NA, bty = "n", cex = 0.8); dev.off(); cat("figure written\n")
