# 06_tests_and_figures.R — block-bootstrap significance of the key comparisons + equity / drawdown figures (English labels for the slides)
suppressMessages(library(xts)); RDIR <- "restart"
P5 <- readRDS(file.path(RDIR, "results/05_portfolio_rough.rds")); rd <- P5$rd; pr <- P5$pr; R7 <- readRDS(file.path(RDIR, "data/returns7.rds")); Rm <- coredata(R7); N <- nrow(Rm)
RF <- 0.04; COST <- 5e-4; tv <- 0.12 / sqrt(252)
WIN <- list(W1 = as.Date(c("2024-05-23", "2026-05-29")), W2 = as.Date(c("2019-01-02", "2026-10-01"))); inwin <- function(d, w) d >= WIN[[w]][1] & d <= WIN[[w]][2]
# ---- rebuild Objective-2 daily series (BRK-B vol targeting) from the clean forecasts ----
v3 <- readRDS(file.path(RDIR, "results/03_volatility_ladder.rds")); td3 <- as.Date(v3$td); ix <- match(td3, rd); okx <- !is.na(ix) & ix < N; rb <- Rm[ix[okx] + 1, "BRK-B"]; d3 <- td3[okx]; dnext <- rd[ix[okx] + 1]
vt <- function(nm, cash = 0) { f <- v3$Fc[[nm]][okx]; wt <- pmin(1, tv / sqrt(f)); tn <- c(abs(wt[1] - 1), abs(diff(wt))); wt * rb + (1 - wt) * cash / 252 - tn * COST }
S2 <- data.frame(Date = dnext, `BRK-B Buy & Hold` = rb, `VolTarget HAR-X` = vt("V4  HAR-X (+ VIX)"), `VolTarget EWMA` = vt("V1  EWMA (RiskMetrics 0.94)"), `VolTarget ML` = vt("V5  ML (+ technical & market inputs)"), check.names = FALSE)
S2 <- S2[complete.cases(S2), ]
# ---- Objective-1 series ----
S1 <- data.frame(Date = rd, EqualWeight = pr[, 1], `MinVar sample` = pr[, 2], Tangency = pr[, 3], `MinVar EWMA` = pr[, 4], `MinVar HAR` = pr[, 5], `InvVol EWMA` = pr[, 6], SPY = Rm[, "SPY"], `BRK-B` = Rm[, "BRK-B"], check.names = FALSE); S1 <- S1[!is.na(S1$EqualWeight), ]
sh <- function(x) (mean(x) * 252 - RF) / (sd(x) * sqrt(252)); vo <- function(x) sd(x) * sqrt(252); mdd <- function(x) { c <- cumsum(x); min(c - cummax(c)) }
boot <- function(a, b, B = 3000, blk = 20) { n <- length(a); set.seed(2026); d <- matrix(NA, B, 3)
  for (i in seq_len(B)) { st <- sample(seq_len(n - blk + 1), ceiling(n / blk), replace = TRUE); ii <- unlist(lapply(st, function(s) s:(s + blk - 1)))[1:n]; d[i, ] <- c(sh(a[ii]) - sh(b[ii]), vo(a[ii]) - vo(b[ii]), mdd(a[ii]) - mdd(b[ii])) }
  obs <- c(sh(a) - sh(b), vo(a) - vo(b), mdd(a) - mdd(b)); ci <- apply(d, 2, quantile, c(.025, .975))
  data.frame(dSharpe = round(obs[1], 3), CI_S = sprintf("%.2f..%.2f", ci[1, 1], ci[2, 1]), dVol_pts = round(obs[2] * 100, 1), CI_V = sprintf("%.1f..%.1f", ci[1, 2] * 100, ci[2, 2] * 100), dMaxDD_pts = round(obs[3] * 100, 1), CI_D = sprintf("%.1f..%.1f", ci[1, 3] * 100, ci[2, 3] * 100)) }
cmp1 <- list(c("MinVar sample", "EqualWeight"), c("MinVar sample", "SPY"), c("MinVar EWMA", "MinVar sample"), c("MinVar HAR", "MinVar sample"), c("InvVol EWMA", "EqualWeight"))
cmp2 <- list(c("VolTarget HAR-X", "BRK-B Buy & Hold"), c("VolTarget EWMA", "BRK-B Buy & Hold"), c("VolTarget ML", "VolTarget HAR-X"), c("VolTarget HAR-X", "VolTarget EWMA"))
res <- list(); for (w in names(WIN)) { k1 <- inwin(S1$Date, w); k2 <- inwin(S2$Date, w)
  for (cp in cmp1) res[[length(res) + 1]] <- cbind(Obj = 1, Window = w, Comparison = paste(cp[1], "minus", cp[2]), boot(S1[k1, cp[1]], S1[k1, cp[2]]))
  for (cp in cmp2) res[[length(res) + 1]] <- cbind(Obj = 2, Window = w, Comparison = paste(cp[1], "minus", cp[2]), boot(S2[k2, cp[1]], S2[k2, cp[2]])) }
tab <- do.call(rbind, res); cat("Paired block bootstrap (20-day blocks, 3000 reps). Differences: Sharpe, annual vol (pts), MaxDD (pts; positive = shallower drawdown)\n"); print(tab, row.names = FALSE)
saveRDS(list(tab = tab, S1 = S1, S2 = S2), file.path(RDIR, "results/06_tests.rds"))
# ---- figures ----
fig <- function(df, cols, w, file, title, colset) { k <- inwin(df$Date, w); d <- df$Date[k]; png(file.path(RDIR, "figs", file), width = 1500, height = 1000, res = 160, family = "sans"); par(mfrow = c(2, 1), mar = c(3, 4.5, 3, 1))
  eq <- sapply(cols, function(cn) exp(cumsum(df[k, cn]))); matplot(d, eq, type = "l", lty = 1, lwd = 2, col = colset, xlab = "", ylab = "Growth of 1", main = title); legend("topleft", cols, col = colset, lwd = 2, cex = 0.8, bty = "n"); grid(col = "grey90")
  dd <- sapply(cols, function(cn) { c <- cumsum(df[k, cn]); (exp(c - cummax(c)) - 1) * 100 }); matplot(d, dd, type = "l", lty = 1, lwd = 2, col = colset, xlab = "", ylab = "Drawdown (%)", main = "Drawdown from previous peak"); grid(col = "grey90"); dev.off() }
fig(S1, c("EqualWeight", "MinVar sample", "MinVar EWMA", "InvVol EWMA", "SPY"), "W2", "06_obj1_W2.png", "Objective 1 - Strategic (2019-2026, after 5 bp costs)", c("#7F7F7F", "#1F3864", "#C0392B", "#2E8B57", "#E69F00"))
fig(S1, c("EqualWeight", "MinVar sample", "MinVar EWMA", "InvVol EWMA", "SPY"), "W1", "06_obj1_W1.png", "Objective 1 - Strategic (advisor window 2024-05 to 2026-05)", c("#7F7F7F", "#1F3864", "#C0392B", "#2E8B57", "#E69F00"))
fig(S2, c("BRK-B Buy & Hold", "VolTarget HAR-X", "VolTarget EWMA"), "W2", "06_obj2_W2.png", "Objective 2 - Volatility targeting of BRK-B (2019-2026, cash 0%)", c("#7F7F7F", "#1F3864", "#C0392B"))
cat("figures saved\n")
