# 11_better_metrics.R — direction metrics that are NOT fooled by the market's upward drift (uses the saved predictions of step 2)
source("restart/common.R")
x <- readRDS(file.path(RDIR, "results/02_direction_ladder.rds")); td <- as.Date(x$td); yt <- x$yt; ix <- match(td, dates); rn <- r[ix + 1]; ok <- !is.na(rn) & !is.na(ix); td <- td[ok]; yt <- yt[ok]; rn <- rn[ok]
pt_test <- function(y, pr) { n <- length(y); py <- mean(y); px <- mean(pr); if (px %in% c(0, 1)) return(NA); P <- mean(pr == y); Ps <- py * px + (1 - py) * (1 - px)
  vP <- Ps * (1 - Ps) / n; vPs <- ((2 * py - 1)^2 * px * (1 - px)) / n + ((2 * px - 1)^2 * py * (1 - py)) / n + 4 * py * px * (1 - py) * (1 - px) / n^2; z <- (P - Ps) / sqrt(vP - vPs); 1 - pnorm(z) }
mcc <- function(y, pr) { tp <- sum(y == 1 & pr == 1); tn <- sum(y == 0 & pr == 0); fp <- sum(y == 0 & pr == 1); fn <- sum(y == 1 & pr == 0); d <- sqrt(as.numeric(tp + fp) * (tp + fn) * (tn + fp) * (tn + fn)); if (d == 0) NA else (tp * tn - fp * fn) / d }
rows <- lapply(names(x$scores), function(nm) { s <- x$scores[[nm]][ok]; pr <- as.integer(s > 0); pos <- ifelse(s > 0, 1, -1); pnl <- pos * rn
  tpr <- if (any(yt == 1)) mean(pr[yt == 1] == 1) else NA; tnr <- if (any(yt == 0)) mean(pr[yt == 0] == 0) else NA
  data.frame(Rung = nm, DirAcc = round(mean(pr == yt) * 100, 2), BalancedAcc = round((tpr + tnr) / 2 * 100, 2), MCC = round(mcc(yt, pr), 3), PT_p = round(pt_test(yt, pr), 3),
             IC_spearman = if (length(unique(s)) > 1) round(cor(s, rn, method = "spearman"), 3) else NA, MagDirAcc = round(sum(abs(rn) * (pr == yt)) / sum(abs(rn)) * 100, 2), LS_Sharpe_gross = round(mean(pnl) / sd(pnl) * sqrt(252), 2)) })
tab <- do.call(rbind, rows); options(width = 220); print(tab, row.names = FALSE)
cat("\nHow to read: Balanced accuracy / MCC / PT test are built so that 'always UP' scores exactly 50% / 0 / n.a.; IC = rank correlation of the score with the next-day return; MagDirAcc weights hits by the size of the move;\nLS_Sharpe_gross = Sharpe of going long/short by the signal every day (no costs).\n")
