# 12_vol_metrics.R — same drift-proof metrics for the two volatility classification targets (saved predictions of steps 09 and 10)
RDIR <- "restart"
pt_test <- function(y, pr) { n <- length(y); py <- mean(y); px <- mean(pr); if (px %in% c(0, 1)) return(NA); P <- mean(pr == y); Ps <- py * px + (1 - py) * (1 - px); vP <- Ps * (1 - Ps) / n
  vPs <- ((2 * py - 1)^2 * px * (1 - px)) / n + ((2 * px - 1)^2 * py * (1 - py)) / n + 4 * py * px * (1 - py) * (1 - px) / n^2; 1 - pnorm((P - Ps) / sqrt(vP - vPs)) }
mcc <- function(y, pr) { tp <- sum(y == 1 & pr == 1); tn <- sum(y == 0 & pr == 0); fp <- sum(y == 0 & pr == 1); fn <- sum(y == 1 & pr == 0); d <- sqrt(as.numeric(tp + fp) * (tp + fn) * (tn + fp) * (tn + fn)); (tp * tn - fp * fn) / d }
auc <- function(s, y) { n1 <- sum(y == 1); n2 <- sum(y == 0); (sum(rank(s)[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n2) }
for (f in c("09_vol_classifier", "10_vol_regime")) { x <- readRDS(file.path(RDIR, paste0("results/", f, ".rds"))); y <- x$yt; cat("\n══", f, "| n =", length(y), "| share of 1s:", round(mean(y) * 100, 1), "%\n")
  cand <- c(list(rule_or_persistence = list(pr = x$rule, sc = NULL)), lapply(x$P, function(p) list(pr = as.integer(p > .5), sc = p)))
  tab <- do.call(rbind, lapply(names(cand), function(nm) { pr <- cand[[nm]]$pr; sc <- cand[[nm]]$sc; tpr <- mean(pr[y == 1] == 1); tnr <- mean(pr[y == 0] == 0)
    data.frame(Model = nm, Acc = round(mean(pr == y) * 100, 1), BalancedAcc = round((tpr + tnr) / 2 * 100, 1), MCC = round(mcc(y, pr), 3), PT_p = signif(pt_test(y, pr), 2), AUC = if (is.null(sc)) NA else round(auc(sc, y), 3)) }))
  options(width = 200); print(tab, row.names = FALSE) }
