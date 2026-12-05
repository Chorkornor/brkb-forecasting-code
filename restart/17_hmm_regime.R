# 17_hmm_regime.R — 2-state Gaussian regime-switching (hidden Markov) model of daily returns, written with EM in base R. Walk-forward: refit every 60 days on an expanding window,
# use only FILTERED probabilities (information up to t). Question: does the HMM "high-volatility state" probability predict the next-5-day high-vol REGIME (target B of step 10) better than persistence / logistic?
source("restart/common.R")
hi <- as.numeric(Hi(ohl)); lo <- as.numeric(Lo(ohl)); pv <- pmax((log(hi / lo))^2 / (4 * log(2)), 1e-7); pv <- ifelse(is.na(pv), r^2, pv); m5 <- as.numeric(runMean(pv, 5)); fwd5 <- c(m5[-(1:5)], rep(NA, 5)); med252 <- as.numeric(runMedian(log(m5), 252))
yreg <- as.integer(log(fwd5) > med252); persist <- as.integer(log(m5) > med252)
hmm_fit <- function(x, iters = 60) { x <- x[!is.na(x)]; T <- length(x); s <- sd(x); mu <- c(mean(x), mean(x)); sg <- c(0.6 * s, 1.8 * s); P <- matrix(c(.98, .02, .05, .95), 2, byrow = TRUE); pi0 <- c(.5, .5)
  for (it in seq_len(iters)) { B <- cbind(dnorm(x, mu[1], sg[1]), dnorm(x, mu[2], sg[2])) + 1e-300; al <- matrix(0, T, 2); sc <- numeric(T); a <- pi0 * B[1, ]; sc[1] <- sum(a); al[1, ] <- a / sc[1]
    for (t in 2:T) { a <- (al[t - 1, ] %*% P) * B[t, ]; sc[t] <- sum(a); al[t, ] <- a / sc[t] }
    be <- matrix(1, T, 2); for (t in (T - 1):1) { b <- P %*% (B[t + 1, ] * be[t + 1, ]); be[t, ] <- b / sc[t + 1] }
    g <- al * be; g <- g / rowSums(g); xi <- matrix(0, 2, 2); for (t in 1:(T - 1)) { z <- (al[t, ] %o% (B[t + 1, ] * be[t + 1, ])) * P; xi <- xi + z / sum(z) }
    P <- xi / rowSums(xi); for (k in 1:2) { w <- g[, k]; mu[k] <- sum(w * x) / sum(w); sg[k] <- sqrt(sum(w * (x - mu[k])^2) / sum(w)) }; pi0 <- g[1, ] }
  o <- order(sg); list(mu = mu[o], sg = sg[o], P = P[o, o], pi0 = pi0[o]) }
hmm_filter <- function(fit, x) { T <- length(x); B <- cbind(dnorm(x, fit$mu[1], fit$sg[1]), dnorm(x, fit$mu[2], fit$sg[2])) + 1e-300; al <- matrix(0, T, 2); a <- fit$pi0 * B[1, ]; al[1, ] <- a / sum(a)
  for (t in 2:T) { a <- (al[t - 1, ] %*% fit$P) * B[t, ]; al[t, ] <- a / sum(a) }; al }
test_idx <- which(dates >= TEST_FROM & !is.na(yreg) & dates <= dates[n - 6]); starts <- seq(1, length(test_idx), by = 60); phigh <- rep(NA_real_, n); pars <- list()
for (j in seq_along(starts)) { t0 <- test_idx[starts[j]]; x <- r[2:t0]; fit <- hmm_fit(x[max(1, length(x) - 2999):length(x)]); pars[[j]] <- fit
  k <- starts[j]:min(starts[j] + 59, length(test_idx)); tt <- test_idx[k]; al <- hmm_filter(fit, r[2:max(tt)]); for (q in seq_along(tt)) phigh[tt[q]] <- as.numeric(al[tt[q] - 1, ] %*% fit$P)[2] }   # P(high-vol state at t+1 | data to t)
last <- pars[[length(pars)]]; cat(sprintf("Last fit: low-vol state: mean %.3f%%, sd %.2f%% | high-vol state: mean %.3f%%, sd %.2f%% | persistence %.3f / %.3f\n", last$mu[1] * 100, last$sg[1] * 100, last$mu[2] * 100, last$sg[2] * 100, last$P[1, 1], last$P[2, 2]))
y <- yreg[test_idx]; ph <- phigh[test_idx]; pe <- persist[test_idx]; auc <- function(s, y) { n1 <- sum(y == 1); n2 <- sum(y == 0); (sum(rank(s)[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n2) }
mcc <- function(y, pr) { tp <- sum(y == 1 & pr == 1); tn <- sum(y == 0 & pr == 0); fp <- sum(y == 0 & pr == 1); fn <- sum(y == 1 & pr == 0); (tp * tn - fp * fn) / sqrt(as.numeric(tp + fp) * (tp + fn) * (tn + fp) * (tn + fn)) }
x10 <- readRDS(file.path(RDIR, "results/10_vol_regime.rds")); td10 <- as.Date(x10$td); mm <- match(dates[test_idx], td10); lg <- x10$P[[2]][mm]
row <- function(nm, sc, thr) { pr <- as.integer(sc > thr); k <- !is.na(pr); data.frame(Model = nm, n = sum(k), Acc = round(mean(pr[k] == y[k]) * 100, 1), BalancedAcc = round((mean(pr[k][y[k] == 1] == 1) + mean(pr[k][y[k] == 0] == 0)) / 2 * 100, 1), MCC = round(mcc(y[k], pr[k]), 3), AUC = round(auc(sc[k], y[k]), 3)) }
tab <- rbind(row("Persistence (5d variance above 252d median)", pe, .5), row("HMM: P(high-vol state tomorrow) > 0.5", ph, .5), row("Logistic 3 inputs (saved from step 10)", lg, .5)); cat(sprintf("\n════ VOL REGIME (next-5-day variance above 252d median), %s -> %s ════\n", dates[test_idx[1]], tail(dates[test_idx], 1))); print(tab, row.names = FALSE)
# link to risk management: simple regime overlay — hold BRK-B when HMM says low-vol, hold 30% when high-vol state probability > 0.5 (rest cash 0%), costs 5 bp on weight changes
rn <- c(r[-1], NA)[test_idx]; w <- ifelse(ph > 0.5, 0.3, 1); w[is.na(w)] <- 1; tn <- c(abs(w[1] - 1), abs(diff(w))); pnl <- w * rn - tn * 5e-4; k <- !is.na(rn)
ev <- function(x, lab) { x <- x[!is.na(x)]; a <- mean(x) * 252; v <- sd(x) * sqrt(252); cm <- cumsum(x); data.frame(Strategy = lab, Ret = round(a * 100, 2), Vol = round(v * 100, 2), Sharpe = round((a - .04) / v, 3), MaxDD = round(min(cm - cummax(cm)) * 100, 1)) }
cat("\nRegime overlay on BRK-B (cash 0%, 5 bp costs):\n"); print(rbind(ev(rn[k], "BRK-B Buy & Hold"), ev(pnl[k], "HMM overlay: 100% low-vol / 30% high-vol")), row.names = FALSE)
saveRDS(list(tab = tab, phigh = phigh, test_idx = test_idx, pars = pars), file.path(RDIR, "results/17_hmm.rds"))
