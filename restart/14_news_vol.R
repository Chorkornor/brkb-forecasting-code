# 14_news_vol.R — do Berkshire/Buffett headline features (count, tone, negative news) improve VOLATILITY forecasts? Test window 2015-01-02 .. 2020-06-30.
# Pre-specified: HAR-X (linear) vs HAR-X + NEWS (12 features), and XGB(all inputs) vs XGB(all inputs + NEWS); success = lower QLIKE with Diebold-Mariano p < 0.05 (one-sided);
# placebo = same news columns circularly shifted by 500 days (breaks the date link). Training rows start in 2007 for every model (news coverage), expanding window, refit every 20 days, purged 5 days.
source("restart/common.R"); suppressMessages(library(xgboost))
lag <- function(x, k) c(rep(NA, k), x[seq_len(length(x) - k)]); hi <- as.numeric(Hi(ohl)); lo <- as.numeric(Lo(ohl)); cl <- as.numeric(Cl(ohl)); vo <- as.numeric(Vo(ohl))
pv <- pmax((log(hi / lo))^2 / (4 * log(2)), 1e-7); pv <- ifelse(is.na(pv), r^2, pv); m5 <- as.numeric(runMean(pv, 5)); m21 <- as.numeric(runMean(pv, 21)); fwd5 <- c(m5[-(1:5)], rep(NA, 5))
vix <- lvl("VIX"); v9 <- lvl("V9D"); v3m <- lvl("V3M"); spy <- lvl("SPY"); tnx <- lvl("TNX")
D <- data.frame(Date = dates, d1 = log(pv), w = log(m5), m = log(m21), logvix = log((vix / 100)^2 / 252), y5 = log(fwd5), fwd5 = fwd5, ret_0 = r, ret_1 = lag(r, 1), sd5 = as.numeric(runSD(r, 5)), sd20 = as.numeric(runSD(r, 20)),
  rsi14 = as.numeric(RSI(adj, 14)), range = (hi - lo) / cl, vol_anom = log(vo / as.numeric(runMean(vo, 20))), vix_lvl = vix, vix_d1 = c(NA, diff(vix)), spy_r0 = c(NA, diff(log(spy))), tnx_d1 = c(NA, diff(tnx)))
news <- read.csv("news_data/daily_news_features.csv", stringsAsFactors = FALSE); news$Date <- as.Date(news$Date)
NEWSF <- c("n_news", "n_pos", "n_neg", "n_unc", "tone_mean", "neg_any", "buyback", "net_tone", "n_news_5d", "tone_5d", "net_neg_5d", "attn_anom"); D <- merge(D, news[, c("Date", NEWSF)], by = "Date", all.x = TRUE)
INP_HARX <- c("d1", "w", "m", "logvix"); INP_ML <- c(INP_HARX, "ret_0", "ret_1", "sd5", "sd20", "rsi14", "range", "vol_anom", "vix_lvl", "vix_d1", "spy_r0", "tnx_d1")
D <- D[D$Date >= as.Date("2007-01-02") & D$Date <= as.Date("2020-06-30") & complete.cases(D[, c(INP_ML, NEWSF)]), ]; sh <- (seq_len(nrow(D)) + 500 - 1) %% nrow(D) + 1; for (f in NEWSF) D[[paste0("pl_", f)]] <- D[[f]][sh]; PLF <- paste0("pl_", NEWSF)
TEST_FROM <- as.Date("2015-01-02"); n0 <- sum(D$Date < TEST_FROM); N <- nrow(D); nt <- N - n0; td <- D$Date[(n0 + 1):N]; cat(sprintf("rows %d | train start %s | test %d days (%s -> %s)\n", N, D$Date[1], nt, td[1], td[nt]))
params <- list(objective = "reg:squarederror", eta = 0.05, max_depth = 4, subsample = 0.8, colsample_bytree = 0.8, lambda = 1, alpha = 0.1, nthread = 4)
run_lm <- function(inp) { o <- numeric(nt); m <- NULL; for (i in seq_len(nt)) { if (i == 1L || i %% 20 == 1L) { tr <- 1:(n0 + i - 5); tr <- tr[!is.na(D$y5[tr])]; m <- lm(reformulate(inp, "y5"), D[tr, ]) }; o[i] <- predict(m, D[n0 + i, , drop = FALSE]) }; o }
run_ml <- function(inp, seeds = c(42, 123, 456)) { Pm <- matrix(NA, nt, length(seeds)); for (si in seq_along(seeds)) { set.seed(seeds[si]); m <- NULL
    for (i in seq_len(nt)) { if (i == 1L || i %% 20 == 1L) { tr <- 1:(n0 + i - 5); tr <- tr[!is.na(D$y5[tr])]; m <- xgb.train(params, xgb.DMatrix(as.matrix(D[tr, inp]), label = D$y5[tr]), nrounds = 250, verbose = 0) }
      Pm[i, si] <- predict(m, xgb.DMatrix(as.matrix(D[n0 + i, inp, drop = FALSE]))) } }; rowMeans(Pm) }
yh <- list(`HAR-X` = run_lm(INP_HARX), `HAR-X + NEWS` = run_lm(c(INP_HARX, NEWSF)), `HAR-X + PLACEBO news` = run_lm(c(INP_HARX, PLF)), `XGB (all inputs)` = run_ml(INP_ML), `XGB + NEWS` = run_ml(c(INP_ML, NEWSF)), `XGB + PLACEBO news` = run_ml(c(INP_ML, PLF))); cat("models done\n")
y5 <- D$y5[(n0 + 1):N]; RV <- D$fwd5[(n0 + 1):N]; smear <- function(res) sapply(seq_along(res), function(i) { j <- (i - 5 - 249):(i - 5); j <- j[j >= 1]; if (i - 5 < 60) NA else mean(exp(res[j]), na.rm = TRUE) })
Fc <- lapply(yh, function(p) exp(p) * smear(y5 - p)); ok <- !is.na(RV) & !is.na(Fc[[1]]) & !is.na(Fc[[2]]) & !is.na(Fc[[4]]); qlike <- function(f) RV / f - log(RV / f) - 1
nw_dm <- function(d, lag = 4) { d <- d[!is.na(d)]; n <- length(d); mu <- mean(d); v <- mean((d - mu)^2); for (l in 1:lag) v <- v + 2 * (1 - l / (lag + 1)) * mean((d[(l + 1):n] - mu) * (d[1:(n - l)] - mu)); z <- mu / sqrt(v / n); c(z = z, p_better = pnorm(z)) }
res <- do.call(rbind, lapply(names(yh), function(nm) data.frame(Model = nm, QLIKE = round(mean(qlike(Fc[[nm]])[ok]), 4), logMSE = round(mean((y5 - yh[[nm]])[ok]^2), 4))))
cmp <- function(a, b) { d <- (qlike(Fc[[a]]) - qlike(Fc[[b]]))[ok]; r_ <- nw_dm(d); data.frame(Comparison = paste(a, "minus", b), dQLIKE = round(mean(d), 4), z = round(r_[1], 2), p_first_better = round(r_[2], 3)) }
cat(sprintf("\n════ NEWS and VOLATILITY (test %s -> %s, %d days) ════\n", td[1], td[nt], sum(ok))); print(res, row.names = FALSE)
cat("\nDiebold-Mariano on QLIKE (negative dQLIKE = first model better; p = one-sided that the first is better)\n"); print(rbind(cmp("HAR-X + NEWS", "HAR-X"), cmp("HAR-X + PLACEBO news", "HAR-X"), cmp("XGB + NEWS", "XGB (all inputs)"), cmp("XGB + PLACEBO news", "XGB (all inputs)"), cmp("XGB + NEWS", "HAR-X + NEWS")), row.names = FALSE)
yr <- format(td, "%Y"); cat("\nQLIKE by year:\n"); print(round(sapply(c("HAR-X", "HAR-X + NEWS", "XGB (all inputs)", "XGB + NEWS"), function(nm) tapply(qlike(Fc[[nm]])[ok], yr[ok], mean)), 3))
# does news attention alone relate to vol? simple descriptive correlation
cat(sprintf("\nDescriptive (full sample 2007-2020): corr(log(1+n_news_5d), w=log 5d variance) = %.3f ; corr(neg_any, next-5d log variance) = %.3f\n", cor(log1p(D$n_news_5d), D$w), cor(D$neg_any, D$y5, use = "complete.obs")))
