# STEP 14 — STUDY CASE ONLY: Flaw 1 in full. Random train/test split on time series with overlapping labels.
# Compare, per horizon h (label = sign of sum r[t+1..t+h]) and per feature set:
#   RANDOM   : random 80/20 split of days (the flaw)
#   CHRONO   : first 80% train, last 20% test, purge h days between (clean)
#   CONTROL  : random split but labels shuffled in blocks-free way (should be ~baseline) -- confirms signal is not real
source("restart/common.R"); suppressMessages(library(xgboost))
lag <- function(x, k) c(rep(NA, k), x[seq_len(length(x) - k)])
cl <- as.numeric(Cl(ohl)); hi <- as.numeric(Hi(ohl)); lo <- as.numeric(Lo(ohl)); vo <- as.numeric(Vo(ohl))
F <- data.frame(Date = dates, r0 = r); for (k in 1:4) F[[paste0("r", k)]] <- lag(r, k)
F$m5 <- as.numeric(runMean(r, 5)); F$m20 <- as.numeric(runMean(r, 20)); F$s5 <- as.numeric(runSD(r, 5)); F$s20 <- as.numeric(runSD(r, 20))
F$rsi <- as.numeric(RSI(adj, 14)); F$rng <- (hi - lo) / cl; F$vola <- log(vo / as.numeric(runMean(vo, 20))); F$vix <- lvl("VIX"); F$spy0 <- c(NA, diff(log(lvl("SPY"))))
BASIC <- c("r0", paste0("r", 1:4), "m5", "m20", "s5", "s20", "rsi", "rng", "vola", "vix", "spy0")
# "smooth / slow" features: change little from one day to the next, so a day's neighbours look almost identical to it
F$ma50gap <- adj / as.numeric(SMA(adj, 50)) - 1; F$ma200gap <- adj / as.numeric(SMA(adj, 200)) - 1; F$s60 <- as.numeric(runSD(r, 60)); F$m60 <- as.numeric(runMean(r, 60))
F$vix_ma <- as.numeric(SMA(F$vix, 20)); F$ret120 <- c(rep(NA, 120), diff(log(adj), 120))
SLOW <- c(BASIC, "ma50gap", "ma200gap", "s60", "m60", "vix_ma", "ret120")
fwd <- function(h) vapply(seq_len(n), function(i) if (i + h <= n) sum(r[(i + 1):(i + h)]) else NA_real_, 0)
F <- F[complete.cases(F[, SLOW]), ]; idxall <- match(F$Date, dates)
P <- list(objective = "binary:logistic", eta = 0.05, max_depth = 6, subsample = 0.8, colsample_bytree = 0.8, nthread = 4)   # roomy model: good at memorising neighbours
fit <- function(X, y) xgb.train(P, xgb.DMatrix(as.matrix(X), label = y), nrounds = 300, verbose = 0)
pred <- function(m, X) predict(m, xgb.DMatrix(as.matrix(X)))
rows <- list(); REP <- 10
for (h in c(1, 5, 10, 20, 60)) { fh <- fwd(h)[idxall]; ok <- !is.na(fh); D <- F[ok, ]; y <- as.integer(fh[ok] > 0); N <- nrow(D)
  for (fs in c("BASIC", "SLOW")) { feats <- get(fs); ra <- ctl <- numeric(REP); bs <- numeric(REP)
    for (s in 1:REP) { set.seed(100 + s); te <- sample(N, round(.2 * N)); tr <- setdiff(seq_len(N), te)
      m <- fit(D[tr, feats], y[tr]); ra[s] <- mean((pred(m, D[te, feats]) > .5) == y[te]); bs[s] <- max(mean(y[te]), 1 - mean(y[te]))
      mc <- fit(D[tr, feats], sample(y[tr])); ctl[s] <- mean((pred(mc, D[te, feats]) > .5) == y[te]) }
    cut <- floor(.8 * N); trc <- 1:(cut - h); tec <- (cut + 1):N; m <- fit(D[trc, feats], y[trc]); ch <- mean((pred(m, D[tec, feats]) > .5) == y[tec])
    rows[[length(rows) + 1]] <- data.frame(Horizon = h, Features = fs, RANDOM_split = round(mean(ra) * 100, 1), RANDOM_sd = round(sd(ra) * 100, 1), CHRONO_purged = round(ch * 100, 1),
      CONTROL_shuffled = round(mean(ctl) * 100, 1), Majority_baseline = round(mean(bs) * 100, 1), Inflation_pts = round((mean(ra) - ch) * 100, 1))
    cat(sprintf("h=%2d %-5s done\n", h, fs)) } }
res <- do.call(rbind, rows); cat("\n════ FLAW 1: random split vs clean chronological split (accuracy %, 10 random splits) ════\n"); print(res, row.names = FALSE)
saveRDS(res, file.path(RDIR, "results/14_flaw1_full.rds"))
