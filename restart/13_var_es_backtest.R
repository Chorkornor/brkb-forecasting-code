# 13_var_es_backtest.R — 1-day-ahead VaR / Expected Shortfall of BRK-B from volatility forecasts, with regulatory-style backtests
# Specification (fixed before running): alpha = 95% and 99% (left tail); evaluation = dates where every model has a VaR (from ~2019-09) to 2026-10-01.
# Methods: HS-252 | EWMA-Normal | FHS (filtered historical simulation: sigma-hat x empirical quantile of past standardised returns, 500d, min 120) for Naive-5d, EWMA, GARCH, HAR-X, ML | GARCH-sstd (parametric, refit every 125d).
source("restart/common.R"); suppressMessages(library(rugarch))
rr <- r; nn <- n; v3 <- readRDS(file.path(RDIR, "results/03_volatility_ladder.rds")); td3 <- as.Date(v3$td); ix3 <- match(td3, dates)
hi <- as.numeric(Hi(ohl)); lo <- as.numeric(Lo(ohl)); pv <- pmax((log(hi / lo))^2 / (4 * log(2)), 1e-7); pv <- ifelse(is.na(pv), rr^2, pv)
ew <- numeric(nn); ew[1] <- 1e-4; for (t in 2:nn) ew[t] <- 0.94 * ew[t - 1] + 0.06 * ifelse(is.na(rr[t]), 0, rr[t])^2
SIG <- list(); SIG[["Naive 5d (FHS)"]] <- sqrt(as.numeric(runMean(pv, 5))); SIG[["EWMA (FHS)"]] <- sqrt(ew)
mk <- function(nm) { s <- rep(NA_real_, nn); s[ix3] <- sqrt(v3$Fc[[nm]]); s }; SIG[["HAR-X (FHS)"]] <- mk("V4  HAR-X (+ VIX)"); SIG[["ML (FHS)"]] <- mk("V5  ML (+ technical & market inputs)")
# GARCH-sstd, expanding refit every 125 days (parameters only from data up to the refit date)
spec <- ugarchspec(variance.model = list(model = "gjrGARCH", garchOrder = c(1, 1)), mean.model = list(armaOrder = c(0, 0), include.mean = TRUE), distribution.model = "sstd")
rx <- xts(rr[-1], dates[-1]); g_sig <- rep(NA_real_, nn); g_mu <- rep(NA_real_, nn); g_sk <- rep(NA_real_, nn); g_sh <- rep(NA_real_, nn)
refits <- which(dates >= as.Date("2018-12-31"))[1]; refits <- seq(refits, nn - 1, by = 125)
for (j in seq_along(refits)) { i0 <- refits[j]; fit <- ugarchfit(spec, data = rx[index(rx) <= dates[i0]], solver = "hybrid"); cf <- coef(fit); sf <- spec; setfixed(sf) <- as.list(cf)
  s_all <- c(NA, as.numeric(sigma(ugarchfilter(sf, data = rx)))); i1 <- min(i0 + 125, nn - 1); u <- i0:i1; g_sig[u] <- s_all[u + 1]; g_mu[u] <- cf["mu"]; g_sk[u] <- cf["skew"]; g_sh[u] <- cf["shape"] }
SIG[["GARCH (FHS)"]] <- g_sig
# ---- VaR / ES series ----
ALPHA <- c(0.95, 0.99); VAR <- list(); ES <- list()
fhs <- function(sig, a) { v <- rep(NA_real_, nn); e <- v; z <- rr[-1] / sig[-nn]; zz <- c(NA, z)   # zz[s] = r[s] / sigma_{s|s-1}
  for (t in 2:(nn - 1)) { if (is.na(sig[t])) next; idx <- max(2, t - 499):t; zs <- zz[idx]; zs <- zs[!is.na(zs)]; if (length(zs) < 120) next; q <- quantile(zs, 1 - a, names = FALSE); v[t] <- -q * sig[t]; e[t] <- -mean(zs[zs <= q]) * sig[t] }; list(v = v, e = e) }
for (a in ALPHA) { key <- as.character(a); VAR[[key]] <- list(); ES[[key]]  <- list()
  for (m in names(SIG)) { o <- fhs(SIG[[m]], a); VAR[[key]][[m]] <- o$v; ES[[key]][[m]] <- o$e }
  vh <- rep(NA_real_, nn); for (t in 253:(nn - 1)) vh[t] <- -quantile(rr[(t - 251):t], 1 - a, names = FALSE); VAR[[key]][["Historical Sim. 252d"]] <- vh
  zq <- qnorm(a); VAR[[key]][["EWMA (Normal)"]] <- zq * sqrt(ew)
  vg <- rep(NA_real_, nn); ok <- !is.na(g_sig); vg[ok] <- -(g_mu[ok] + g_sig[ok] * mapply(function(sk, sh) qdist("sstd", 1 - a, mu = 0, sigma = 1, skew = sk, shape = sh), g_sk[ok], g_sh[ok])); VAR[[key]][["GARCH-sstd (parametric)"]] <- vg }
models <- names(VAR[["0.95"]]); nxt <- c(rr[-1], NA)
common <- Reduce(`&`, lapply(models, function(m) !is.na(VAR[["0.95"]][[m]]) & !is.na(VAR[["0.99"]][[m]]))) & !is.na(nxt) & dates >= as.Date("2018-12-31")
cat(sprintf("Evaluation window: %s -> %s (%d days); models: %d\n\n", dates[which(common)[1]], dates[tail(which(common), 1)], sum(common), length(models)))
kupiec <- function(x, nn_, p) { ll0 <- (nn_ - x) * log(1 - p) + x * log(p); ph <- x / nn_; ll1 <- if (x == 0 || x == nn_) 0 else (nn_ - x) * log(1 - ph) + x * log(ph); 1 - pchisq(-2 * (ll0 - ll1), 1) }
christ <- function(I) { n00 <- sum(I[-1] == 0 & I[-length(I)] == 0); n01 <- sum(I[-1] == 1 & I[-length(I)] == 0); n10 <- sum(I[-1] == 0 & I[-length(I)] == 1); n11 <- sum(I[-1] == 1 & I[-length(I)] == 1)
  p01 <- n01 / (n00 + n01); p11 <- if ((n10 + n11) > 0) n11 / (n10 + n11) else 0; p <- (n01 + n11) / (n00 + n01 + n10 + n11); lg <- function(x, y) ifelse(x == 0, 0, y * log(x))
  l0 <- (n00 + n10) * log(1 - p) + (n01 + n11) * log(p); l1 <- n00 * log(1 - p01) + lg(p01, n01) + n10 * log(1 - p11) + lg(p11, n11); 1 - pchisq(-2 * (l0 - l1), 1) }
pin <- function(loss_q, y, a) { u <- y - (-loss_q); mean((1 - a - (u < 0)) * u * -1) }   # pinball loss for the (1-a) quantile of returns
out <- list(); idx <- which(common)
for (a in ALPHA) { key <- as.character(a); p <- 1 - a
  for (m in models) { v <- VAR[[key]][[m]][idx]; y <- nxt[idx]; I <- as.integer(y < -v); x <- sum(I); nE <- length(I); e <- if (!is.null(ES[[key]][[m]])) ES[[key]][[m]][idx] else rep(NA, nE)
    esr <- if (any(I == 1) && !all(is.na(e))) mean(-y[I == 1]) / mean(e[I == 1]) else NA; q <- -v; pl <- mean(((y < q) - p) * (q - y)) # pinball loss of quantile q at level p
    w250 <- if (nE > 250) sapply(250:nE, function(k) sum(I[(k - 249):k])) else NA
    out[[length(out) + 1]] <- data.frame(Level = paste0(a * 100, "%"), Model = m, n = nE, Exceed = x, Rate_pct = round(x / nE * 100, 2), Target_pct = p * 100, Kupiec_p = round(kupiec(x, nE, p), 3), Indep_p = round(christ(I), 3), ES_ratio = round(esr, 2), Pinball_x1e4 = round(pl * 1e4, 3),
      MaxExceed250 = if (all(is.na(w250))) NA else max(w250), pct250_red = if (a == .99 && !all(is.na(w250))) round(mean(w250 >= 10) * 100, 1) else NA) } }
res <- do.call(rbind, out); options(width = 220); print(res[res$Level == "95%", ], row.names = FALSE); cat("\n"); print(res[res$Level == "99%", ], row.names = FALSE)
cat("\nReading guide: Rate should be ~5% (95%) / ~1% (99%). Kupiec_p > 0.05 = correct coverage; Indep_p > 0.05 = exceedances not clustered; ES_ratio ~ 1 = ES calibrated; lower Pinball = better quantile accuracy;\nMaxExceed250 / pct250_red: Basel traffic-light on 250-day windows at 99% (green <=4, yellow 5-9, red >=10).\n")
# by sub-period, 99% and 95% exceedance rates
per <- list(`2019-09..2023-12` = c("2018-12-31", "2023-12-31"), `W1 2024-05-23..2026-05-29` = c("2024-05-23", "2026-05-29"), `Pristine 2026-06..` = c("2026-06-01", "2026-12-31"))
tab <- do.call(rbind, lapply(names(per), function(pn) { k <- idx[dates[idx] >= as.Date(per[[pn]][1]) & dates[idx] <= as.Date(per[[pn]][2])]; do.call(rbind, lapply(models, function(m) data.frame(Period = pn, n = length(k), Model = m,
  Rate95 = round(mean(nxt[k] < -VAR[["0.95"]][[m]][k]) * 100, 1), Rate99 = round(mean(nxt[k] < -VAR[["0.99"]][[m]][k]) * 100, 1)))) }))
cat("\nExceedance rate (%) by period (targets 5.0 / 1.0):\n"); print(reshape(tab, idvar = c("Period", "n"), timevar = "Model", direction = "wide")[, 1:2], row.names = FALSE)
w <- reshape(tab[, c("Period", "Model", "Rate95")], idvar = "Model", timevar = "Period", direction = "wide"); w2 <- reshape(tab[, c("Period", "Model", "Rate99")], idvar = "Model", timevar = "Period", direction = "wide"); print(w, row.names = FALSE); print(w2, row.names = FALSE)
saveRDS(list(res = res, tab = tab, dates = dates[idx], VAR = lapply(VAR, function(l) lapply(l, function(v) v[idx])), y = nxt[idx]), file.path(RDIR, "results/13_var_es.rds"))
