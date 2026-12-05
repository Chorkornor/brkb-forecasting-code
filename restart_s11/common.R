# common.R — loads the raw data used by every step of the "restart from zero" analysis
suppressMessages({library(xts); library(quantmod); library(TTR)})
RDIR <- "restart_s11"
ohl  <- readRDS(file.path(RDIR, "data/ohlcv_brk_aapl_vix.rds"))$brk          # BRK-B daily OHLCV + adjusted close (to 2026-09-30)
extra <- readRDS(file.path(RDIR, "data/extra_series.rds"))                     # VIX, SPY, TLT, ... levels
dates <- as.Date(index(ohl)); n <- length(dates)
adj <- as.numeric(Ad(ohl)); r <- c(NA, diff(log(adj)))                          # daily log return r[t]
lvl <- function(nm) { z <- zoo::na.locf(merge(xts(rep(NA, n), dates), extra[[nm]])[, 2], maxgap = 3, na.rm = FALSE); as.numeric(z[dates]) }
TEST_FROM <- as.Date("2019-01-02")                                              # everything before this is training history only
wil <- function(h, nn, z = 1.96) { p <- h/nn; d <- 1 + z^2/nn; c((p + z^2/(2*nn) - z*sqrt(p*(1-p)/nn + z^2/(4*nn^2)))/d, (p + z^2/(2*nn) + z*sqrt(p*(1-p)/nn + z^2/(4*nn^2)))/d) }

# ---- SENSITIVITY VERSION: every market-based feature is NA before 2011-01-03 (VIX9D start), so all tasks/models train only on rows from 2011-01-03 on (same test window as the main run) ----
START_S11 <- as.Date("2011-01-03"); lvl_orig <- lvl; lvl <- function(nm) { v <- lvl_orig(nm); v[dates < START_S11] <- NA; v }
