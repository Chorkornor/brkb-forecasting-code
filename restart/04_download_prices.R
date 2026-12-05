suppressMessages(library(quantmod)); RDIR <- "restart"
tk <- c("BRK-B", "AAPL", "AXP", "BAC", "KO", "SPY", "TLT")
px <- lapply(tk, function(t) Ad(suppressWarnings(getSymbols(t, from = "2000-01-01", to = "2026-10-02", src = "yahoo", auto.assign = FALSE)))); names(px) <- tk
P <- na.omit(do.call(merge, px)); colnames(P) <- tk; R <- diff(log(P))[-1]
saveRDS(R, file.path(RDIR, "data/returns7.rds")); cat(sprintf("returns7: %s -> %s | %d days | assets: %s\n", index(R)[1], tail(index(R), 1), nrow(R), paste(colnames(R), collapse = ", ")))
