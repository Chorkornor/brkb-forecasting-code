# 30_nested_tuning.R — hyperparameter tuning experiment, rules in 30_TUNING_PROTOCOL.md (registered before the first run).
# Usage: Rscript 30_nested_tuning.R <task> <phase>    task = dir | ret | vol | clsB    phase = val | test
#   val : data truncated at 2018-12-31 (restart_val/common.R); every grid config is run walk-forward over 2015-01-02..2018-12-31; the best config per model is chosen by the
#         pre-registered metric (ties within 0.1% -> simplest). Output results/30_val_<task>.rds
#   test: full data (restart/common.R); the chosen config AND the original fixed config are run walk-forward from 2019-01-02 (same code). Output results/30_test_<task>.rds
# Features are built by the ORIGINAL code (02 lines 5-15, 03 lines 5-20, 10 lines 5-23), so inputs are identical to the main analysis.
args <- commandArgs(TRUE); TASK <- args[1]; PHASE <- args[2]; NTH <- 2
SRC <- "restart/"
source(if (PHASE == "val") "restart_val/common.R" else paste0(SRC, "common.R"))
suppressMessages({library(xgboost); library(ranger); library(nnet); library(rugarch)})
LOG <- function(...) { cat(format(Sys.time(), "%H:%M:%S"), sprintf(...), "\n"); flush.console() }
ev_lines <- function(f, a, b) { e <- new.env(); eval(parse(text = readLines(paste0(SRC, f))[a:b]), envir = e); e }
# ---------------- task setup ----------------
if (TASK %in% c("dir", "ret")) { e <- ev_lines("02_direction_ladder.R", 5, 15); DD <- e$F; FE <- e$MKT; n0 <- e$n0; nt <- e$nt; td <- e$td; PURGE <- 0
  if (TASK == "dir") { Y <- DD$y; TYPE <- "cls" } else { Y <- DD$r_next; TYPE <- "reg" }; MODELS <- c("xgb", "rf", "mlp")
} else if (TASK == "vol") { e <- ev_lines("03_volatility_ladder.R", 5, 20); DD <- e$D; FE <- e$INP_ML; n0 <- e$n0; nt <- e$nt; td <- e$td; PURGE <- 4; Y <- DD$y5; TYPE <- "reg"; MODELS <- c("xgb", "rf", "mlp")
} else if (TASK == "clsB") { e <- ev_lines("10_vol_regime.R", 5, 23); DD <- e$D; FE <- e$ALL; n0 <- e$n0; nt <- e$nt; td <- e$td; PURGE <- 4; Y <- DD$y; TYPE <- "cls"; MODELS <- c("xgb", "mlp") }
X <- as.matrix(DD[, FE]); p <- length(FE); yt <- Y[(n0 + 1):(n0 + nt)]
LOG("task %s phase %s | rows %d | history %d | forecast days %d (%s -> %s) | %d inputs", TASK, PHASE, nrow(DD), n0, nt, td[1], td[nt], p)
# ---------------- grids (registered) ----------------
LAM <- if (TASK == "clsB") 2 else 1
G <- list(xgb = do.call(rbind, lapply(c(2, 4, 6), function(d) data.frame(depth = d, eta = c(0.01, 0.05, 0.1), nrounds = c(600, 300, 150)))),
          rf = expand.grid(mtry = c(2, 4, 7, 10), node = c(5, 20, 50)), mlp = expand.grid(size = c(2, 5, 10), decay = c(0.01, 0.1, 1)))
DEF <- list(xgb = if (TASK == "clsB") data.frame(depth = 3, eta = 0.05, nrounds = 250) else data.frame(depth = 4, eta = 0.05, nrounds = 300),
            rf = data.frame(mtry = floor(sqrt(p)), node = 5), mlp = data.frame(size = 5, decay = 0.05))
for (m in names(G)) { G[[m]] <- unique(rbind(G[[m]], DEF[[m]])); rownames(G[[m]]) <- NULL }
cplx <- list(xgb = function(g) order(g$depth, g$nrounds), rf = function(g) order(-g$node, g$mtry), mlp = function(g) order(g$size, -g$decay))   # simplest first
# ---------------- one walk-forward run of one config ----------------
blocks <- seq(1, nt, by = 20)
trrows <- function(i) { tr <- 1:(n0 + i - 1 - PURGE); tr[!is.na(Y[tr])] }
wf <- function(model, g) { out <- numeric(nt)
  for (i in blocks) { tr <- trrows(i); k <- i:min(i + 19, nt); Xte <- X[n0 + k, , drop = FALSE]
    if (model == "xgb") { pr <- sapply(c(42, 123, 456), function(s) { set.seed(s)
        prm <- list(objective = if (TYPE == "cls") "binary:logistic" else "reg:squarederror", eta = g$eta, max_depth = g$depth, subsample = 0.8, colsample_bytree = 0.8, lambda = LAM, alpha = 0.1, nthread = NTH)
        m <- xgb.train(prm, xgb.DMatrix(X[tr, , drop = FALSE], label = Y[tr]), nrounds = g$nrounds, verbose = 0); predict(m, xgb.DMatrix(Xte)) })
    } else if (model == "rf") { d <- data.frame(y = Y[tr], X[tr, , drop = FALSE]); if (TYPE == "cls") d$y <- factor(d$y, levels = c(0, 1))
      pr <- sapply(c(42, 123, 456), function(s) { m <- ranger(y ~ ., data = d, probability = (TYPE == "cls"), num.trees = 300, mtry = min(g$mtry, p), min.node.size = g$node, seed = s, num.threads = NTH)
        pp <- predict(m, data.frame(Xte))$predictions; if (TYPE == "cls") pp[, "1"] else pp })
    } else { A <- X[tr, , drop = FALSE]; mu <- colMeans(A); sg <- apply(A, 2, sd); sg[sg == 0] <- 1; A <- scale(A, mu, sg); B <- scale(Xte, mu, sg); yy <- Y[tr]
      if (TYPE == "reg") { ym <- mean(yy); ys <- sd(yy); yy <- (yy - ym) / ys }
      pr <- sapply(1:3, function(s) { set.seed(s); m <- nnet(A, yy, size = g$size, decay = g$decay, maxit = 300, linout = (TYPE == "reg"), entropy = (TYPE == "cls"), trace = FALSE, MaxNWts = 10000); as.numeric(predict(m, B)) })
      if (TYPE == "reg") pr <- pr * ys + ym }
    out[k] <- rowMeans(matrix(pr, nrow = length(k))) }
  out }
# ---------------- metric (validation) ----------------
smear <- function(res) sapply(seq_along(res), function(i) { j <- (i - 5 - 249):(i - 5); j <- j[j >= 1]; if (i - 5 < 60) NA else mean(exp(res[j]), na.rm = TRUE) })
to_vol <- function(yh) exp(yh) * smear(yt - yh)
metric <- function(pred) { ok <- !is.na(yt)
  if (TASK %in% c("dir", "clsB")) { q <- pmin(pmax(pred, 1e-6), 1 - 1e-6); mean(-(yt * log(q) + (1 - yt) * log(1 - q))[ok]) }
  else if (TASK == "ret") mean((yt - pred)[ok]^2)
  else { RV <- DD$fwd5[(n0 + 1):(n0 + nt)]; f <- to_vol(pred); k <- ok & !is.na(RV) & !is.na(f); mean((RV / f - log(RV / f) - 1)[k]) } }
# ---------------- run ----------------
if (PHASE == "val") {
  RES <- list(); PRED <- list(); t0 <- Sys.time()
  for (m in MODELS) { g <- G[[m]]; sc <- numeric(nrow(g)); PRED[[m]] <- list()
    for (j in seq_len(nrow(g))) { tt <- Sys.time(); pr <- wf(m, g[j, ]); sc[j] <- metric(pr); PRED[[m]][[j]] <- pr
      LOG("%s %s config %d/%d [%s] metric %.6f (%.0fs)", TASK, m, j, nrow(g), paste(names(g), unlist(g[j, ]), collapse = " "), sc[j], as.numeric(difftime(Sys.time(), tt, units = "secs"))) }
    best <- min(sc); cand <- which(sc <= best * 1.001); oc <- cplx[[m]](g); pick <- oc[oc %in% cand][1]
    defj <- which(apply(g, 1, function(r) all(r == unlist(DEF[[m]]))))
    RES[[m]] <- list(grid = cbind(g, metric = sc), pick = pick, chosen = g[pick, ], default_row = defj, best_metric = best)
    LOG("%s %s CHOSEN [%s] metric %.6f | default metric %.6f", TASK, m, paste(names(g), unlist(g[pick, ]), collapse = " "), sc[pick], sc[defj]) }
  saveRDS(list(RES = RES, PRED = PRED, td = td, yt = yt, task = TASK), paste0(SRC, "results/30_val_", TASK, ".rds"))
  LOG("VAL DONE %s in %.1f min", TASK, as.numeric(difftime(Sys.time(), t0, units = "mins")))
} else {
  V <- readRDS(paste0(SRC, "results/30_val_", TASK, ".rds"))$RES; OUTP <- list(); t0 <- Sys.time()
  for (m in MODELS) { ch <- V[[m]]$chosen; df <- DEF[[m]]; same <- all(unlist(ch) == unlist(df))
    tt <- Sys.time(); p_def <- wf(m, df); LOG("%s %s fixed config done (%.0fs)", TASK, m, as.numeric(difftime(Sys.time(), tt, units = "secs")))
    p_tun <- if (same) p_def else { tt <- Sys.time(); z <- wf(m, ch); LOG("%s %s tuned config done (%.0fs)", TASK, m, as.numeric(difftime(Sys.time(), tt, units = "secs"))); z }
    OUTP[[m]] <- list(fixed = p_def, tuned = p_tun, chosen = ch, default = df, same = same) }
  extra <- if (TASK == "vol") list(RV = DD$fwd5[(n0 + 1):(n0 + nt)], vol_fixed = lapply(OUTP, function(o) to_vol(o$fixed)), vol_tuned = lapply(OUTP, function(o) to_vol(o$tuned))) else NULL
  saveRDS(list(P = OUTP, td = td, yt = yt, task = TASK, extra = extra), paste0(SRC, "results/30_test_", TASK, ".rds"))
  LOG("TEST DONE %s in %.1f min", TASK, as.numeric(difftime(Sys.time(), t0, units = "mins")))
}
