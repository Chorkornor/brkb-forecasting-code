# 20_vol_f1.R — advisor request (Oct 2026): F1 / precision / recall / confusion matrix for the VOLATILITY classifiers, plus an MLP as an extra model.
# Uses the saved walk-forward probabilities of 09_vol_classifier.R (target A: will next-5d vol exceed last-5d?) and 10_vol_regime.R (target B: will next-5d vol be ABOVE its 252d median = high-vol regime?).
# MLP = same recipe as 15_nn_mlp.R (nnet, 5 hidden units, decay 0.05, 300 iter, inputs standardised on the TRAINING window, refit every 20 days, purge 5 days, 3 starts averaged), same inputs as the XGBoost models (ALL). Threshold fixed at 0.5 in advance; other thresholds are reported only as a sensitivity table.
# POSITIVE class = "high volatility" (target B) / "volatility rises" (target A). False negative = the model said calm but volatility was high/rising (the costly miss for risk management).
suppressMessages(library(nnet)); SRC <- "restart_val/"
fit_nn <- function(Xtr, ytr, seeds = 1:3) { mu <- colMeans(Xtr); sg <- apply(Xtr, 2, sd); sg[sg == 0] <- 1; A <- scale(Xtr, mu, sg)
  list(mu = mu, sg = sg, models = lapply(seeds, function(s) { set.seed(s); nnet(A, ytr, size = 5, decay = 0.05, maxit = 300, linout = FALSE, entropy = TRUE, trace = FALSE, MaxNWts = 5000) })) }
pred_nn <- function(o, Xte) { B <- scale(Xte, o$mu, o$sg); rowMeans(do.call(cbind, lapply(o$models, function(m) as.numeric(predict(m, B))))) }
cm <- function(y, p) { TP <- sum(p == 1 & y == 1); FP <- sum(p == 1 & y == 0); FN <- sum(p == 0 & y == 1); TN <- sum(p == 0 & y == 0); c(TP = TP, FP = FP, FN = FN, TN = TN) }
f1 <- function(tp, fp, fn) if (2 * tp + fp + fn == 0) 0 else 2 * tp / (2 * tp + fp + fn)
mets <- function(y, p) { k <- cm(y, p); TP <- unname(k["TP"]); FP <- unname(k["FP"]); FN <- unname(k["FN"]); TN <- unname(k["TN"]); prec <- if (TP + FP > 0) TP / (TP + FP) else NA; rec <- TP / (TP + FN); spec <- TN / (TN + FP)
  F1p <- f1(TP, FP, FN); F1n <- f1(TN, FN, FP); mcc <- (TP * TN - FP * FN) / sqrt(as.numeric(TP + FP) * (TP + FN) * (TN + FP) * (TN + FN))
  c(TP = TP, FP = FP, FN = FN, TN = TN, Precision = prec, Recall = rec, Specificity = spec, F1_pos = F1p, F1_neg = F1n, MacroF1 = (F1p + F1n) / 2, BalAcc = (rec + spec) / 2, MCC = mcc, Acc = (TP + TN) / (TP + FP + FN + TN)) }
macro <- function(y, p) { k <- cm(y, p); (f1(k["TP"], k["FP"], k["FN"]) + f1(k["TN"], k["FN"], k["FP"])) / 2 }
OUT <- list()
for (tg in list(list(nm = "B_high_vol_regime", f = "10_vol_regime.R", last = 23, rds = "results/10_vol_regime.rds"), list(nm = "A_vol_rises_vs_last5d", f = "09_vol_classifier.R", last = 22, rds = "results/09_vol_classifier.rds"))) {
  cat("\n\n################", tg$nm, "################\n"); eval(parse(text = readLines(paste0(SRC, tg$f))[1:tg$last]), envir = globalenv())
  S <- readRDS(paste0(SRC, tg$rds)); stopifnot(all(S$yt == yt), length(S$yt) == nt); P <- S$P; names(P) <- c("XGBoost (all inputs)", "Logistic (3 core inputs)", "XGBoost (core + VIX)")
  cat("MLP walk-forward ...\n"); pm <- numeric(nt)
  for (i in seq(1, nt, by = 20)) { tr <- 1:(n0 + i - 5); o <- fit_nn(as.matrix(D[tr, ALL]), D$y[tr]); k <- i:min(i + 19, nt); pm[k] <- pred_nn(o, as.matrix(D[n0 + k, ALL, drop = FALSE])) }
  P[["MLP neural net (all inputs)"]] <- pm; rule <- S$rule
  preds <- c(list(`Always predict POSITIVE` = rep(1L, nt), `Simple rule (no model)` = as.integer(rule)), lapply(P, function(p) as.integer(p > 0.5)))
  tab <- do.call(rbind, lapply(names(preds), function(nm) data.frame(Model = nm, t(round(mets(yt, preds[[nm]]), 3)), check.names = FALSE)))
  cat(sprintf("\nTest %s -> %s, %d days; positive class = %.1f%% of days. Threshold 0.5.\n", td[1], td[nt], nt, mean(yt) * 100)); print(tab, row.names = FALSE)
  # paired block bootstrap (20-day blocks) of MacroF1 and Recall; difference vs the simple rule
  set.seed(7); B <- 2000; blk <- 20; boot <- function(fun) { r <- matrix(NA, B, length(preds)); for (b in seq_len(B)) { st <- sample(seq_len(nt - blk + 1), ceiling(nt / blk), replace = TRUE); ii <- unlist(lapply(st, function(s) s:(s + blk - 1)))[1:nt]; r[b, ] <- sapply(preds, function(p) fun(yt[ii], p[ii])) }; r }
  rb <- boot(macro); ci <- t(apply(rb, 2, quantile, c(.025, .975))); rr <- which(names(preds) == "Simple rule (no model)")
  dif <- sapply(seq_along(preds), function(j) { d <- rb[, j] - rb[, rr]; c(mean = mean(d), lo = quantile(d, .025), hi = quantile(d, .975)) })
  ct <- data.frame(Model = names(preds), MacroF1 = round(tab$MacroF1, 3), CI95 = sprintf("%.3f-%.3f", ci[, 1], ci[, 2]), Diff_vs_rule = sprintf("%+.3f [%+.3f, %+.3f]", dif[1, ], dif[2, ], dif[3, ]))
  cat("\nMacro-F1 with block-bootstrap CI, and paired difference vs the simple rule:\n"); print(ct, row.names = FALSE)
  # threshold sensitivity (post-hoc, NOT used for selection)
  sens <- do.call(rbind, lapply(c("Logistic (3 core inputs)", "MLP neural net (all inputs)", "XGBoost (all inputs)"), function(nm) do.call(rbind, lapply(c(.3, .4, .5, .6), function(th) { m <- mets(yt, as.integer(P[[nm]] > th)); data.frame(Model = nm, Threshold = th, Precision = round(unname(m["Precision"]), 3), Recall = round(unname(m["Recall"]), 3), F1_pos = round(unname(m["F1_pos"]), 3), FN = unname(m["FN"]), FP = unname(m["FP"])) }))))
  rownames(sens) <- NULL; cat("\nThreshold sensitivity (sensitivity only; threshold was fixed at 0.5 beforehand):\n"); print(sens, row.names = FALSE)
  AUCv <- sapply(P, function(p) { n1 <- sum(yt == 1); n2 <- sum(yt == 0); (sum(rank(p)[yt == 1]) - n1 * (n1 + 1) / 2) / (n1 * n2) }); cat("\nAUC:\n"); print(round(AUCv, 3))
  OUT[[tg$nm]] <- list(tab = tab, ct = ct, sens = sens, auc = AUCv, P = P, yt = yt, td = td, rule = rule)
}
saveRDS(OUT, paste0(SRC, "results/20_vol_f1.rds")); cat("\nDone.\n")
