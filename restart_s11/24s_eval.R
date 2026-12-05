# 24_common_window.R — re-evaluates every table of Chapter 4 on ONE common test window for ALL models (advisor/student decision, Oct 2026).
# Common window (by forecast/signal date): 2019-09-25 -> 2026-09-23 = intersection of the windows of the direction, volatility, regime-classifier, VaR and hybrid analyses.
# NO model is re-trained: all walk-forward forecasts are the saved ones (02/03/10/13/20/21/22 results); only the evaluation window changes.
# The one exception is the MLP direction classifier (its forecasts were never saved by 15_nn_mlp.R), which is re-run with the identical recipe.
SRC <- "restart_s11/"; W0 <- as.Date("2019-09-25"); W1 <- as.Date("2026-09-23")
suppressMessages({library(jsonlite); library(nnet)})
eval(parse(text = readLines(paste0(SRC, "02_direction_ladder.R"))[1:15]), envir = globalenv()); td_dir <- td; yt_dir <- yt; F_ <- F; n0_dir <- n0; nt_dir <- nt; MKT_ <- MKT
# ---- MLP direction classifier (identical recipe to 15_nn_mlp.R part a) ----
fit_nnc <- function(Xtr, ytr, seeds = 1:3) { mu <- colMeans(Xtr); sg <- apply(Xtr, 2, sd); sg[sg == 0] <- 1; A <- scale(Xtr, mu, sg); list(mu = mu, sg = sg, models = lapply(seeds, function(s) { set.seed(s); nnet(A, ytr, size = 5, decay = 0.05, maxit = 300, linout = FALSE, entropy = TRUE, trace = FALSE, MaxNWts = 5000) })) }
pred_nnc <- function(o, Xte) { B <- scale(Xte, o$mu, o$sg); rowMeans(sapply(o$models, function(m) as.numeric(predict(m, B)))) }
cat("MLP direction ...\n"); pdir <- numeric(nt_dir); for (i in seq(1, nt_dir, by = 20)) { tr <- 1:(n0_dir + i - 1); o <- fit_nnc(as.matrix(F_[tr, MKT_]), F_$y[tr]); k <- i:min(i + 19, nt_dir); pdir[k] <- pred_nnc(o, as.matrix(F_[n0_dir + k, MKT_, drop = FALSE])) }
x2 <- readRDS(paste0(SRC, "results/02_direction_ladder.rds")); R22 <- readRDS(paste0(SRC, "results/22_return_hybrid.rds")); R21 <- readRDS(paste0(SRC, "results/21_vol_gaps.rds")); O20 <- readRDS(paste0(SRC, "results/20_vol_f1.rds"))

stopifnot(all(as.Date(x2$td) == td_dir), all(as.Date(R22$td) == td_dir)); rn_dir <- R22$rn
OUT <- list(); f2 <- function(x, d = 2) ifelse(is.na(x), "—", formatC(x, format = "f", digits = d)); f3 <- function(x) f2(x, 3); f4 <- function(x) f2(x, 4)
auc <- function(s, y) { n1 <- sum(y == 1); n2 <- sum(y == 0); (sum(rank(s)[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n2) }
pt_test <- function(y, pr) { n_ <- length(y); py <- mean(y); px <- mean(pr); if (px %in% c(0, 1)) return(NA); P <- mean(pr == y); Ps <- py * px + (1 - py) * (1 - px); vP <- Ps * (1 - Ps) / n_; vPs <- ((2 * py - 1)^2 * px * (1 - px)) / n_ + ((2 * px - 1)^2 * py * (1 - py)) / n_ + 4 * py * px * (1 - py) * (1 - px) / n_^2; 1 - pnorm((P - Ps) / sqrt(vP - vPs)) }
nw_dm <- function(d, lag = 0) { d <- d[!is.na(d)]; n_ <- length(d); mu <- mean(d); v <- mean((d - mu)^2); if (lag > 0) for (l in 1:lag) v <- v + 2 * (1 - l / (lag + 1)) * mean((d[(l + 1):n_] - mu) * (d[1:(n_ - l)] - mu)); z <- mu / sqrt(v / n_); c(d = mu, z = z, p = pnorm(z), p2 = 2 * pnorm(-abs(z))) }
# ================= DIRECTION =================
md <- td_dir >= W0 & td_dir <= W1; y <- yt_dir[md]; nD <- sum(md); rnw <- rn_dir[md]; cat(sprintf("Direction window: %s -> %s, %d days, up-share %.2f%%\n", td_dir[md][1], tail(td_dir[md], 1), nD, mean(y) * 100))
sc <- x2$scores; nm2 <- names(sc); lab43 <- c("ทายขึ้นทุกวัน", "ทิศทางเดียวกับวันนี้ (momentum)", "ตรงข้ามกับวันนี้ (reversal)", "AR(5)", "ML: ผลตอบแทน 5 วันล่าสุด", "ML: + ตัวชี้วัดเทคนิค ปริมาณ ช่วงราคา", "ML: + VIX, SPY, yield 10 ปี", "Control: ML ด้วย label ที่สลับ")
t43 <- do.call(rbind, lapply(seq_along(nm2), function(i) { s <- sc[[i]][md]; pr <- as.integer(s > 0); h <- sum(pr == y); ci <- wil(h, nD); c(lab43[i], f2(h / nD * 100), sprintf("%.1f–%.1f", ci[1] * 100, ci[2] * 100), f3(binom.test(h, nD, .5)$p.value), if (length(unique(s)) > 1) f3(auc(s, y)) else "—") }))
OUT$t43 <- rbind(c("วิธี", "DirAcc (%)", "ช่วงความเชื่อมั่น 95%", "p เทียบ 50%", "AUC"), t43)
row44 <- function(lbl, s, const = FALSE) { pr <- as.integer(s > 0); tpr <- mean(pr[y == 1] == 1); tnr <- mean(pr[y == 0] == 0); c(lbl, f2(mean(pr == y) * 100), f2((tpr + tnr) / 2 * 100), f3(pt_test(y, pr)), if (const) "—" else f3(cor(s, rnw, method = "spearman")), if (const) "—" else f3(auc(s, y))) }
OUT$t44 <- rbind(c("โมเดล", "DirAcc (%)", "Balanced Acc (%)", "PT p", "IC", "AUC"), c("ทายขึ้นทุกวัน", f2(mean(y) * 100), "50.00", "—", "—", "—"), row44("XGBoost (R4)", sc[[7]][md]), row44("MLP", (pdir - 0.5)[md]), row44("Random Forest (ตัวจำแนก)", (R22$p_rfcls - 0.5)[md]), row44("Control: สลับ label", sc[[8]][md]))
# ================= RETURNS =================
RH <- R22$RH; rmean <- RH[["Expanding mean"]][md]; rn_ <- rnw; RHw <- lapply(RH, function(v) v[md])
lab45 <- c("No-change (r_hat = 0)" = "ไม่เปลี่ยนแปลง (r̂ = 0)", "Expanding mean" = "ค่าเฉลี่ยสะสม", "AR(5)" = "AR(5)", "ARIMA (AIC-chosen)" = "ARIMA(5,0,0)", "XGBoost" = "XGBoost", "Random Forest" = "Random Forest", "MLP neural net" = "MLP")
ord45 <- c("No-change (r_hat = 0)", "Expanding mean", "AR(5)", "ARIMA (AIC-chosen)", "Random Forest", "XGBoost", "MLP neural net")
t45 <- do.call(rbind, lapply(ord45, function(nm) { rh <- RHw[[nm]]; e <- rn_ - rh; dirok <- nm != "No-change (r_hat = 0)"; up <- as.integer(rh > 0); dmp <- if (nm == "Expanding mean") NA else nw_dm((rn_ - rh)^2 - (rn_ - rmean)^2)["p"]
  c(lab45[[nm]], f4(sqrt(mean(e^2)) * 100), f4(mean(abs(e)) * 100), f4(mean(abs(exp(rh - rn_) - 1)) * 100), paste0(f2((1 - sum(e^2) / sum((rn_ - rmean)^2)) * 100), "%"), if (dirok) f2(mean(up == y) * 100) else "—", if (dirok) f3(pt_test(y, up)) else "—", f3(dmp)) }))
OUT$t45 <- rbind(c("โมเดล", "RMSE (%)", "MAE (%)", "MAPE ราคา (%)", "R² นอกตัวอย่าง", "DirAcc (%)", "PT p", "p (ดีกว่าค่าเฉลี่ย)"), t45)
dmx <- function(a, b) nw_dm((rn_ - RHw[[a]])^2 - (rn_ - RHw[[b]])^2)["p"]; OUT$dm_ret <- c(rf_arima = dmx("Random Forest", "ARIMA (AIC-chosen)"), rf_xgb = dmx("Random Forest", "XGBoost"), xgb_arima = dmx("XGBoost", "ARIMA (AIC-chosen)"), mlp_arima = dmx("MLP neural net", "ARIMA (AIC-chosen)"))
rfcls <- R22$p_rfcls[md]; OUT$rf_cls <- c(DirAcc = mean((rfcls > .5) == y) * 100, AUC = auc(rfcls, y))
# ================= VOLATILITY =================
eval(parse(text = readLines(paste0(SRC, "03_volatility_ladder.R"))[1:20]), envir = globalenv()); sl <- (n0 + 1):N; td21 <- as.Date(R21$td); stopifnot(all(td21 == D$Date[sl]))
Fc <- R21$Fc; RV <- R21$RV; mv <- td21 >= W0 & td21 <= W1; ok <- mv & !is.na(RV); for (f in Fc) ok <- ok & is.finite(f) & f > 0; idx <- which(ok); ql <- function(f) RV / f - log(RV / f) - 1
m5t <- D$m5[sl]; med60 <- as.numeric(runMedian(D$m5, 60))[sl]; truth <- RV > m5t; no <- idx[seq(1, length(idx), by = 5)]
cat(sprintf("Volatility window: %s -> %s, %d days (%d non-overlapping blocks)\n", td21[idx[1]], td21[tail(idx, 1)], length(idx), length(no)))
q0 <- mean(ql(Fc[["Naive (last 5 days)"]])[idx]); lab46 <- c("Naive (last 5 days)" = "Naive (ค่าเฉลี่ย 5 วันล่าสุด)", "EWMA 0.94 (raw)" = "EWMA 0.94 (ดิบ)", "GJR-GARCH (raw)" = "GJR-GARCH (ดิบ)", "EGARCH (raw)" = "EGARCH (ดิบ)", "EWMA 0.94 (calibrated)" = "EWMA 0.94 (ปรับสเกล)", "GJR-GARCH (calibrated)" = "GJR-GARCH (ปรับสเกล)", "EGARCH (calibrated)" = "EGARCH (ปรับสเกล)", "HAR" = "HAR", "HAR-X (+VIX)" = "HAR-X (+VIX)", "XGBoost" = "XGBoost", "Random Forest" = "Random Forest", "MLP neural net" = "MLP")
t46 <- do.call(rbind, lapply(names(Fc), function(nm) { f <- Fc[[nm]]; qv <- mean(ql(f)[idx]); hit <- ((f > m5t)[no] == truth[no]); c(lab46[[nm]], f4(qv), sprintf("%+.1f", (1 - qv / q0) * 100), f3(mean(f[idx]) / mean(RV[idx])), f2(mean(hit) * 100, 1)) }))
rule_hit <- mean((as.integer(m5t < med60)[no] == truth[no])); OUT$t46 <- rbind(c("โมเดล", "QLIKE", "ดีกว่า naive (%)", "ค่าพยากรณ์เฉลี่ย / ค่าจริงเฉลี่ย", "ผันผวนจะสูงขึ้นไหม (%)"), t46, c("กฎง่ายๆ (ไม่ใช้โมเดล)", "—", "—", "—", f2(rule_hit * 100, 1)))
OUT$vol_n <- length(idx); OUT$vol_blocks <- length(no); OUT$vol_majority <- max(mean(truth[no]), 1 - mean(truth[no])) * 100
pairs <- list(c("XGBoost", "HAR-X (+VIX)"), c("Random Forest", "HAR-X (+VIX)"), c("MLP neural net", "HAR-X (+VIX)"), c("Random Forest", "XGBoost"), c("MLP neural net", "XGBoost"), c("HAR-X (+VIX)", "HAR"), c("EGARCH (calibrated)", "GJR-GARCH (calibrated)"), c("EGARCH (calibrated)", "HAR-X (+VIX)"), c("GJR-GARCH (calibrated)", "HAR-X (+VIX)"), c("HAR-X (+VIX)", "Naive (last 5 days)"), c("GJR-GARCH (calibrated)", "Naive (last 5 days)"), c("EGARCH (calibrated)", "Naive (last 5 days)"))
OUT$t47 <- rbind(c("โมเดล A", "โมเดล B", "ΔQLIKE", "z", "p (A ดีกว่า)", "p สองด้าน"), do.call(rbind, lapply(pairs, function(p) { o <- nw_dm((ql(Fc[[p[1]]]) - ql(Fc[[p[2]]]))[idx], 4); c(lab46[[p[1]]], lab46[[p[2]]], sprintf("%+.4f", o["d"]), sprintf("%.2f", o["z"]), f3(o["p"]), f3(o["p2"])) })))
wlog <- D$w; med252 <- as.numeric(runMedian(wlog, 252)); reg <- ifelse(wlog[sl] > med252[sl], "H", "C"); show <- c("Naive (last 5 days)", "EWMA 0.94 (calibrated)", "GJR-GARCH (calibrated)", "EGARCH (calibrated)", "HAR-X (+VIX)", "XGBoost", "Random Forest", "MLP neural net")
grp <- function(mask, lab) { m <- idx[mask[idx]]; c(lab, length(m), sapply(show[1:5], function(nm) f4(mean(ql(Fc[[nm]])[m]))), f4(mean(ql(Fc[["XGBoost"]])[m])), paste(f4(mean(ql(Fc[["Random Forest"]])[m])), "/", f4(mean(ql(Fc[["MLP neural net"]])[m])))) }
OUT$t48 <- rbind(c("ช่วง", "วัน", "Naive", "EWMA (ปรับ)", "GJR (ปรับ)", "EGARCH (ปรับ)", "HAR-X", "XGB", "RF / MLP"), grp(reg == "H", "ผันผวนสูง (ความแปรปรวน 5 วันสูงกว่ามัธยฐาน 252 วัน)"), grp(reg == "C", "สงบ"), grp(td21 >= as.Date("2020-02-15") & td21 <= as.Date("2020-06-30"), "COVID-19 (2563-02-15 ถึง 06-30)"), grp(td21 >= as.Date("2022-01-01") & td21 <= as.Date("2022-12-31"), "ตลาดหมี 2565"))
# ================= F1 / CLASSIFIERS =================
cm <- function(y, p) c(TP = sum(p == 1 & y == 1), FP = sum(p == 1 & y == 0), FN = sum(p == 0 & y == 1), TN = sum(p == 0 & y == 0)); f1 <- function(tp, fp, fn) if (2 * tp + fp + fn == 0) 0 else 2 * tp / (2 * tp + fp + fn)
mets <- function(y, p) { k <- cm(y, p); TP <- unname(k["TP"]); FP <- unname(k["FP"]); FN <- unname(k["FN"]); TN <- unname(k["TN"]); prec <- if (TP + FP > 0) TP / (TP + FP) else NA; rec <- TP / (TP + FN); F1p <- f1(TP, FP, FN); F1n <- f1(TN, FN, FP); mcc <- (TP * TN - FP * FN) / sqrt(as.numeric(TP + FP) * (TP + FN) * (TN + FP) * (TN + FN)); c(TP = TP, FP = FP, FN = FN, TN = TN, Precision = prec, Recall = rec, F1 = F1p, Macro = (F1p + F1n) / 2, MCC = mcc) }
macro <- function(y, p) { k <- cm(y, p); (f1(k["TP"], k["FP"], k["FN"]) + f1(k["TN"], k["FN"], k["FP"])) / 2 }
labc <- c("Always predict POSITIVE" = "ทายสูงทุกวัน", "Simple rule (no model)" = "กฎง่ายๆ (ไม่ใช้โมเดล)", "XGBoost (all inputs)" = "XGBoost (25 ตัวแปร)", "Logistic (3 core inputs)" = "Logistic (3 ตัวแปรหลัก)", "XGBoost (core + VIX)" = "XGBoost (หลัก + VIX)", "MLP neural net (all inputs)" = "MLP (25 ตัวแปร)")
clsres <- list(); set.seed(7)
for (tg in names(O20)) { S <- O20[[tg]]; tdc <- as.Date(S$td); mc <- tdc >= W0 & tdc <= W1; yc <- S$yt[mc]; nc <- sum(mc); P <- lapply(S$P, function(p) p[mc]); names(P) <- names(S$P)
  preds <- c(list(`Always predict POSITIVE` = rep(1L, nc), `Simple rule (no model)` = as.integer(S$rule[mc])), lapply(P, function(p) as.integer(p > 0.5))); cat(sprintf("%s window: %d days, positive %.1f%%\n", tg, nc, mean(yc) * 100))
  tab <- do.call(rbind, lapply(names(preds), function(nm) { m <- mets(yc, preds[[nm]]); a <- if (nm %in% names(P)) auc(P[[nm]], yc) else NA; c(labc[[nm]], formatC(m[1:4], format = "d", big.mark = ","), f3(m["Precision"]), f3(m["Recall"]), f3(m["F1"]), f3(m["Macro"]), f3(m["MCC"]), f3(a)) }))
  B <- 2000; blk <- 20; boot <- function(fun) { r <- matrix(NA, B, length(preds)); for (b in seq_len(B)) { st <- sample(seq_len(nc - blk + 1), ceiling(nc / blk), replace = TRUE); ii <- unlist(lapply(st, function(s) s:(s + blk - 1)))[1:nc]; r[b, ] <- sapply(preds, function(p) fun(yc[ii], p[ii])) }; r }
  rb <- boot(macro); ci <- t(apply(rb, 2, quantile, c(.025, .975))); rr <- which(names(preds) == "Simple rule (no model)"); dif <- sapply(seq_along(preds), function(j) { d <- rb[, j] - rb[, rr]; c(mean(d), quantile(d, .025), quantile(d, .975)) })
  mac <- sapply(preds, function(p) macro(yc, p)); ct <- do.call(rbind, lapply(seq_along(preds), function(j) c(labc[[names(preds)[j]]], f3(mac[j]), sprintf("%.3f–%.3f", ci[j, 1], ci[j, 2]), if (j == rr) "—" else sprintf("%+.3f [%+.3f, %+.3f]", mac[j] - mac[rr], dif[2, j] + 0, dif[3, j] + 0))))
  # note: the paired-difference CI is recomputed from the same bootstrap draws
  sens <- do.call(rbind, lapply(c("Logistic (3 core inputs)", "MLP neural net (all inputs)", "XGBoost (all inputs)"), function(nm) do.call(rbind, lapply(c(.3, .4, .5, .6), function(th) { m <- mets(yc, as.integer(P[[nm]] > th)); c(if (th == .3) labc[[nm]] else "", th, f3(m["Precision"]), f3(m["Recall"]), f3(m["F1"]), m["FN"], m["FP"]) }))))
  clsres[[tg]] <- list(tab = tab, ct = ct, sens = sens, n = nc, pos = mean(yc) * 100, from = as.character(tdc[mc][1]), to = as.character(tail(tdc[mc], 1))) }
OUT$cls <- clsres

write_json(OUT, paste0(SRC, "results/s11_common_window.json"), auto_unbox = TRUE, pretty = TRUE, na = "string"); saveRDS(OUT, paste0(SRC, "results/s11_common_window.rds"))
for (nm in c("t43", "t44", "t45", "t46", "t47", "t48")) { cat("\n#####", nm, "\n"); print(noquote(OUT[[nm]])) }; for (tg in names(clsres)) { cat("\n#####", tg, "\n"); print(noquote(clsres[[tg]]$tab)); print(noquote(clsres[[tg]]$ct)) }; cat("Done\n")
