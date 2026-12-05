# 30b_eval.R — evaluates the tuning experiment (30_nested_tuning.R) on the common test window 2019-09-25 -> 2026-09-23, with the tests registered in 30_TUNING_PROTOCOL.md.
# Also checks that the re-run FIXED configs reproduce the saved predictions of the main analysis (02/21/22/20).
SRC <- "restart/"; suppressMessages(library(jsonlite)); W0 <- as.Date("2019-09-25"); W1 <- as.Date("2026-09-23")
f2 <- function(x, d = 2) ifelse(is.na(x), "—", formatC(x, format = "f", digits = d)); f3 <- function(x) f2(x, 3); f4 <- function(x) f2(x, 4)
nw_dm <- function(d, lag = 0) { d <- d[!is.na(d)]; n_ <- length(d); mu <- mean(d); v <- mean((d - mu)^2); if (lag > 0) for (l in 1:lag) v <- v + 2 * (1 - l / (lag + 1)) * mean((d[(l + 1):n_] - mu) * (d[1:(n_ - l)] - mu)); z <- mu / sqrt(v / n_); c(d = mu, z = z, p = 2 * pnorm(-abs(z))) }
pt_test <- function(y, pr) { n_ <- length(y); py <- mean(y); px <- mean(pr); if (px %in% c(0, 1)) return(NA); P <- mean(pr == y); Ps <- py * px + (1 - py) * (1 - px); vP <- Ps * (1 - Ps) / n_; vPs <- ((2 * py - 1)^2 * px * (1 - px)) / n_ + ((2 * px - 1)^2 * py * (1 - py)) / n_ + 4 * py * px * (1 - py) * (1 - px) / n_^2; 1 - pnorm((P - Ps) / sqrt(vP - vPs)) }
auc <- function(s, y) { n1 <- sum(y == 1); n2 <- sum(y == 0); (sum(rank(s)[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n2) }
ll <- function(p, y) { q <- pmin(pmax(p, 1e-6), 1 - 1e-6); -(y * log(q) + (1 - y) * log(1 - q)) }
lab <- c(xgb = "XGBoost", rf = "Random Forest", mlp = "MLP"); cfg <- function(g) paste(paste(names(g), unlist(g)), collapse = ", ")
OUT <- list(); CMP <- list(); CHK <- list()
# ---------------- validation summary ----------------
vrow <- list(); for (tk in c("dir", "ret", "vol", "clsB")) { V <- readRDS(paste0(SRC, "results/30_val_", tk, ".rds"))$RES; for (m in names(V)) { g <- V[[m]]$grid; dj <- V[[m]]$default_row; pj <- V[[m]]$pick
  vrow[[length(vrow) + 1]] <- c(c(dir = "ทิศทาง", ret = "ผลตอบแทน", vol = "ความผันผวน", clsB = "ช่วงผันผวนสูง")[[tk]], lab[[m]], cfg(g[dj, setdiff(names(g), "metric")]), formatC(g$metric[dj], format = "g", digits = 5), cfg(g[pj, setdiff(names(g), "metric")]), formatC(g$metric[pj], format = "g", digits = 5), nrow(g)) } }
OUT$val <- rbind(c("งาน", "โมเดล", "ค่าเดิม", "ค่าวัด validation (เดิม)", "ค่าที่เลือก", "ค่าวัด validation (ที่เลือก)", "จำนวนชุดที่ลอง"), do.call(rbind, vrow))
# ---------------- direction ----------------
T <- readRDS(paste0(SRC, "results/30_test_dir.rds")); mk <- T$td >= W0 & T$td <= W1; y <- T$yt[mk]
x2 <- readRDS(paste0(SRC, "results/02_direction_ladder.rds")); R22 <- readRDS(paste0(SRC, "results/22_return_hybrid.rds"))
CHK$dir_xgb <- max(abs(T$P$xgb$fixed - (x2$scores[[grep("^R4", names(x2$scores))]] + .5))); CHK$dir_rf <- max(abs(T$P$rf$fixed - R22$p_rfcls))
rd <- list(c("ทายขึ้นทุกวัน", "—", f2(mean(y) * 100), "50.00", "—", "—", "—"))
for (m in names(T$P)) for (v in c("fixed", "tuned")) { p <- T$P[[m]][[v]][mk]; pr <- as.integer(p > .5); ba <- (mean(pr[y == 1] == 1) + mean(pr[y == 0] == 0)) / 2
  rd[[length(rd) + 1]] <- c(paste(lab[[m]], if (v == "fixed") "(ค่าเดิม)" else "(tune)"), if (v == "fixed") cfg(T$P[[m]]$default) else cfg(T$P[[m]]$chosen), f2(mean(pr == y) * 100), f2(ba * 100), f3(pt_test(y, pr)), f3(auc(p, y)), f4(mean(ll(p, y)))) }
for (m in names(T$P)) { o <- nw_dm(ll(T$P[[m]]$tuned[mk], y) - ll(T$P[[m]]$fixed[mk], y)); CMP[[length(CMP) + 1]] <- data.frame(task = "ทิศทาง", model = lab[[m]], metric = "log-loss", d = o["d"], p = if (T$P[[m]]$same) 1 else o["p"], same = T$P[[m]]$same) }
OUT$dir <- rbind(c("โมเดล", "ค่า hyperparameter", "DirAcc (%)", "Balanced Acc (%)", "PT p", "AUC", "log-loss"), do.call(rbind, rd)); OUT$n_dir <- sum(mk)
# ---------------- returns ----------------
T <- readRDS(paste0(SRC, "results/30_test_ret.rds")); mk <- T$td >= W0 & T$td <= W1; y <- T$yt[mk]; rmean <- R22$RH[["Expanding mean"]][mk]
CHK$ret_xgb <- max(abs(T$P$xgb$fixed - R22$RH[["XGBoost"]])); CHK$ret_rf <- max(abs(T$P$rf$fixed - R22$RH[["Random Forest"]])); CHK$ret_mlp <- max(abs(T$P$mlp$fixed - R22$RH[["MLP neural net"]]))
rr <- list(c("ค่าเฉลี่ยสะสม", "—", f4(sqrt(mean((y - rmean)^2)) * 100), "—"))
for (m in names(T$P)) for (v in c("fixed", "tuned")) { p <- T$P[[m]][[v]][mk]; o <- nw_dm((y - p)^2 - (y - rmean)^2)
  rr[[length(rr) + 1]] <- c(paste(lab[[m]], if (v == "fixed") "(ค่าเดิม)" else "(tune)"), if (v == "fixed") cfg(T$P[[m]]$default) else cfg(T$P[[m]]$chosen), f4(sqrt(mean((y - p)^2)) * 100), f3(o["p"])) }
for (m in names(T$P)) { o <- nw_dm((y - T$P[[m]]$tuned[mk])^2 - (y - T$P[[m]]$fixed[mk])^2); CMP[[length(CMP) + 1]] <- data.frame(task = "ผลตอบแทน", model = lab[[m]], metric = "squared error", d = o["d"], p = if (T$P[[m]]$same) 1 else o["p"], same = T$P[[m]]$same) }
OUT$ret <- rbind(c("โมเดล", "ค่า hyperparameter", "RMSE (%)", "p เทียบค่าเฉลี่ยสะสม (สองด้าน)"), do.call(rbind, rr))
# ---------------- volatility ----------------
T <- readRDS(paste0(SRC, "results/30_test_vol.rds")); R21 <- readRDS(paste0(SRC, "results/21_vol_gaps.rds")); stopifnot(all(as.Date(R21$td) == T$td))
RV <- T$extra$RV; hx <- R21$Fc[["HAR-X (+VIX)"]]; mk <- T$td >= W0 & T$td <= W1 & !is.na(RV) & is.finite(hx); for (m in names(T$P)) mk <- mk & is.finite(T$extra$vol_fixed[[m]]) & is.finite(T$extra$vol_tuned[[m]])
CHK$vol_xgb <- max(abs(T$extra$vol_fixed$xgb - R21$Fc[["XGBoost"]]) / R21$Fc[["XGBoost"]], na.rm = TRUE); CHK$vol_rf <- max(abs(T$extra$vol_fixed$rf - R21$Fc[["Random Forest"]]) / R21$Fc[["Random Forest"]], na.rm = TRUE); CHK$vol_mlp <- max(abs(T$extra$vol_fixed$mlp - R21$Fc[["MLP neural net"]]) / R21$Fc[["MLP neural net"]], na.rm = TRUE)
ql <- function(f) RV / f - log(RV / f) - 1; q0 <- mean(ql(hx)[mk]); rv <- list(c("HAR-X (อ้างอิง)", "—", f4(q0), "—"))
for (m in names(T$P)) for (v in c("fixed", "tuned")) { f <- T$extra[[paste0("vol_", v)]][[m]]; o <- nw_dm((ql(f) - ql(hx))[mk], 4)
  rv[[length(rv) + 1]] <- c(paste(lab[[m]], if (v == "fixed") "(ค่าเดิม)" else "(tune)"), if (v == "fixed") cfg(T$P[[m]]$default) else cfg(T$P[[m]]$chosen), f4(mean(ql(f)[mk])), f3(o["p"])) }
for (m in names(T$P)) { o <- nw_dm((ql(T$extra$vol_tuned[[m]]) - ql(T$extra$vol_fixed[[m]]))[mk], 4); CMP[[length(CMP) + 1]] <- data.frame(task = "ความผันผวน", model = lab[[m]], metric = "QLIKE", d = o["d"], p = if (T$P[[m]]$same) 1 else o["p"], same = T$P[[m]]$same) }
OUT$vol <- rbind(c("โมเดล", "ค่า hyperparameter", "QLIKE", "p เทียบ HAR-X (สองด้าน)"), do.call(rbind, rv)); OUT$n_vol <- sum(mk)
# ---------------- high-vol classifier (target B) ----------------
T <- readRDS(paste0(SRC, "results/30_test_clsB.rds")); S <- readRDS(paste0(SRC, "results/20_vol_f1.rds"))$B_high_vol_regime; stopifnot(all(as.Date(S$td) == T$td))
CHK$clsB_xgb <- max(abs(T$P$xgb$fixed - S$P[["XGBoost (all inputs)"]])); CHK$clsB_mlp <- max(abs(T$P$mlp$fixed - S$P[["MLP neural net (all inputs)"]]))
mk <- T$td >= W0 & T$td <= W1; y <- T$yt[mk]; rule <- as.integer(S$rule[mk]); nb <- length(y)
f1 <- function(tp, fp, fn) if (2 * tp + fp + fn == 0) 0 else 2 * tp / (2 * tp + fp + fn); macro <- function(y, p) (f1(sum(p == 1 & y == 1), sum(p == 1 & y == 0), sum(p == 0 & y == 1)) + f1(sum(p == 0 & y == 0), sum(p == 0 & y == 1), sum(p == 1 & y == 0))) / 2
set.seed(7); draws <- lapply(1:2000, function(b) { st <- sample(seq_len(nb - 20 + 1), ceiling(nb / 20), replace = TRUE); unlist(lapply(st, function(s) s:(s + 19)))[1:nb] })
ciF <- function(pr) { r <- sapply(draws, function(ii) macro(y[ii], pr[ii]) - macro(y[ii], rule[ii])); sprintf("%+.3f [%+.3f, %+.3f]", macro(y, pr) - macro(y, rule), quantile(r, .025), quantile(r, .975)) }
rc <- list(c("กฎง่ายๆ", "—", f3(macro(y, rule)), "—", sum(rule == 1 & y == 0), sum(rule == 0 & y == 1), "—", "—"))
for (m in names(T$P)) for (v in c("fixed", "tuned")) { p <- T$P[[m]][[v]][mk]; pr <- as.integer(p > .5)
  rc[[length(rc) + 1]] <- c(paste(lab[[m]], if (v == "fixed") "(ค่าเดิม)" else "(tune)"), if (v == "fixed") cfg(T$P[[m]]$default) else cfg(T$P[[m]]$chosen), f3(macro(y, pr)), ciF(pr), sum(pr == 1 & y == 0), sum(pr == 0 & y == 1), f3(auc(p, y)), f4(mean(ll(p, y)))) }
for (m in names(T$P)) { o <- nw_dm(ll(T$P[[m]]$tuned[mk], y) - ll(T$P[[m]]$fixed[mk], y), 4); CMP[[length(CMP) + 1]] <- data.frame(task = "ช่วงผันผวนสูง", model = lab[[m]], metric = "log-loss", d = o["d"], p = if (T$P[[m]]$same) 1 else o["p"], same = T$P[[m]]$same) }
OUT$clsB <- rbind(c("โมเดล", "ค่า hyperparameter", "Macro-F1", "ต่างจากกฎ [CI 95%]", "FP", "FN", "AUC", "log-loss"), do.call(rbind, rc)); OUT$n_clsB <- nb
# ---------------- tuned vs fixed, Holm ----------------
C <- do.call(rbind, CMP); C$p_holm <- p.adjust(C$p, "holm")
OUT$cmp <- rbind(c("งาน", "โมเดล", "ตัววัด", "ผลต่าง (tune − เดิม)", "p (DM สองด้าน)", "p (Holm)", "ผล"), do.call(rbind, lapply(seq_len(nrow(C)), function(i) c(C$task[i], C$model[i], C$metric[i], if (C$same[i]) "ค่าเดิมถูกเลือก" else formatC(C$d[i], format = "e", digits = 2), if (C$same[i]) "—" else f3(C$p[i]), if (C$same[i]) "—" else f3(C$p_holm[i]),
  if (C$same[i]) "ไม่เปลี่ยน" else if (C$p_holm[i] < .05) (if (C$d[i] < 0) "tune ดีกว่า" else "tune แย่กว่า") else "ไม่ต่างอย่างมีนัยสำคัญ"))))
OUT$check <- CHK; write_json(OUT, paste0(SRC, "results/30_tuning.json"), auto_unbox = TRUE, pretty = TRUE, na = "string")
cat("Reproduction check (max abs / rel diff of re-run FIXED vs saved main predictions; should be ~0):\n"); print(unlist(CHK))
for (nm in c("val", "dir", "ret", "vol", "clsB", "cmp")) { cat("\n#####", nm, "\n"); print(noquote(OUT[[nm]])) }; cat("Done\n")
