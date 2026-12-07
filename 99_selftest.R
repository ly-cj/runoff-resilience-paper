# =============================================================
# 99_selftest.R  自检：用虚拟数据验证整条流水线
# =============================================================
# 本版设计：三组流域，各验一件事
#   A 组（无变化）：s 与 d 应接近零
#   B 组（持续性结构变化）：两期均值 d 应显著
#   C 组（短时扰动，两三年）：两期均值 d 会被稀释，
#        改用事件尺度 sde 才能捕捉 —— 这本身就是要验证的结论
# 运行：source("99_selftest.R")

source("00_config.R")
source("01_load.R")
source("02_omega.R")
source("03_sde.R")
source("04_thetaI.R")
source("06_events.R")
source("07_resilience.R")

set.seed(20261111)
cat("\n===== 自检开始 =====\n")

# ---------------------------------------------------------------
make_synth <- function(year0 = 1901, n_year = 100,
                       ev_idx = c(70, 71), rec_years = 3) {
  ann <- list(); truth <- list()
  for (i in 1:40) {
    grp <- if (i <= 15) "A" else if (i <= 30) "B" else "C"
    om  <- runif(1, 1.8, 3.4)
    t   <- seq_len(n_year)

    PET <- 800 * exp(rnorm(n_year, 0, 0.05))
    P   <- 1000 * exp(rnorm(n_year, 0, 0.10))

    om_t <- rep(om, n_year)
    if (grp == "B") {
      om_t[51:n_year] <- om * 1.15            # 后半段持续变化
    }
    if (grp == "C") {
      P[ev_idx] <- P[ev_idx] * 0.62            # 降水骤降
      om_t[ev_idx] <- om * 0.80                # 事件期参数下降
      for (k in seq_len(rec_years)) {          # 之后线性恢复
        j <- max(ev_idx) + k
        if (j <= n_year) om_t[j] <- om * (0.80 + 0.20 * k / rec_years)
      }
      if (max(ev_idx) + rec_years + 1 <= n_year)
        om_t[(max(ev_idx) + rec_years + 1):n_year] <- om
    }

    DI  <- PET / P
    EI  <- ei_fu(DI, om_t) + rnorm(n_year, 0, 0.006)
    EI  <- pmin(pmax(EI, 0.002), 0.998)
    AET <- EI * P
    R   <- P - AET

    ann[[i]] <- data.frame(
      basin = sprintf("B%02d", i), year = year0 + t - 1,
      P = P, PET = PET, AET = AET, R = R, DI = DI, EI = EI,
      stringsAsFactors = FALSE)
    truth[[i]] <- data.frame(
      basin = sprintf("B%02d", i), group = grp, omega_true = om,
      has_event = grp == "C",
      ev_start = if (grp == "C") year0 + min(ev_idx) - 1 else NA_integer_,
      ev_end   = if (grp == "C") year0 + max(ev_idx) - 1 else NA_integer_,
      stringsAsFactors = FALSE)
  }
  list(ann = do.call(rbind, ann), truth = do.call(rbind, truth))
}

syn <- make_synth(); ann <- syn$ann; truth <- syn$truth

# ---------------------------------------------------------------
cat("\n[测试1] 参数反演\n")
for (om in c(1.5, 2.0, 2.6, 3.5, 5.0)) for (di in c(0.5, 1.0, 2.0, 3.0)) {
  hat <- invert_par(di, ei_fu(di, om), "fu")
  if (!is.finite(hat) || abs(hat - om) > 1e-6)
    stop(sprintf("反演失败 DI=%.2f omega=%.2f -> %.4f", di, om, hat))
}
cat("  通过：20 个组合还原，误差 <1e-6\n")

cat("\n[测试2] 曲线已知值\n")
stopifnot(abs(ei_fu(1, 2) - (2 - sqrt(2))) < 1e-10)
stopifnot(abs(ei_zhang(1, 2) - 3 / 4) < 1e-10)
cat("  通过\n")

# ---------------------------------------------------------------
cfg_t <- cfg
cfg_t$period1 <- c(1901, 1950); cfg_t$period2 <- c(1951, 2000)
cfg_t$event$threshold <- -2.0

dat <- aggregate_periods(ann, cfg_t)
dat$par1 <- mapply(function(d, e) invert_par(d, e, cfg_t$curve), dat$DI1, dat$EI1)
dat$par_expect <- dat$par1
dat$EI_theory1 <- ei_fu(dat$DI1, dat$par1)
dat$EI_theory2 <- ei_fu(dat$DI2, dat$par1)
dat <- compute_sde(dat, cfg_t)

cat("\n[测试3] A 组（无变化）：s 与 d 应接近零\n")
dA <- dat[dat$basin %in% truth$basin[truth$group == "A"], ]
cat(sprintf("  流域 %d，s 中位 %+.4f，d 中位 %+.4f\n", nrow(dA),
            median(dA$s, na.rm = TRUE), median(dA$d, na.rm = TRUE)))
stopifnot(abs(median(dA$s, na.rm = TRUE)) < 0.01)
stopifnot(abs(median(dA$d, na.rm = TRUE)) < 0.01)
cat("  通过\n")

cat("\n[测试4] B 组（持续性结构变化）：d 应显著为正\n")
dB <- dat[dat$basin %in% truth$basin[truth$group == "B"], ]
cat(sprintf("  流域 %d，d 中位 %+.4f\n", nrow(dB), median(dB$d, na.rm = TRUE)))
stopifnot(median(dB$d, na.rm = TRUE) > 0.01)
cat("  通过\n")

cat("\n[测试5] C 组（短时扰动）：两期均值会稀释，事件尺度能捕捉\n")
dC <- dat[dat$basin %in% truth$basin[truth$group == "C"], ]
cat(sprintf("  C 组两期均值 d 中位 %+.4f（应接近零，被 50 年平均稀释）\n",
            median(dC$d, na.rm = TRUE)))
stopifnot(abs(median(dC$d, na.rm = TRUE)) < 0.01)
cat("  通过：确认短事件在两期均值里几乎看不出来\n")

# ---------------------------------------------------------------
cat("\n[测试6] 事件识别\n")
cfg_t$event$source <- "climate"
series <- build_event_series(ann, dat, cfg_t)
ev <- detect_events(series, cfg_t)
stopifnot(!is.null(ev))
cat(sprintf("  识别到事件 %d 个\n", nrow(ev)))

evC <- ev[ev$basin %in% truth$basin[truth$group == "C"], ]
stopifnot(nrow(evC) > 0)
ov <- evC$start_year <= max(truth$ev_end[truth$group == "C"], na.rm = TRUE) &
      evC$end_year   >= min(truth$ev_start[truth$group == "C"], na.rm = TRUE)
cat(sprintf("  C 组事件 %d 个，落在注入窗口内的 %d 个\n", nrow(evC), sum(ov)))
stopifnot(sum(ov) >= 1)
cat("  通过\n")

# ---------------------------------------------------------------
cat("\n[测试7] 事件尺度 sde：短扰动的偏离应被捕捉\n")
ev2 <- compute_sde_event(series, ev, dat, cfg_t)
evC2 <- ev2[ev2$basin %in% truth$basin[truth$group == "C"], ]
ok <- is.finite(evC2$d_evt)
cat(sprintf("  可用事件 %d 个，d_evt 中位 %+.4f，|d_evt| 中位 %.4f\n",
            sum(ok), median(evC2$d_evt[ok]), median(abs(evC2$d_evt[ok]))))
stopifnot(median(abs(evC2$d_evt[ok])) > 0.02)
cat("  通过：事件尺度的偏离明显大于两期均值\n")

cat("\n[测试8] 恢复时间\n")
ev3 <- recovery_time(series, ev2, cfg_t)
rt <- ev3$recovery_time[is.finite(ev3$recovery_time)]
stopifnot(length(rt) > 0)
cat(sprintf("  可用 %d 个，中位 %.1f 年，范围 %d-%d\n",
            length(rt), median(rt), min(rt), max(rt)))
stopifnot(all(rt >= 0)); stopifnot(median(rt) < 20)
cat("  通过\n")

# ---------------------------------------------------------------
cat("\n[测试9] 纯几何指标 I 与 theta\n")
p <- thetaI_point(1.0, 0.60, 1.4, 0.55)
stopifnot(abs(p$I - sqrt(0.4^2 + (-0.05)^2)) < 1e-12)
stopifnot(abs(p$theta - atan2(-0.05, 0.4) * 180 / pi) < 1e-12)
d2 <- compute_thetaI(dat, cfg_t)
stopifnot(all(is.finite(d2$I)))
stopifnot(!any(c("Ic", "Is", "share_structure", "share_climate") %in% names(d2)))
cat(sprintf("  I 中位 %.4f，theta 中位 %.2f 度\n",
            median(d2$I, na.rm = TRUE), median(d2$theta, na.rm = TRUE)))
cat("  通过：无分解字段\n")

cat("\n[测试10] 弹性 e 不产生 Inf\n")
e_t <- compute_elasticity(ann, dat, cfg_t)
cat(sprintf("  NA %d / %d，Inf: %s\n", sum(is.na(e_t$e)), nrow(e_t),
            any(is.infinite(e_t$e))))
stopifnot(!any(is.infinite(e_t$e)))
cat("  通过\n")

cat("\n[测试11] 水量平衡自洽\n")
be <- abs(ann$P - ann$AET - ann$R) / ann$P
stopifnot(max(be) < 1e-8)
cat(sprintf("  最大相对残差 %.2e\n", max(be)))
cat("  通过\n")

# ---------------------------------------------------------------
cat("\n[测试12] 抵抗力 R 的收口\n")
ev4 <- compute_event_resistance(series, ev3, dat, cfg_t)
okR <- is.finite(ev4$R)
stopifnot(sum(okR) > 0)
cat(sprintf("  R 范围 [%.4f, %.4f]，中位 %.4f，可用 %d 个\n",
            min(ev4$R[okR]), max(ev4$R[okR]), median(ev4$R[okR]), sum(okR)))
stopifnot(all(ev4$R[okR] > 0 & ev4$R[okR] <= 1))
cat("  通过：R 落在 (0,1]\n")

cat("\n[测试13] 扰动流域的抵抗力应低于无扰动流域\n")
res <- summarize_resilience(ev4, dat, cfg_t)
res <- classify_resilience(res, cfg_t)
rA <- res$R_median[res$basin %in% truth$basin[truth$group == "A"]]
rC <- res$R_median[res$basin %in% truth$basin[truth$group == "C"]]
cat(sprintf("  A 组 R 中位 %.3f（n=%d），C 组 R 中位 %.3f（n=%d）\n",
            median(rA, na.rm = TRUE), sum(is.finite(rA)),
            median(rC, na.rm = TRUE), sum(is.finite(rC))))
stopifnot(is.finite(median(rC, na.rm = TRUE)))
if (sum(is.finite(rA)) > 0)
  stopifnot(median(rC, na.rm = TRUE) < median(rA, na.rm = TRUE))
cat("  通过\n")

cat("\n[测试14] 分型结果\n")
tb <- table(res$class)
for (k in names(tb)) cat(sprintf("  %-20s %d\n", k, tb[[k]]))
stopifnot(sum(!is.na(res$class)) > 0)
cat("  通过\n")

cat("\n===== 自检全部通过 =====\n")
