# =============================================================
# 03_sde.R  几何方法1：静态偏差 s、动态偏差 d、弹性 e
# =============================================================
# 对应文献：Creed et al. 2014 GCB；Helman et al. 2017 GCB；
#           Xue et al. 2021 AWR（在其基础上提出水文容忍度）
#
# 定义（以基线期率定的曲线为"期望曲线"）：
#   s = EI_obs,基准期 - EI_theory,基准期
#   d = (EI_obs,变化期 - EI_theory,变化期) - s
#   e = (max(DI) - min(DI)) / (max(resid) - min(resid))
#       其中 resid = EI_obs,年 - EI_theory,年（用基线参数算理论值）

# ---- 主函数：输入两期均值表（calibrate_periods 的输出）----
compute_sde <- function(dat, cfg) {

  # 静态偏差：基准期就有、与扰动无关的固有偏移
  dat$s <- dat$EI1 - dat$EI_theory1

  # 动态偏差：扣掉固有偏移之后，由扰动引起的新增偏离
  dat$d <- (dat$EI2 - dat$EI_theory2) - dat$s

  dat
}

# ---- 事件尺度的 sde ----
# 动机：两期均值法会把短事件稀释掉。若一年里只有两三年发生扰动，
#       它在五十年平均里几乎看不出来，d 会接近零，但不代表没扰动。
# 做法：以事件前的状态为参照，以该流域的期望曲线（基线参数）为准，
#       只算事件期间那几年的偏离。
compute_sde_event <- function(series, events, dat_par, cfg,
                              pre_years = 10) {
  if (is.null(events) || !nrow(events)) return(events)
  out <- events
  n <- nrow(out)

  out$DI_pre <- out$EI_pre <- out$DI_evt <- out$EI_evt <- NA_real_
  out$s_evt <- out$d_evt <- out$I_evt <- out$theta_evt <- NA_real_
  out$n_pre <- NA_integer_

  par_tab <- par_of(dat_par)
  names(par_tab) <- as.character(dat_par$basin)

  for (i in seq_len(n)) {
    b <- as.character(out$basin[i])
    s0 <- series[as.character(series$basin) == b, , drop = FALSE]
    s0 <- s0[order(s0$year), , drop = FALSE]
    if (!nrow(s0)) next

    pre <- s0[s0$year < out$start_year[i] &
                s0$year >= out$start_year[i] - pre_years, , drop = FALSE]
    evt <- s0[s0$year >= out$start_year[i] &
                s0$year <= out$end_year[i], , drop = FALSE]
    if (nrow(pre) < 3 || !nrow(evt)) next

    par <- par_tab[b]
    if (!is.finite(par)) next

    DI_pre <- mean(pre$DI, na.rm = TRUE); EI_pre <- mean(pre$EI, na.rm = TRUE)
    DI_evt <- mean(evt$DI, na.rm = TRUE); EI_evt <- mean(evt$EI, na.rm = TRUE)

    s_e <- EI_pre - EI_theory(DI_pre, par, cfg$curve)
    d_e <- (EI_evt - EI_theory(DI_evt, par, cfg$curve)) - s_e

    out$DI_pre[i] <- DI_pre;  out$EI_pre[i] <- EI_pre
    out$DI_evt[i] <- DI_evt;  out$EI_evt[i] <- EI_evt
    out$s_evt[i]  <- s_e
    out$d_evt[i]  <- d_e
    out$n_pre[i]  <- nrow(pre)

    tp <- thetaI_point(DI_pre, EI_pre, DI_evt, EI_evt)
    out$I_evt[i] <- tp$I
    out$theta_evt[i] <- tp$theta
  }

  # 抵抗力：偏离越小越强，用 -|d| 表示（越大越抵抗）
  out$resistance_evt <- -abs(out$d_evt)
  out
}

# ---- 弹性 e：需要年尺度序列 ----
# dat_annual: 长表，含 basin / year / DI / EI
# 做法：用基线参数逐流域算年度残差，再取极差比
compute_elasticity <- function(dat_annual, dat_par, cfg,
                               resid_win = NULL) {

  # resid_win=NULL 表示用全部年份；若给 c(1955,2008) 则只用变化期
  par_tab <- par_of(dat_par)         # 与 s、d 使用同一条期望曲线
  names(par_tab) <- as.character(dat_par$basin)

  e_val   <- rep(NA_real_, nrow(dat_par))
  n_used  <- rep(0L, nrow(dat_par))
  flag    <- rep("", nrow(dat_par))

  for (i in seq_len(nrow(dat_par))) {
    b <- as.character(dat_par$basin[i])
    sub <- dat_annual[as.character(dat_annual$basin) == b, , drop = FALSE]
    if (!is.null(resid_win)) {
      sub <- sub[sub$year >= resid_win[1] & sub$year <= resid_win[2], , drop = FALSE]
    }
    sub <- sub[is.finite(sub$DI) & is.finite(sub$EI), , drop = FALSE]
    n_used[i] <- nrow(sub)
    if (nrow(sub) < 5) { flag[i] <- "年数不足"; next }

    par <- par_tab[b]
    if (!is.finite(par)) { flag[i] <- "参数缺失"; next }

    resid <- sub$EI - EI_theory(sub$DI, par, cfg$curve)
    num <- max(sub$DI, na.rm = TRUE) - min(sub$DI, na.rm = TRUE)
    den <- max(resid,  na.rm = TRUE) - min(resid,  na.rm = TRUE)

    # 关键防护：分母趋零时 e 发散，Creed 原法未处理这一点
    if (!is.finite(den) || den < 1e-8) {
      e_val[i] <- NA_real_
      flag[i]  <- "残差极差为零"
    } else {
      e_val[i] <- num / den
      if (num < 1e-8) flag[i] <- "DI 无变化"
    }
  }

  dat_par$e <- e_val
  dat_par$e_n_years <- n_used
  dat_par$e_flag <- flag
  dat_par
}

# ---- 水文容忍度 psi（Xue et al. 2021 的思路）----
# psi = 理论应发生的 EI 变化量 / 实际发生的 EI 变化量
# psi > 1 表示实际变化小于理论预期，即抵抗住了
compute_tolerance <- function(dat) {
  dEI_theory <- dat$EI_theory2 - dat$EI_theory1
  dEI_obs    <- dat$EI2 - dat$EI1
  dat$psi <- ifelse(abs(dEI_obs) < 1e-8, NA_real_, dEI_theory / dEI_obs)
  dat
}

# ---- 稳健版弹性：用 Theil-Sen 斜率代替极差比 ----
# 改进动机：极差比对异常年份极敏感，且分母可趋零
compute_elasticity_robust <- function(dat_annual, dat_par, cfg) {
  out <- rep(NA_real_, nrow(dat_par))
  par_tab <- par_of(dat_par)         # 与 s、d 使用同一条期望曲线
  names(par_tab) <- as.character(dat_par$basin)

  for (i in seq_len(nrow(dat_par))) {
    b <- as.character(dat_par$basin[i])
    sub <- dat_annual[as.character(dat_annual$basin) == b, , drop = FALSE]
    sub <- sub[is.finite(sub$DI) & is.finite(sub$EI), , drop = FALSE]
    par <- par_tab[b]
    if (nrow(sub) < 10 || !is.finite(par)) next

    resid <- sub$EI - EI_theory(sub$DI, par, cfg$curve)
    # e_rob = 1 / |d resid / d DI|
    fit <- try(stats::lm(resid ~ sub$DI), silent = TRUE)
    if (inherits(fit, "try-error")) next
    slope <- unname(coef(fit)[2])
    if (is.finite(slope) && abs(slope) > 1e-10) out[i] <- 1 / abs(slope)
  }
  dat_par$e_robust <- out
  dat_par
}

msg("03_sde.R 已加载")
