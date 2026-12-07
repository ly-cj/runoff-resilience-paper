# =============================================================
# 07_resilience.R  把散指标收口成"抵抗力"与"恢复力"
# =============================================================
# 三层结构：
#   第一层  参考曲线（02_omega.R 已给出：每个流域一条期望曲线）
#   第二层  逐事件算韧性
#             D  扰动强度 = 气候迫使造成的期望位移
#             R  抵抗力   = 1 / (1 + 偏离的标准分)
#             tau 恢复时间 = 残差衰减到事件峰值 25% 的年数
#   第三层  流域汇总：每个流域一个 (R, tau)，据此分型
#
# 为什么抵抗力要标准化：
#   直接比较偏离量 d_evt 不公平。一个残差年际波动 0.03 的流域偏离 0.05
#   已经很异常，而一个波动 0.001 的流域偏离 0.05 属于剧烈异常。
#   用"偏离相当于自身正常波动的几倍"来度量，才能跨流域比较。
#
# 定义：
#   sd_pre   事件前窗口内年度残差的标准差
#   sd_ref   max(sd_pre, resid_floor)，防止极小声噪导致比值爆炸
#   D        期望位移 = f(DI_evt; par) - f(DI_pre; par)，带符号
#   dep_raw  |d_evt|，即扣掉基线偏移之后的净偏离
#   dep_z    dep_raw / sd_ref，无量纲
#   R        1 / (1 + dep_z)，取值 (0, 1]，越接近 1 越抗
#   D_z      |D| / sd_ref，扰动强度的标准化，用于检查 R 是否受强迫强度混淆

# ---- 第二层：逐事件算 R ----
compute_event_resistance <- function(series, ev, dat_par, cfg,
                                     pre_years = NULL) {
  if (is.null(ev) || !nrow(ev)) return(ev)
  pre_years <- pre_years %||% (cfg$resilience$pre_years %||% 10)
  floor_sd  <- cfg$resilience$resid_floor %||% 0.005

  out <- ev
  n <- nrow(out)
  out$sd_pre     <- NA_real_
  out$sd_ref     <- NA_real_
  out$D_expected <- NA_real_
  out$dep_raw    <- NA_real_
  out$dep_z      <- NA_real_
  out$R          <- NA_real_
  out$D_z        <- NA_real_

  par_tab <- par_of(dat_par)
  names(par_tab) <- as.character(dat_par$basin)

  for (i in seq_len(n)) {
    b <- as.character(out$basin[i])
    s0 <- series[as.character(series$basin) == b, , drop = FALSE]
    if (!nrow(s0)) next
    s0 <- s0[order(s0$year), , drop = FALSE]

    pre <- s0[s0$year < out$start_year[i] &
                s0$year >= out$start_year[i] - pre_years, , drop = FALSE]
    if (nrow(pre) < 3) next

    par <- par_tab[b]
    if (!is.finite(par)) next
    if (!is.finite(out$d_evt[i])) next

    sd_p <- stats::sd(pre$resid, na.rm = TRUE)
    sd_ref <- max(sd_p, floor_sd, na.rm = TRUE)

    D_exp <- EI_theory(out$DI_evt[i], par, cfg$curve) -
             EI_theory(out$DI_pre[i], par, cfg$curve)

    out$sd_pre[i]     <- sd_p
    out$sd_ref[i]     <- sd_ref
    out$D_expected[i] <- D_exp
    out$dep_raw[i]    <- abs(out$d_evt[i])
    out$dep_z[i]      <- out$dep_raw[i] / sd_ref
    out$R[i]          <- 1 / (1 + out$dep_z[i])
    out$D_z[i]        <- abs(D_exp) / sd_ref
  }
  out
}

# ---- 第三层：流域汇总 ----
# 多事件时取中位数，同时给出事件数与最严重的一次。
# 恢复时间只对"已恢复"的事件取中位；未恢复的单独统计，
# 否则会把"没恢复"误当成"恢复得快"，导致 tau 系统性偏小。
summarize_resilience <- function(ev, dat_par, cfg) {
  basins <- as.character(dat_par$basin)
  res <- data.frame(
    basin          = basins,
    n_events       = 0L,
    n_recovered    = 0L,
    censor_rate    = NA_real_,
    R_median       = NA_real_,
    R_worst        = NA_real_,
    dep_z_median   = NA_real_,
    D_z_median     = NA_real_,
    tau_median     = NA_real_,
    tau_max        = NA_real_,
    follow_up_med  = NA_real_,
    year_worst     = NA_integer_,
    stringsAsFactors = FALSE
  )
  if (is.null(ev) || !nrow(ev)) return(res)

  for (i in seq_along(basins)) {
    e <- ev[as.character(ev$basin) == basins[i], , drop = FALSE]
    if (!nrow(e)) next

    res$n_events[i] <- nrow(e)

    # 恢复情况
    if ("recovered" %in% names(e)) {
      res$n_recovered[i] <- sum(e$recovered, na.rm = TRUE)
      res$censor_rate[i] <- mean(!e$recovered, na.rm = TRUE)
    }
    if ("follow_up_years" %in% names(e) && any(is.finite(e$follow_up_years)))
      res$follow_up_med[i] <- stats::median(e$follow_up_years, na.rm = TRUE)

    # 抵抗力
    okR <- is.finite(e$R)
    if (any(okR)) {
      res$R_median[i]     <- stats::median(e$R[okR])
      res$R_worst[i]      <- min(e$R[okR])
      res$dep_z_median[i] <- stats::median(e$dep_z[okR])
      j <- which.min(e$R)
      res$year_worst[i]   <- e$start_year[j]
    }

    if (any(is.finite(e$D_z)))
      res$D_z_median[i] <- stats::median(e$D_z, na.rm = TRUE)

    # 恢复时间：只用真正恢复了的事件
    okT <- is.finite(e$recovery_time)
    if (any(okT)) {
      res$tau_median[i] <- stats::median(e$recovery_time[okT])
      res$tau_max[i]    <- max(e$recovery_time[okT])
    }
  }
  res
}

# ---- 分型：把 (R, tau) 平面切成四块 ----
classify_resilience <- function(res, cfg) {
  has <- is.finite(res$R_median) & is.finite(res$tau_median)
  res$class <- NA_character_
  if (sum(has) < 4) return(res)

  r_cut <- stats::median(res$R_median[has])
  t_cut <- stats::median(res$tau_median[has])

  cls <- ifelse(res$R_median >= r_cut & res$tau_median <= t_cut,
                "I 强抵抗·快恢复",
         ifelse(res$R_median >= r_cut & res$tau_median >  t_cut,
                "II 强抵抗·慢恢复",
         ifelse(res$R_median <  r_cut & res$tau_median <= t_cut,
                "III 弱抵抗·快恢复",
                "IV 弱抵抗·慢恢复")))
  res$class[has] <- cls[has]
  attr(res, "R_cut") <- r_cut
  attr(res, "tau_cut") <- t_cut
  res
}

# ---- 单流域的韧性小结（用于文字描述或表格）----
describe_resilience <- function(res_row) {
  if (!is.finite(res_row$R_median))
    return("无可用扰动事件，无法评估韧性")
  sprintf("事件 %d 次；抵抗力 R = %.3f（越接近 1 越抗）；恢复时间中位 %.1f 年；分型：%s",
          as.integer(res_row$n_events), res_row$R_median,
          ifelse(is.finite(res_row$tau_median), res_row$tau_median, NA),
          ifelse(is.na(res_row$class), "未分型", res_row$class))
}

msg("07_resilience.R 已加载")
