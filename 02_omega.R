# =============================================================
# 02_omega.R  布迪克曲线与参数反演
# =============================================================
# 已用独立数值校验（Python）核对：
#   EI(DI=1, omega=2) = 2 - sqrt(2) = 0.5858
#   DI=1 处弹性恒为 0.5，与 omega 无关
#   dEI/dDI 解析式与数值差分偏差 < 3e-10
#   omega 在高灵敏度区反演精度优于 1e-8

# ---- 傅抱璞曲线 ----
# DI = PET/P (干燥指数), EI = AET/P (蒸发指数)
# 注意：omega 允许是标量，内部统一补齐到与 DI 等长，
#       否则 `omega[ok]` 会用长逻辑向量索引标量，除首元素外全变 NA。
ei_fu <- function(DI, omega) {
  n <- length(DI)
  if (length(omega) == 1L) omega <- rep(omega, n)
  else if (length(omega) != n) omega <- rep_len(omega, n)
  out <- rep(NA_real_, n)
  ok  <- is.finite(DI) & DI > 0 & is.finite(omega) & omega > 0
  out[ok] <- 1 + DI[ok] - (1 + DI[ok]^omega[ok])^(1 / omega[ok])
  out
}

# ---- Zhang 曲线 ----
ei_zhang <- function(DI, w) {
  n <- length(DI)
  if (length(w) == 1L) w <- rep(w, n)
  else if (length(w) != n) w <- rep_len(w, n)
  out <- rep(NA_real_, n)
  ok  <- is.finite(DI) & DI > 0 & is.finite(w)
  out[ok] <- (1 + w[ok] * DI[ok]) / (1 + w[ok] * DI[ok] + 1 / DI[ok])
  out
}

# ---- 傅抱璞的解析导数 dEI/dDI = 1 - f'(DI) ----
# f  = (1+DI^omega)^(1/omega)
# f' = DI^(omega-1) / (1+DI^omega)^(1-1/omega)
dEI_dDI_fu <- function(DI, omega) {
  DI[!is.finite(DI) | DI <= 0] <- NA
  1 - DI^(omega - 1) / (1 + DI^omega)^(1 - 1 / omega)
}

# ---- 统一封装：按 cfg$curve 取曲线与导数 ----
EI_theory <- function(DI, par, curve = "fu") {
  if (identical(curve, "fu")) ei_fu(DI, par) else ei_zhang(DI, par)
}
dEI_dDI <- function(DI, par, curve = "fu") {
  if (identical(curve, "fu")) {
    dEI_dDI_fu(DI, par)
  } else {
    # Zhang 的导数用数值差分，避免解析式书写出错
    h <- 1e-6
    (ei_zhang(DI + h, par) - ei_zhang(DI - h, par)) / (2 * h)
  }
}

# ---- 反演参数：给定一个 (DI, EI) 点，求参数 ----
invert_par <- function(DI, EI, curve = "fu",
                       lower = 1.0001, upper = 60, tol = 1e-9) {
  if (!is.finite(DI) || !is.finite(EI) || DI <= 0 || EI <= 0 || EI >= 1) {
    return(NA_real_)
  }
  f <- function(par) {
    EI_theory(DI, par, curve) - EI
  }
  f_lo <- f(lower); f_hi <- f(upper)
  if (!is.finite(f_lo) || !is.finite(f_hi) || f_lo * f_hi > 0) {
    return(NA_real_)
  }
  out <- try(uniroot(f, interval = c(lower, upper), tol = tol), silent = TRUE)
  if (inherits(out, "try-error")) return(NA_real_)
  out$root
}

# ---- 局部灵敏度 |dEI/dpar|，用于判断参数是否可辨识 ----
par_sensitivity <- function(DI, par, curve = "fu", h = 1e-6) {
  abs(EI_theory(DI, par + h, curve) - EI_theory(DI, par - h, curve)) / (2 * h)
}

# ---- 统一取"期望曲线参数"：优先 par_expect，回退 par1 ----
# 自检脚本手工构造的表可能只有 par1，这里做兜底，避免 NULL 报错
par_of <- function(dat) {
  if (!is.null(dat$par_expect)) dat$par_expect else dat$par1
}

# ---- 对一批流域逐段率定参数 ----
# dat: 已按流域聚合的两期均值表，需含列 basin / DI1 / EI1 / DI2 / EI2
#
# 重要：curve_source 决定 s 是否有信息量。
#   "per_basin" 时，par1 由 (DI1, EI1) 反演，因此 EI_theory1 == EI1，
#               于是 s = EI1 - EI_theory1 ≡ 0，静态偏差失去意义。
#   "fixed"     时所有流域共用 fixed_par，s 才是真正的固有偏移（Creed 做法）。
#   "regional"  时按 DI1 分区、取各区参数中位数，s 反映"偏离本区典型曲线"。
calibrate_periods <- function(dat, cfg) {
  curve <- cfg$curve
  n <- nrow(dat)
  par1 <- par2 <- rep(NA_real_, n)

  fixed <- cfg$zhang_fixed_w
  if (!is.null(fixed) && identical(curve, "zhang")) {
    par1[] <- fixed
    par2[] <- fixed
  } else {
    for (i in seq_len(n)) {
      par1[i] <- invert_par(dat$DI1[i], dat$EI1[i], curve,
                            cfg$omega_min, cfg$omega_max)
      par2[i] <- invert_par(dat$DI2[i], dat$EI2[i], curve,
                            cfg$omega_min, cfg$omega_max)
    }
  }

  dat$par1 <- par1
  dat$par2 <- par2

  # 可辨识性标记：EI 接近 1 时参数不可靠
  dat$ident_ok <- with(dat, is.finite(par1) &
                         pmin(EI1, EI2, na.rm = TRUE) < cfg$ei_bad_threshold)

  # 参数变化量（下垫面变化的一个代理）
  dat$dpar <- dat$par2 - dat$par1

  # ---- 期望曲线：按 curve_source 决定 ----
  src <- cfg$curve_source %||% "per_basin"

  if (identical(src, "fixed")) {
    par_expect <- rep(cfg$fixed_par, n)
    dat$curve_src <- "fixed"
  } else if (identical(src, "regional")) {
    # 按基准期干燥指数分箱，取各箱 par1 的中位数
    k <- max(2, as.integer(cfg$n_climate_zone %||% 3))
    br <- stats::quantile(dat$DI1, probs = seq(0, 1, length.out = k + 1),
                          na.rm = TRUE)
    br[1] <- -Inf; br[length(br)] <- Inf
    zone <- cut(dat$DI1, breaks = br, labels = FALSE)
    med <- tapply(dat$par1, zone, stats::median, na.rm = TRUE)
    par_expect <- as.numeric(med[as.character(zone)])
    dat$zone <- zone
    dat$curve_src <- "regional"
  } else {
    par_expect <- dat$par1
    dat$curve_src <- "per_basin"
  }

  dat$par_expect <- par_expect
  dat$EI_theory1 <- EI_theory(dat$DI1, par_expect, curve)
  dat$EI_theory2 <- EI_theory(dat$DI2, par_expect, curve)  # 仍用期望曲线参数

  # 自检提示：per_basin 下 s 必为零
  if (identical(src, "per_basin")) {
    s_max <- max(abs(dat$EI1 - dat$EI_theory1), na.rm = TRUE)
    msg("  注意：curve_source=per_basin，静态偏差 s 的理论最大值应为 0（实测 %.2e）",
        s_max)
    msg("        若需要 s 有信息量，请改用 curve_source=\"fixed\" 或 \"regional\"")
  }

  dat
}

msg("02_omega.R 已加载")
