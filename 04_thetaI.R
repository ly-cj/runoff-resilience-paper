# =============================================================
# 04_thetaI.R  几何方法2：移动方向 theta、强度 I
# =============================================================
# 本版改动（按老师意见）：
#   删除了"沿切线分解成气候分量、沿法向分解成下垫面分量"的做法。
#   理由：把切线方向认定为"气候影响"、法向认定为"下垫面影响"，
#   缺少充分依据，不宜作为归因结论。
#   因此这里只输出纯几何量：位移长度 I 与位移方向角 theta。
#
# 定义：
#   A = (DI1, EI1)  基准期
#   B = (DI2, EI2)  变化期
#   I     = |AB|                     位移长度
#   theta = atan2(dEI, dDI)          相对横轴的位移方向角（度）
#
# theta 的参考：默认不给参考线。若 cfg$use_tangent_ref = TRUE，
# 额外输出曲线在 A 点的切线角，仅作几何描述，不赋予气候或下垫面含义。

compute_thetaI <- function(dat, cfg) {
  dDI <- dat$DI2 - dat$DI1
  dEI <- dat$EI2 - dat$EI1

  dat$dDI <- dDI
  dat$dEI <- dEI

  # 强度与方向（纯几何）
  dat$I     <- sqrt(dDI^2 + dEI^2)
  dat$theta <- atan2(dEI, dDI) * 180 / pi

  # 可选：曲线在起点处的切线角，仅作几何参照
  if (isTRUE(cfg$use_tangent_ref)) {
    m <- dEI_dDI(dat$DI1, par_of(dat), cfg$curve)
    dat$slope_base <- m
    dat$theta_tangent <- atan2(m, 1) * 180 / pi
    dat$theta_minus_tangent <- dat$theta - dat$theta_tangent
  }

  # 分象限标记，便于分组统计（纯几何，不做归因解释）
  dat$quadrant <- ifelse(dDI >= 0 & dEI >= 0, "I 变干且蒸发比升",
                  ifelse(dDI >= 0 & dEI <  0, "II 变干且蒸发比降",
                  ifelse(dDI <  0 & dEI <  0, "III 变湿且蒸发比降",
                                              "IV 变湿且蒸发比升")))

  dat
}

# ---- 单点版：给定两点坐标与参数，直接算 I 和 theta ----
thetaI_point <- function(DI1, EI1, DI2, EI2) {
  dDI <- DI2 - DI1
  dEI <- EI2 - EI1
  list(dDI = dDI, dEI = dEI,
       I = sqrt(dDI^2 + dEI^2),
       theta = atan2(dEI, dDI) * 180 / pi)
}

msg("04_thetaI.R 已加载（已移除切线/法向归因分解）")
