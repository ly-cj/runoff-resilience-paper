# =============================================================
# 00_config.R  参数与路径配置（只需改这个文件）
# =============================================================
# 本版改动：
#   1. 删除"切线=气候、法向=下垫面"的分解，只保留纯几何指标
#   2. 数据按年尺度 P、PET、AET、R 四个量组织
#   3. 新增事件识别模块的配置

cfg <- list(

  # ---- 路径 ----
  data_file = file.path("data", "annual.csv"),
  out_dir   = "output",

  # ---- 数据列名（按你的实际文件改）----
  # 长表，每个流域每年一行；四个水文量都给全
  col = list(
    basin = "basin_id",   # 流域编号
    year  = "year",       # 年份
    P     = "P",          # 年降水 mm
    PET   = "PET",        # 年潜在蒸散 mm
    AET   = "AET",        # 年实际蒸散 mm
    R     = "R"           # 年径流 mm
  ),

  # ---- 理论曲线 ----
  # "fu"    : 傅抱璞，EI = 1 + DI - (1 + DI^omega)^(1/omega)，omega 须 > 1
  # "zhang" : Zhang 等，  EI = (1 + w*DI)/(1 + w*DI + 1/DI)
  curve = "fu",

  omega_min = 1.0001,
  omega_max = 60,
  zhang_fixed_w = NULL,      # 若 curve="zhang"，可固定 w（Creed 做法为 2）

  # ---- 期望曲线的来源（决定 s 是否有信息量）----
  # "per_basin" : 逐流域用基线期率定。注意此时 s ≡ 0
  # "fixed"     : 全部共用 fixed_par，s 才有信息量
  # "regional"  : 按干燥指数分区取参数中位数
  curve_source = "per_basin",
  fixed_par    = 2.0,
  n_climate_zone = 3,

  # ---- 时段划分 ----
  period1 = c(1901, 1954),
  period2 = c(1955, 2008),

  # ---- 质量控制 ----
  ei_bad_threshold = 0.99,      # EI 超过此值视为近水量极限，omega 不可辨识
  min_years_per_period = 10,
  balance_tol = 0.15,           # |P - AET - R| / P 超过此值给出警告（不剔除）

  # ---- 扰动事件识别 ----
  event = list(
    # source = "climate"  用气候水量收支（降水减潜在蒸散）做标准化
    # source = "residual" 用布迪克残差（实测蒸发指数减期望值）做标准化
    source = "climate",
    threshold = -1.0,      # 标准化后低于此值算扰动
    min_duration = 1,      # 事件最短年数
    std_period = NULL,     # NULL 表示用全部年份计算均值与标准差

    # 事件太多时的收敛规则：
    #   一个流域可能识别出很多小事件（噪声波动），
    #   按严重程度排序后只保留前 max_per_basin 个。
    #   设 Inf 表示全保留。
    max_per_basin = Inf,
    rank_by = "dep_z",     # 排序依据："dep_z"（偏离标准分）或 "min_idx"（指标最低值）

    recovery_tol = 0.25,   # 残差衰减到事件峰值幅度的 25% 以内算恢复
    recovery_years = 3,    # 连续满足多少年才算恢复

    # 恢复时间上限：超过此值视为"在观测期内未恢复"，
    # 不计入 tau，而是标记为删失（censored）。设 Inf 表示不设限。
    tau_cap = 50
  ),

  # ---- 方向角的参考线（默认关闭）----
  # 老师指出"取切线作气候方向"的依据不足，故默认不使用；
  # 打开后只输出几何角度，不在代码里赋予气候或下垫面含义。
  use_tangent_ref = FALSE,

  # ---- 韧性的收口参数 ----
  resilience = list(
    pre_years    = 10,     # 事件前参照窗口的年数
    resid_floor  = 0.005,  # 残差标准差的噪声下界，防止 dep_z 爆掉
    class_rule   = "median" # 分型切点：median 表示各用中位数
  ),

  # ---- 输出 ----
  save_csv = TRUE,
  make_plots = TRUE
)

if (!dir.exists(cfg$out_dir)) dir.create(cfg$out_dir, recursive = TRUE)

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a
msg <- function(...) cat(sprintf(...), "\n", sep = "")
