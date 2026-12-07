# =============================================================
# 01_load.R  读取数据、清洗、计算 DI/EI、两期聚合
# =============================================================
# 数据要求：年尺度长表，每行一个流域一年
#   必需列：basin, year, P, PET
#   AET 与 R 至少给一个；若只给 R，则 AET = P - R
#   若两个都给，AET 用给定值，R 用于水量平衡检查

load_annual <- function(cfg) {
  f <- cfg$data_file
  if (!file.exists(f)) {
    stop(sprintf("找不到数据文件：%s\n请把 cfg$data_file 改成实际路径。", f))
  }
  dat <- utils::read.csv(f, stringsAsFactors = FALSE, check.names = FALSE)

  need <- c(cfg$col$basin, cfg$col$year, cfg$col$P, cfg$col$PET)
  miss <- setdiff(need, names(dat))
  if (length(miss)) {
    stop(sprintf("数据缺少必需列：%s", paste(miss, collapse = ", ")))
  }

  std <- data.frame(
    basin = dat[[cfg$col$basin]],
    year  = as.integer(dat[[cfg$col$year]]),
    P     = as.numeric(dat[[cfg$col$P]]),
    PET   = as.numeric(dat[[cfg$col$PET]]),
    stringsAsFactors = FALSE
  )

  has_aet <- cfg$col$AET %in% names(dat)
  has_r   <- cfg$col$R %in% names(dat)
  if (!has_aet && !has_r) stop("AET 与 R 都没有，无法计算蒸发指数。")

  if (has_aet) {
    std$AET <- as.numeric(dat[[cfg$col$AET]])
    std$AET_src <- "given"
  }
  if (has_r) {
    std$R <- as.numeric(dat[[cfg$col$R]])
  }
  if (!has_aet) {
    std$AET <- std$P - std$R
    std$AET_src <- "P_minus_R"
  }

  # 派生量
  std$DI <- ifelse(std$P > 0, std$PET / std$P, NA_real_)
  std$EI <- ifelse(std$P > 0, std$AET / std$P, NA_real_)

  # 水量平衡残差（只做诊断，不剔除）
  if (!is.null(std$R)) {
    std$balance_err <- ifelse(std$P > 0,
                              (std$P - std$AET - std$R) / std$P, NA_real_)
  }

  # 清洗
  bad <- !is.finite(std$P) | !is.finite(std$PET) | !is.finite(std$AET) |
    std$P <= 0 | std$PET <= 0 | std$AET < 0 |
    std$EI <= 0 | std$EI >= 1.5 | std$DI <= 0
  n0 <- nrow(std)
  std <- std[!bad, , drop = FALSE]
  msg("01_load.R: 原始 %d 行，清洗后 %d 行（剔除 %d）", n0, nrow(std), n0 - nrow(std))

  # 平衡诊断
  if (!is.null(std$balance_err)) {
    be <- abs(std$balance_err)
    n_bad <- sum(be > cfg$balance_tol, na.rm = TRUE)
    msg("01_load.R: 水量平衡残差中位 %.3f，超过 %.0f%% 的行 %d 条（保留，仅提示）",
        stats::median(be, na.rm = TRUE), cfg$balance_tol * 100, n_bad)
  }
  std
}

# ---- 两期聚合 ----
aggregate_periods <- function(dat, cfg) {
  p1 <- cfg$period1; p2 <- cfg$period2

  agg <- function(lo, hi, tag) {
    sub <- dat[dat$year >= lo & dat$year <= hi, , drop = FALSE]
    if (!nrow(sub)) return(NULL)
    out <- do.call(rbind, lapply(split(sub, sub$basin), function(g) {
      data.frame(
        basin  = g$basin[1],
        DI     = mean(g$DI,  na.rm = TRUE),
        EI     = mean(g$EI,  na.rm = TRUE),
        P      = mean(g$P,   na.rm = TRUE),
        PET    = mean(g$PET, na.rm = TRUE),
        AET    = mean(g$AET, na.rm = TRUE),
        n_year = nrow(g),
        stringsAsFactors = FALSE
      )
    }))
    names(out)[2:6] <- paste0(c("DI", "EI", "P", "PET", "AET"), tag)
    names(out)[7]   <- paste0("n", tag)
    out
  }

  a1 <- agg(p1[1], p1[2], "1")
  a2 <- agg(p2[1], p2[2], "2")
  if (is.null(a1) || is.null(a2)) stop("某一段没有数据，检查 cfg$period1 / period2")

  out <- merge(a1, a2, by = "basin")
  out <- out[out$n1 >= cfg$min_years_per_period &
               out$n2 >= cfg$min_years_per_period, , drop = FALSE]
  msg("01_load.R: 两期都合格的流域 %d 个", nrow(out))
  out
}

msg("01_load.R 已加载")
