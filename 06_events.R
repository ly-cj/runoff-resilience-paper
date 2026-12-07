# =============================================================
# 06_events.R  扰动事件的识别、筛选与恢复时间
# =============================================================
# 本文件解决三件事：
#   1. 把年尺度的观测量标准化，找出越过阈值的年份（build_event_series）
#   2. 连续年份合并成事件（detect_events）
#   3. 事件结束后残差衰减多久（recovery_time）
# 另有一个筛选函数（select_top_events），用于事件数量失控时收敛。
#
# 关键概念：删失（censoring）
#   如果事件结束后，到资料末尾残差仍未衰减到阈值内，说明"在观测期内没恢复"。
#   这种情况不能当作"恢复时间很长"，也不能直接丢掉——两者都会让结论偏快。
#   正确处理是标记 recovered = FALSE，并把 tau 记为缺失，
#   同时记录观测了多久（follow_up_years），作为 tau 的下界。
# =============================================================


# -------------------------------------------------------------
# standardize  把一个序列标准化
# -------------------------------------------------------------
# 作用：减去均值、除以标准差，使不同流域、不同量纲的指标可比较。
# 输入：x      数值向量
#       years  对应的年份，用于选出参照时段
#       ref    参照时段 c(start, end)；NULL 表示用全部年份
#       robust TRUE 时用中位数与绝对中位差，抗异常值
# 输出：与 x 等长的标准化序列；参照样本不足时返回全 NA
standardize <- function(x, years, ref = NULL, robust = FALSE) {
  use <- if (is.null(ref)) rep(TRUE, length(x)) else years >= ref[1] & years <= ref[2]
  base <- x[use & is.finite(x)]
  if (length(base) < 5) return(rep(NA_real_, length(x)))
  if (robust) {
    m <- stats::median(base, na.rm = TRUE)
    s <- stats::mad(base, na.rm = TRUE)
  } else {
    m <- mean(base, na.rm = TRUE)
    s <- stats::sd(base, na.rm = TRUE)
  }
  if (!is.finite(s) || s <= 0) return(rep(NA_real_, length(x)))
  (x - m) / s
}


# -------------------------------------------------------------
# build_event_series  构造逐流域的"事件识别序列"
# -------------------------------------------------------------
# 两种口径：
#   source = "climate"  指标 = 降水 − 潜在蒸散，衡量"这一年气候上有多缺水"，
#                       与流域自身状态无关，属于外强迫视角。
#   source = "residual" 指标 = 布迪克残差（实测蒸发指数 − 期望值），
#                       衡量"这一年流域偏离自身曲线多少"，属于几何视角。
# 输出每行一个流域一年，含 DI、EI、残差、原始指标、标准化指标。
build_event_series <- function(ann, dat_par, cfg) {
  src <- cfg$event$source %||% "climate"
  out <- list()

  for (i in seq_len(nrow(dat_par))) {
    b <- as.character(dat_par$basin[i])
    sub <- ann[as.character(ann$basin) == b, , drop = FALSE]
    sub <- sub[order(sub$year), , drop = FALSE]
    sub <- sub[is.finite(sub$DI) & is.finite(sub$EI), , drop = FALSE]
    if (nrow(sub) < 10) next

    # 用该流域的期望曲线算年度残差
    par <- par_of(dat_par)[i]
    resid <- sub$EI - EI_theory(sub$DI, par, cfg$curve)

    if (identical(src, "residual")) {
      idx_raw <- resid
    } else {
      idx_raw <- sub$P - sub$PET
    }
    idx_std <- standardize(idx_raw, sub$year, cfg$event$std_period)

    out[[b]] <- data.frame(
      basin   = b,
      year    = sub$year,
      DI      = sub$DI,
      EI      = sub$EI,
      resid   = resid,
      idx_raw = idx_raw,
      idx_std = idx_std,
      stringsAsFactors = FALSE
    )
  }
  if (!length(out)) return(NULL)
  do.call(rbind, out)
}


# -------------------------------------------------------------
# detect_events  阈值法识别事件
# -------------------------------------------------------------
# 规则：标准化指标 ≤ threshold 的年份判为扰动年；
#       连续扰动年合并为一个事件；事件年数 < min_duration 的丢弃。
# 注意：这一步不限制事件总数，收敛在 select_top_events 里做。
detect_events <- function(series, cfg) {
  if (is.null(series) || !nrow(series)) return(NULL)
  thr     <- cfg$event$threshold %||% -1.0
  min_dur <- cfg$event$min_duration %||% 1
  ev <- list()

  for (b in unique(series$basin)) {
    s <- series[series$basin == b, , drop = FALSE]
    s <- s[order(s$year), , drop = FALSE]

    hit <- is.finite(s$idx_std) & s$idx_std <= thr
    if (!any(hit)) next

    r     <- rle(hit)                       # 连续段压缩
    ends  <- cumsum(r$lengths)
    starts <- ends - r$lengths + 1

    for (k in which(r$values)) {
      a <- starts[k]; z <- ends[k]
      dur <- z - a + 1
      if (dur < min_dur) next

      seg <- s[a:z, , drop = FALSE]
      if (!any(is.finite(seg$resid))) next  # 防止 max()/min() 返回 -Inf

      ev[[length(ev) + 1]] <- data.frame(
        basin         = b,
        start_year    = s$year[a],
        end_year      = s$year[z],
        duration      = dur,
        min_idx       = min(seg$idx_std, na.rm = TRUE),
        mean_resid    = mean(seg$resid, na.rm = TRUE),
        max_abs_resid = max(abs(seg$resid), na.rm = TRUE),
        DI_event      = mean(seg$DI, na.rm = TRUE),
        EI_event      = mean(seg$EI, na.rm = TRUE),
        stringsAsFactors = FALSE
      )
    }
  }
  if (!length(ev)) return(NULL)
  do.call(rbind, ev)
}


# -------------------------------------------------------------
# recovery_time  事件后的恢复时间（含删失处理）
# -------------------------------------------------------------
# 定义：从事件结束算起，残差绝对值衰减到"事件期间峰值幅度"的 tol 比例以内，
#       并连续满足 need_yrs 年，记第一年为恢复年。
# 为什么用峰值比例而不是"回到事件前水平"：
#       事件前的残差基本是噪声，噪声很难再降一半，那样的判据几乎永远满足不了。
# 删失：若到资料末尾仍未满足，则 recovered = FALSE，tau 记为 NA，
#       另记 follow_up_years（事件后观测了几年），作为 tau 的下界。
# 上限：若算出的 tau 超过 cfg$event$tau_cap，同样按未恢复处理并标记 capped。
recovery_time <- function(series, events, cfg) {
  if (is.null(events) || !nrow(events)) return(events)

  tol_frac <- cfg$event$recovery_tol  %||% 0.25
  need_yrs <- cfg$event$recovery_years %||% 3
  tau_cap  <- cfg$event$tau_cap %||% Inf

  out <- events
  out$peak_abs_resid  <- NA_real_
  out$recovery_year   <- NA_integer_
  out$recovery_time   <- NA_real_
  out$follow_up_years <- NA_integer_
  out$recovered       <- FALSE      # 是否在观测期内成功判定恢复
  out$censored        <- TRUE       # 是否删失（未恢复或超上限）
  out$capped          <- FALSE      # 是否因超过 tau_cap 被判删失

  for (i in seq_len(nrow(out))) {
    b <- out$basin[i]
    s <- series[series$basin == b, , drop = FALSE]
    s <- s[order(s$year), , drop = FALSE]

    evt <- s[s$year >= out$start_year[i] & s$year <= out$end_year[i], ,
             drop = FALSE]
    if (!nrow(evt)) next

    peak <- max(abs(evt$resid), na.rm = TRUE)
    out$peak_abs_resid[i] <- peak
    if (!is.finite(peak) || peak < 1e-9) next

    post <- s[s$year > out$end_year[i], , drop = FALSE]
    if (!nrow(post)) next

    # 事件后观测了多少年（无论是否恢复都记下来）
    out$follow_up_years[i] <- max(post$year) - out$end_year[i]

    if (nrow(post) < need_yrs) next

    target <- peak * tol_frac
    ok <- abs(post$resid) <= target
    ok[is.na(ok)] <- FALSE

    hit <- NA_integer_
    for (j in seq_len(nrow(post) - need_yrs + 1)) {
      if (all(ok[j:(j + need_yrs - 1)])) { hit <- j; break }
    }
    if (is.na(hit)) next                  # 未恢复，保持删失

    tau <- post$year[hit] - out$end_year[i]
    if (is.finite(tau_cap) && tau > tau_cap) {
      out$capped[i] <- TRUE               # 超过上限，按未恢复处理
      next
    }
    out$recovery_year[i] <- post$year[hit]
    out$recovery_time[i] <- tau
    out$recovered[i]     <- TRUE
    out$censored[i]      <- FALSE
  }
  out
}


# -------------------------------------------------------------
# select_top_events  按严重程度收敛事件数量
# -------------------------------------------------------------
# 动机：阈值法会把噪声波动也识别成事件。一个流域可能出现十几条，
#       其中多数是小波动，会稀释真正的强扰动。
# 做法：在每个流域内部按严重程度排序，只保留前 max_per_basin 个。
#       rank_by = "dep_z"  按偏离标准分（需要先跑 compute_event_resistance）
#       rank_by = "min_idx" 按指标最低值（不需要额外步骤）
# 注意：设 cfg$event$max_per_basin = Inf 表示不筛选。
select_top_events <- function(ev, cfg) {
  if (is.null(ev) || !nrow(ev)) return(ev)
  n_max <- cfg$event$max_per_basin %||% Inf
  if (!is.finite(n_max)) return(ev)

  by <- cfg$event$rank_by %||% "dep_z"
  key <- if (identical(by, "min_idx") || !"dep_z" %in% names(ev)) {
    # 指标越低越严重，取负号变成"越大越严重"
    -ev$min_idx
  } else {
    ev$dep_z
  }

  keep <- logical(nrow(ev))
  for (b in unique(ev$basin)) {
    idx <- which(ev$basin == b)
    ord <- order(key[idx], decreasing = TRUE, na.last = TRUE)
    # NA 排在最后，属于资料不足的事件，直接丢掉
    ord <- ord[is.finite(key[idx][ord])]
    keep[idx[ord[seq_len(min(n_max, length(ord)))]]] <- TRUE
  }
  out <- ev[keep, , drop = FALSE]
  rownames(out) <- NULL
  msg("  事件筛选：按 %s 保留每流域前 %d 个，%d -> %d 条",
      by, as.integer(n_max), nrow(ev), nrow(out))
  out
}

msg("06_events.R 已加载")
