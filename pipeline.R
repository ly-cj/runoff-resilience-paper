# =============================================================
# pipeline.R  主流程函数（run_all.R 与 run_demo.R 共用）
# =============================================================
# 调用前需已 source 各模块：
#   00_config.R 01_load.R 02_omega.R 03_sde.R 04_thetaI.R
#   06_events.R 07_resilience.R 05_plots.R（若需要画图）
# cfg 由调用方提供，可以是修改过的副本。

run_pipeline <- function(cfg) {

  cat("\n===== 开始运行 =====\n")

  # 1. 读数据并做两期聚合
  ann <- load_annual(cfg)
  dat <- aggregate_periods(ann, cfg)

  # 2. 率定期望曲线
  dat <- calibrate_periods(dat, cfg)
  msg("率定完成：成功 %d / %d；可辨识 %d",
      sum(is.finite(dat$par1)), nrow(dat), sum(dat$ident_ok))

  # 3. 几何方法1：s、d、e（两期尺度）
  dat <- compute_sde(dat, cfg)
  dat <- compute_elasticity(ann, dat, cfg)
  dat <- compute_elasticity_robust(ann, dat, cfg)
  dat <- compute_tolerance(dat)

  # 4. 几何方法2：I、theta（纯几何，不做分解）
  dat <- compute_thetaI(dat, cfg)

  # 5. 扰动事件识别
  series <- build_event_series(ann, dat, cfg)
  ev <- detect_events(series, cfg)
  msg("识别到扰动事件 %d 个", if (is.null(ev)) 0 else nrow(ev))

  # 6. 事件尺度：偏离与恢复时间
  res_basin <- NULL
  if (!is.null(ev)) {
    ev <- compute_sde_event(series, ev, dat, cfg)
    ev <- recovery_time(series, ev, cfg)

    # 7. 收口成抵抗力与恢复力
    ev <- compute_event_resistance(series, ev, dat, cfg)

    # 事件太多时按严重程度收敛
    ev <- select_top_events(ev, cfg)

    res_basin <- summarize_resilience(ev, dat, cfg)
    res_basin <- classify_resilience(res_basin, cfg)
    msg("可评估韧性的流域 %d / %d",
        sum(is.finite(res_basin$R_median)), nrow(res_basin))

    # 删失情况必须报告，否则 tau 会系统性偏小
    if ("recovered" %in% names(ev)) {
      msg("恢复判定：已恢复 %d 条，删失 %d 条（占 %.1f%%）",
          sum(ev$recovered, na.rm = TRUE),
          sum(!ev$recovered, na.rm = TRUE),
          100 * mean(!ev$recovered, na.rm = TRUE))
    }
  }

  # 8. 输出
  if (isTRUE(cfg$save_csv)) {
    f1 <- file.path(cfg$out_dir, "basin_indices.csv")
    utils::write.csv(dat, f1, row.names = FALSE, fileEncoding = "UTF-8")
    msg("已写入 %s", f1)
    if (!is.null(ev)) {
      f2 <- file.path(cfg$out_dir, "resilience_events.csv")
      utils::write.csv(ev, f2, row.names = FALSE, fileEncoding = "UTF-8")
      msg("已写入 %s", f2)
      f3 <- file.path(cfg$out_dir, "resilience_basin.csv")
      utils::write.csv(res_basin, f3, row.names = FALSE, fileEncoding = "UTF-8")
      msg("已写入 %s", f3)
    }
  }

  # 9. 汇总
  cat("\n---- 流域尺度几何指标 ----\n")
  for (v in c("s", "d", "e", "e_robust", "psi", "I", "theta")) {
    if (v %in% names(dat)) {
      x <- dat[[v]]
      cat(sprintf("  %-10s 中位 %+8.4f  四分位 [%+8.4f, %+8.4f]  NA %d\n",
                  v, stats::median(x, na.rm = TRUE),
                  stats::quantile(x, .25, na.rm = TRUE),
                  stats::quantile(x, .75, na.rm = TRUE),
                  sum(!is.finite(x))))
    }
  }
  if (!is.null(ev)) {
    cat("\n---- 事件尺度 ----\n")
    for (v in c("duration", "min_idx", "D_expected", "dep_z", "R",
                "recovery_time")) {
      if (v %in% names(ev)) {
        x <- ev[[v]]
        cat(sprintf("  %-14s 中位 %+8.4f  NA %d\n",
                    v, stats::median(x, na.rm = TRUE), sum(!is.finite(x))))
      }
    }
    cat("\n---- 韧性分型 ----\n")
    tb <- table(res_basin$class, useNA = "ifany")
    for (k in seq_along(tb)) {
      cat(sprintf("  %-18s %d 个流域\n",
                  ifelse(is.na(names(tb)[k]), "（未分型）", names(tb)[k]),
                  as.integer(tb[k])))
    }
  }

  # 10. 图
  if (isTRUE(cfg$make_plots)) {
    cat("\n---- 出图 ----\n")
    plot_budyko_space(dat, cfg)
    plot_d_e(dat, cfg)
    plot_I_theta(dat, cfg)
    if (!is.null(res_basin)) plot_resilience_plane(res_basin, cfg)
    if (!is.null(ev)) {
      plot_event_recovery(ev, cfg)
      b1 <- as.character(ev$basin[1])
      plot_basin_series(series, ev, b1, cfg)
    }
  }

  cat("\n===== 完成 =====\n")
  invisible(list(dat = dat, events = ev, basin = res_basin,
                 series = series, ann = ann))
}
