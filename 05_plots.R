# =============================================================
# 05_plots.R  出图（已移除"结构主导度"图，因为该图依赖已删除的分解）
# =============================================================
has_gg <- requireNamespace("ggplot2", quietly = TRUE)

# ---- 图1：布迪克平面上的状态与位移 ----
plot_budyko_space <- function(dat, cfg, fname = "fig1_budyko_space.png") {
  p <- file.path(cfg$out_dir, fname)
  xmax <- max(c(dat$DI1, dat$DI2), na.rm = TRUE) * 1.05
  DIg <- seq(0.1, xmax, length.out = 200)
  pg <- stats::median(par_of(dat), na.rm = TRUE)

  if (has_gg) {
    base_df <- data.frame(DI = DIg, EI = EI_theory(DIg, pg, cfg$curve))
    g <- ggplot2::ggplot() +
      ggplot2::geom_line(data = base_df, ggplot2::aes(DI, EI),
                         colour = "grey40", linewidth = 1) +
      ggplot2::geom_segment(data = dat,
                            ggplot2::aes(x = DI1, y = EI1, xend = DI2, yend = EI2),
                            arrow = ggplot2::arrow(length = grid::unit(0.12, "cm")),
                            colour = "grey65", linewidth = 0.3) +
      ggplot2::geom_point(data = dat, ggplot2::aes(DI1, EI1, colour = "基准期"),
                          size = 2) +
      ggplot2::geom_point(data = dat, ggplot2::aes(DI2, EI2, colour = "变化期"),
                          size = 2) +
      ggplot2::scale_colour_manual(values = c("基准期" = "#2a5d8f",
                                              "变化期" = "#b5522a"), name = NULL) +
      ggplot2::labs(x = "干燥指数 PET/P", y = "蒸发指数 AET/P",
                    title = "布迪克平面上的流域状态与位移") +
      ggplot2::theme_bw(base_size = 11)
    ggplot2::ggsave(p, g, width = 7, height = 5.5, dpi = 150)
  } else {
    grDevices::png(p, width = 1050, height = 825, res = 150)
    plot(NA, xlim = range(DIg), ylim = c(0, 1),
         xlab = "干燥指数 PET/P", ylab = "蒸发指数 AET/P",
         main = "布迪克平面上的流域状态与位移")
    graphics::lines(DIg, EI_theory(DIg, pg, cfg$curve), col = "grey40", lwd = 2)
    graphics::segments(dat$DI1, dat$EI1, dat$DI2, dat$EI2, col = "grey70")
    graphics::points(dat$DI1, dat$EI1, pch = 16, col = "#2a5d8f", cex = 0.7)
    graphics::points(dat$DI2, dat$EI2, pch = 16, col = "#b5522a", cex = 0.7)
    grDevices::dev.off()
  }
  msg("  已输出 %s", p)
}

# ---- 图2：d 对 e 的二维判据 ----
plot_d_e <- function(dat, cfg, fname = "fig2_d_e.png") {
  p <- file.path(cfg$out_dir, fname)
  ok <- is.finite(dat$d) & is.finite(dat$e)
  if (sum(ok) < 3) { msg("  d 或 e 不足，跳过图2"); return(invisible(NULL)) }

  if (has_gg) {
    g <- ggplot2::ggplot(dat[ok, ], ggplot2::aes(e, d)) +
      ggplot2::geom_hline(yintercept = 0, linetype = 2, colour = "grey60") +
      ggplot2::geom_vline(xintercept = 1, linetype = 2, colour = "grey60") +
      ggplot2::geom_point(ggplot2::aes(colour = DI2), size = 2.2) +
      ggplot2::scale_colour_viridis_c(name = "干燥指数") +
      ggplot2::labs(x = "弹性 e", y = "动态偏差 d",
                    title = "d-e 判据（d>0 表示产水低于预期）") +
      ggplot2::theme_bw(base_size = 11)
    ggplot2::ggsave(p, g, width = 7, height = 5.5, dpi = 150)
  } else {
    grDevices::png(p, width = 1050, height = 825, res = 150)
    plot(dat$e[ok], dat$d[ok], pch = 16, xlab = "弹性 e", ylab = "动态偏差 d",
         main = "d-e 判据")
    graphics::abline(h = 0, lty = 2); graphics::abline(v = 1, lty = 2)
    grDevices::dev.off()
  }
  msg("  已输出 %s", p)
}

# ---- 图3：位移的强度与方向 ----
plot_I_theta <- function(dat, cfg, fname = "fig3_I_theta.png") {
  p <- file.path(cfg$out_dir, fname)
  ok <- is.finite(dat$I) & is.finite(dat$theta)
  if (sum(ok) < 3) { msg("  I 或 theta 不足，跳过图3"); return(invisible(NULL)) }

  if (has_gg) {
    g <- ggplot2::ggplot(dat[ok, ], ggplot2::aes(theta, I)) +
      ggplot2::geom_hline(yintercept = 0, colour = "grey85") +
      ggplot2::geom_vline(xintercept = c(-90, 0, 90), linetype = 2,
                          colour = "grey60") +
      ggplot2::geom_point(ggplot2::aes(colour = DI2), size = 2.2) +
      ggplot2::scale_colour_viridis_c(name = "干燥指数") +
      ggplot2::labs(x = "位移方向角 theta（度）", y = "位移强度 I",
                    title = "位移的强度与方向") +
      ggplot2::theme_bw(base_size = 11)
    ggplot2::ggsave(p, g, width = 7, height = 5.5, dpi = 150)
  } else {
    grDevices::png(p, width = 1050, height = 825, res = 150)
    plot(dat$theta[ok], dat$I[ok], pch = 16,
         xlab = "位移方向角 theta（度）", ylab = "位移强度 I",
         main = "位移的强度与方向")
    graphics::abline(v = 0, lty = 2)
    grDevices::dev.off()
  }
  msg("  已输出 %s", p)
}

# ---- 图4：事件持续时间与恢复时间 ----
plot_event_recovery <- function(ev, cfg, fname = "fig4_event_recovery.png") {
  p <- file.path(cfg$out_dir, fname)
  if (is.null(ev) || !nrow(ev)) { msg("  无事件，跳过图4"); return(invisible(NULL)) }
  ok <- is.finite(ev$duration) & is.finite(ev$recovery_time)
  if (sum(ok) < 3) { msg("  恢复时间样本不足，跳过图4"); return(invisible(NULL)) }

  if (has_gg) {
    g <- ggplot2::ggplot(ev[ok, ], ggplot2::aes(duration, recovery_time)) +
      ggplot2::geom_point(ggplot2::aes(colour = min_idx), size = 2.4) +
      ggplot2::scale_colour_viridis_c(name = "事件最低标准值") +
      ggplot2::labs(x = "事件持续年数", y = "恢复年数",
                    title = "扰动事件的持续与恢复") +
      ggplot2::theme_bw(base_size = 11)
    ggplot2::ggsave(p, g, width = 7, height = 5.5, dpi = 150)
  } else {
    grDevices::png(p, width = 1050, height = 825, res = 150)
    plot(ev$duration[ok], ev$recovery_time[ok], pch = 16,
         xlab = "事件持续年数", ylab = "恢复年数", main = "扰动事件的持续与恢复")
    grDevices::dev.off()
  }
  msg("  已输出 %s", p)
}

# ---- 图6：韧性平面（横轴恢复时间，纵轴抵抗力）----
# 已恢复的流域画实心点；删失的（观测期内未恢复）画空心点，
# 横坐标用事件后实际观测年数，表示 tau 的下界。
plot_resilience_plane <- function(res, cfg, fname = "fig6_resilience_plane.png") {
  p <- file.path(cfg$out_dir, fname)
  okR <- is.finite(res$R_median)
  if (sum(okR) < 3) { msg("  韧性样本不足，跳过图6"); return(invisible(NULL)) }

  okT <- okR & is.finite(res$tau_median)
  # 删失：有 R、没有 tau、但有观测年数
  cen <- okR & !is.finite(res$tau_median) & is.finite(res$follow_up_med)
  if (sum(okT) < 3 && sum(cen) < 3) {
    msg("  恢复时间样本不足，跳过图6"); return(invisible(NULL))
  }

  r_cut <- attr(res, "R_cut")
  if (is.null(r_cut)) r_cut <- stats::median(res$R_median[okR])
  t_ref <- c(res$tau_median[okT], res$follow_up_med[cen])
  t_cut <- attr(res, "tau_cut")
  if (is.null(t_cut)) t_cut <- stats::median(t_ref[is.finite(t_ref)])

  if (has_gg) {
    df1 <- data.frame(tau = res$tau_median[okT], R = res$R_median[okT],
                      grp = "已恢复")
    df2 <- data.frame(tau = res$follow_up_med[cen], R = res$R_median[cen],
                      grp = "删失（下界）")
    df <- rbind(df1, df2)
    g <- ggplot2::ggplot(df, ggplot2::aes(tau, R, shape = grp)) +
      ggplot2::geom_hline(yintercept = r_cut, linetype = 2, colour = "grey55") +
      ggplot2::geom_vline(xintercept = t_cut, linetype = 2, colour = "grey55") +
      ggplot2::geom_point(size = 2.6, stroke = 0.9) +
      ggplot2::scale_shape_manual(values = c("已恢复" = 16, "删失（下界）" = 1),
                                  name = NULL) +
      ggplot2::labs(x = "恢复时间 tau（年）", y = "抵抗力 R（越接近 1 越抗）",
                    title = "韧性平面：抵抗力与恢复时间",
                    subtitle = sprintf("实心=已恢复，空心=观测期内未恢复；切点 R=%.3f, tau=%.1f",
                                       r_cut, t_cut)) +
      ggplot2::theme_bw(base_size = 11)
    ggplot2::ggsave(p, g, width = 7.5, height = 5.5, dpi = 150)
  } else {
    grDevices::png(p, width = 1050, height = 825, res = 150)
    xr <- range(t_ref[is.finite(t_ref)])
    graphics::plot(NA, xlim = xr, ylim = range(res$R_median[okR]),
                   xlab = "恢复时间 tau（年）", ylab = "抵抗力 R",
                   main = "韧性平面（实心=已恢复，空心=删失）")
    graphics::abline(h = r_cut, lty = 2); graphics::abline(v = t_cut, lty = 2)
    graphics::points(res$tau_median[okT], res$R_median[okT], pch = 16, cex = 0.9)
    graphics::points(res$follow_up_med[cen], res$R_median[cen], pch = 1, cex = 0.9)
    graphics::legend("bottomright", legend = c("已恢复", "删失（下界）"),
                     pch = c(16, 1), bty = "n", cex = 0.85)
    grDevices::dev.off()
  }
  msg("  已输出 %s（已恢复 %d，删失 %d）", p, sum(okT), sum(cen))
}

# ---- 图5：单个流域的时间序列与事件标记 ----
plot_basin_series <- function(series, events, basin_id, cfg,
                              fname = NULL) {
  if (is.null(fname)) fname <- sprintf("fig5_series_%s.png", basin_id)
  p <- file.path(cfg$out_dir, fname)
  s <- series[series$basin == basin_id, , drop = FALSE]
  if (!nrow(s)) { msg("  无该流域序列，跳过"); return(invisible(NULL)) }
  ev <- if (is.null(events)) NULL else events[events$basin == basin_id, , drop = FALSE]

  grDevices::png(p, width = 1200, height = 800, res = 150)
  graphics::par(mfrow = c(2, 1), mar = c(4, 4, 3, 1))
  graphics::plot(s$year, s$idx_std, type = "l", col = "#2a5d8f", lwd = 1.6,
                 xlab = "年份", ylab = "标准化指标",
                 main = sprintf("%s 标准化指标与扰动事件", basin_id))
  graphics::abline(h = cfg$event$threshold, lty = 2, col = "#b5522a")
  graphics::abline(h = 0, col = "grey70")
  if (!is.null(ev) && nrow(ev)) {
    for (i in seq_len(nrow(ev))) {
      graphics::rect(ev$start_year[i] - 0.5, par("usr")[3],
                     ev$end_year[i] + 0.5, par("usr")[4],
                     col = grDevices::adjustcolor("#b5522a", 0.15), border = NA)
    }
  }
  graphics::plot(s$year, s$resid, type = "l", col = "#4a7a3a", lwd = 1.6,
                 xlab = "年份", ylab = "布迪克残差",
                 main = "残差（实测蒸发指数减期望值）")
  graphics::abline(h = 0, col = "grey70")
  grDevices::dev.off()
  msg("  已输出 %s", p)
}

msg("05_plots.R 已加载")
