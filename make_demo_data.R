# =============================================================
# make_demo_data.R  生成演示用的虚拟流域数据
# =============================================================
# 目的：在没有真实数据时，先看整条流程能产出什么。
# 产物：demo/annual.csv（列：basin_id, year, P, PET, AET, R）
#
# 设计：80 个流域，100 年。约六成流域带有 1-3 次扰动事件，
#       事件强度与恢复快慢都随机，这样韧性平面上才有分布。

set.seed(20261111)
dir.create("demo", showWarnings = FALSE)

source("00_config.R")   # 提供 msg()
source("02_omega.R")    # 提供 ei_fu()

n_basin <- 80
year0 <- 1901
n_year <- 100
years <- year0 + seq_len(n_year) - 1

rows <- list()
truth <- list()

for (i in seq_len(n_basin)) {
  bid <- sprintf("B%02d", i)
  om <- runif(1, 1.8, 3.2)
  # 关键：让每个流域有自己的干湿背景，否则所有点挤在布迪克曲线一小段上
  DI_base <- runif(1, 0.5, 2.6)

  PET <- 800 * exp(rnorm(n_year, 0, 0.06))
  P   <- PET / DI_base * exp(rnorm(n_year, 0, 0.10))

  om_t <- rep(om, n_year)
  ev_list <- list()

  n_ev <- if (runif(1) < 0.6) sample(1:3, 1) else 0

  if (n_ev > 0) {
    for (k in seq_len(n_ev)) {
      # 事件起点留出前后余量
      st <- sample(15:(n_year - 12), 1)
      dur <- sample(1:3, 1)
      idx <- st:(st + dur - 1)

      severity <- runif(1, 0.55, 0.82)     # 降水保留比例
      P[idx] <- P[idx] * severity

      drop <- runif(1, 0.70, 0.90)         # 参数下降比例
      rec  <- sample(1:5, 1)               # 恢复年数
      om_t[idx] <- om * drop
      for (j in seq_len(rec)) {
        jj <- max(idx) + j
        if (jj <= n_year) om_t[jj] <- om * (drop + (1 - drop) * j / rec)
      }
      if (max(idx) + rec + 1 <= n_year)
        om_t[(max(idx) + rec + 1):n_year] <- om

      ev_list[[k]] <- data.frame(
        basin = bid, start_year = years[min(idx)], end_year = years[max(idx)],
        severity = severity, drop = drop, rec_years = rec,
        stringsAsFactors = FALSE)
    }
  }

  DI  <- PET / P
  EI  <- ei_fu(DI, om_t) + rnorm(n_year, 0, 0.008)
  EI  <- pmin(pmax(EI, 0.002), 0.998)
  AET <- EI * P
  R   <- P - AET

  rows[[i]] <- data.frame(
    basin_id = bid, year = years,
    P = round(P, 2), PET = round(PET, 2),
    AET = round(AET, 2), R = round(R, 2),
    stringsAsFactors = FALSE)

  truth[[i]] <- data.frame(
    basin_id = bid, omega_true = om, n_event_injected = n_ev,
    stringsAsFactors = FALSE)
}

demo <- do.call(rbind, rows)
# 取整后再算一次水量平衡，保证 AET = P - R 严格成立
demo$AET <- demo$P - demo$R

write.csv(demo, file.path("demo", "annual.csv"), row.names = FALSE)
write.csv(do.call(rbind, truth), file.path("demo", "truth.csv"), row.names = FALSE)

cat(sprintf("已生成 demo/annual.csv：%d 个流域，%d 年，%d 行\n",
            n_basin, n_year, nrow(demo)))
cat(sprintf("其中有扰动注入的流域 %d 个\n",
            sum(sapply(truth, function(x) x$n_event_injected > 0))))
cat(sprintf("P 范围 %.0f-%.0f mm，PET 范围 %.0f-%.0f mm\n",
            min(demo$P), max(demo$P), min(demo$PET), max(demo$PET)))
