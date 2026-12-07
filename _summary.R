# 汇总 demo 输出，检查数据质量
b <- read.csv("demo/output/resilience_basin.csv")
e <- read.csv("demo/output/resilience_events.csv")

cat("=== resilience_basin.csv ===\n")
cat(sprintf("流域 %d 行；有 R 的 %d；有 tau 的 %d\n",
            nrow(b), sum(is.finite(b$R_median)), sum(is.finite(b$tau_median))))
cat(sprintf("R    分位 10/50/90: %.3f / %.3f / %.3f\n",
            quantile(b$R_median, .1, na.rm = TRUE),
            quantile(b$R_median, .5, na.rm = TRUE),
            quantile(b$R_median, .9, na.rm = TRUE)))
cat(sprintf("tau  分位 10/50/90: %.1f / %.1f / %.1f 年\n",
            quantile(b$tau_median, .1, na.rm = TRUE),
            quantile(b$tau_median, .5, na.rm = TRUE),
            quantile(b$tau_median, .9, na.rm = TRUE)))
cat("事件数分布:\n"); print(table(b$n_events))
cat("分型:\n"); print(table(b$class))

cat("\n=== resilience_events.csv ===\n")
cat(sprintf("事件 %d 条\n", nrow(e)))
cat(sprintf("持续时间分布: %s\n",
            paste(names(table(e$duration)), table(e$duration),
                  sep = "年:", collapse = "  ")))
cat(sprintf("R 分位 10/50/90: %.3f / %.3f / %.3f\n",
            quantile(e$R, .1, na.rm = TRUE),
            quantile(e$R, .5, na.rm = TRUE),
            quantile(e$R, .9, na.rm = TRUE)))
cat(sprintf("恢复时间非空 %d 条，中位 %.1f 年，最大 %d 年\n",
            sum(is.finite(e$recovery_time)),
            median(e$recovery_time, na.rm = TRUE),
            max(e$recovery_time, na.rm = TRUE)))
cat(sprintf("dep_z 分位 10/50/90: %.2f / %.2f / %.2f\n",
            quantile(e$dep_z, .1, na.rm = TRUE),
            quantile(e$dep_z, .5, na.rm = TRUE),
            quantile(e$dep_z, .9, na.rm = TRUE)))
cat(sprintf("sd_pre 触到下界(0.005)的事件数: %d / %d\n",
            sum(e$sd_pre < 0.005, na.rm = TRUE), nrow(e)))

cat("\n=== 前 6 行 resilience_basin.csv ===\n")
print(head(b[, c("basin","n_events","R_median","R_worst","tau_median",
                 "dep_z_median","class")], 6))

cat("\n=== 前 6 行 resilience_events.csv ===\n")
print(head(e[, c("basin","start_year","end_year","duration","D_expected",
                 "dep_z","R","recovery_time")], 6))
