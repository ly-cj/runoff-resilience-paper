# =============================================================
# run_demo.R  用虚拟数据跑一遍完整流程，看能产出什么
# =============================================================
# 运行：source("run_demo.R")
# 产物：demo/output/ 下的三个 CSV 与六张图

here <- tryCatch(dirname(normalizePath(sys.frame(1)$ofile)),
                 error = function(e) getwd())
if (!is.null(here) && nzchar(here)) setwd(here)

source("00_config.R")
source("01_load.R")
source("02_omega.R")
source("03_sde.R")
source("04_thetaI.R")
source("06_events.R")
source("07_resilience.R")
source("05_plots.R")
source("pipeline.R")

# ---- 演示配置 ----
cfg_demo <- cfg
cfg_demo$data_file <- file.path("demo", "annual.csv")
cfg_demo$out_dir   <- file.path("demo", "output")
cfg_demo$period1   <- c(1901, 1954)
cfg_demo$period2   <- c(1955, 2000)
cfg_demo$event$threshold <- -1.5   # 演示用，比默认 -1.0 严一些，少些噪声事件
# 每个流域最多保留 3 个最严重的事件，避免噪声小事挤掉真事件
cfg_demo$event$max_per_basin <- 3
dir.create(cfg_demo$out_dir, showWarnings = FALSE, recursive = TRUE)

result <- run_pipeline(cfg_demo)

cat("\n---- 结果对象 ----\n")
cat(sprintf("  流域 %d 个，事件 %d 条，可评估韧性 %d 个流域\n",
            nrow(result$dat),
            if (is.null(result$events)) 0 else nrow(result$events),
            sum(is.finite(result$basin$R_median))))
