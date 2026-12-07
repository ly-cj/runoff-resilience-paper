# =============================================================
# run_all.R  主流程入口（正式数据）
# =============================================================
# 用法：把工作目录设到本文件夹，然后 source("run_all.R")
# 数据：年尺度长表，含 basin / year / P / PET / AET / R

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
if (isTRUE(cfg$make_plots)) source("05_plots.R")
source("pipeline.R")

result <- run_pipeline(cfg)
