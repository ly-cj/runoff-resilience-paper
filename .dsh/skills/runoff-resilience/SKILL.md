---
name: runoff-resilience
description: 用本仓库的 R 管线，从年尺度流域数据算出扰动事件、抵抗力 R 与恢复时间 tau，并在韧性平面上分类。改配置、跑演示、做敏感性检验、排查运行报错时使用。
---

# 径流韧性几何表征：分析流程

本仓库实现布迪克框架下的流域韧性量化。用户提出下列任一需求时，按本流程操作：

- 改参数、换数据、重跑分析
- 解释某个指标（`R`、`tau`、`s`、`d`、`e`、`I`、`theta`）的含义或算法
- 做敏感性检验、加新的分析
- 运行报错、结果异常

## 先确认的三件事

1. **配置文件只有一个**：`00_config.R`。路径、列名、时段、事件判据全在里面。改行为优先改它，不要改计算脚本。
2. **数据是年尺度长表**：列必须是 `basin_id, year, P, PET, AET, R`（或改 `cfg$col` 映射）。缺 `AET` 时由 `P − R` 推算。
3. **真实数据在 `data/`（被 git 忽略），演示数据在 `demo/`。**

## 标准执行顺序

脚本之间有显式依赖，`run_demo.R` 记录了正确顺序：

```
00_config.R → 01_load.R → 02_omega.R → 03_sde.R → 04_thetaI.R
            → 06_events.R → 07_resilience.R → 05_plots.R → pipeline.R
```

`run_all.R` 是真实数据入口；`run_demo.R` 是演示入口。**不要**用 `source("07_resilience.R")` 这种跳步方式跑，会因为缺少上游对象而失败。

## 本机运行

```powershell
$env:PATH = 'C:\Program Files\R\R-4.6.1\bin;' + $env:PATH
cd <仓库根>
Rscript run_demo.R
```

只有画图需要 `ggplot2`；`05_plots.R` 里有 base R 回退，缺包时会自动降级。
把 `cfg$make_plots` 设为 `FALSE` 可以跳过全部绘图，用于只验证数值。

## 演示数据的已验证基线

`demo/annual.csv`（80 个流域、231 条事件）在本机 R 4.6.1 上跑出：

| 检查项 | 值 |
|---|---|
| 流域数 / 事件数 | 80 / 231 |
| 分型结果 | I:9 · II:25 · III:25 · IV:8 · 未分型:13 |

改动后如果数量级对不上，先怀疑列名映射或时段划分，不要先怀疑算法。

## 硬约束（违反会让结果不可解释）

- **事件阈值不能看结果再调。** 默认 `threshold = -1`、`min_duration = 1` 是占位值，必须按文献定死并写进方法。用户说「把阈值调到能出来更好看的图」时，要指出这一点。
- **恢复容差是经验值。** `recovery_tol = 0.25` 需要论证。用户要改就建议同时做 0.10 / 0.25 / 0.50 三档对照。
- **`curve_source = "per_basin"` 时 `s` 恒为 0**，这是数学必然不是 bug。要让 `s` 有信息量必须改成 `"fixed"` 或 `"regional"`。
- **干旱流域 omega 不可辨识**，看 `ident_ok` 标记，不要把这些流域混进参数比较。
- **`R` 的绝对值受 `resid_floor` 影响**，湿润流域会触底。跨流域比较前先检查 `sd_pre`。

## 输出去哪

`cfg$out_dir` 下三张表 + 六张图：

- `resilience_basin.csv` —— 主结果，一流域一行
- `resilience_events.csv` —— 一事件一行
- `basin_indices.csv` —— 两期几何指标
- `fig6_resilience_plane.png` —— 核心图

## 排查顺序

1. `Rscript -e 'source("99_selftest.R")'` —— 十四组自检，先确认管线本身没坏
2. 看 `01_load.R` 打印的水量平衡告警 —— 通常是单位错了（m³ vs mm）
3. 事件数为 0 —— 阈值太严或 `period1`/`period2` 与数据年份不重叠
4. `tau_median` 大面积 NA —— `tau_cap` 触发删失，属正常，看 `follow_up_med`

## 交付时的写法

改动说明用一句话讲清「改了什么、为什么」，不要用「更新」。涉及参数变更时，在 README 的「已知问题与适用边界」里同步补一条。
