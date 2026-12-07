# 径流韧性几何表征（Runoff Resilience Geometry）

布迪克框架下，从流域的扰动事件里计算**抵抗力**（resistance）与**恢复时间**（recovery time），
并在韧性平面上把流域分成四型。

这是论文配套的分析代码。仓库里附带一份**虚拟演示数据**，克隆下来即可完整跑通，不依赖真实观测。

> 论文状态：写作中（预印本 / 投稿后在此更新链接与 DOI）

---

## 目录

- [快速开始](#快速开始)
- [仓库结构](#仓库结构)
- [数据格式](#数据格式)
- [方法与指标](#方法与指标)
- [输出](#输出)
- [已知问题与适用边界](#已知问题与适用边界)
- [引用](#引用)
- [许可](#许可)

---

## 快速开始

需要 R ≥ 4.1。仅画图需要 `ggplot2`，其余全部用 base R。

```r
# 1. 环境检查（不需要数据，约 10 秒）
source("99_selftest.R")

# 2. 用演示数据跑完整流程，产物在 demo/output/
source("run_demo.R")

# 3. 换成自己的数据：把 CSV 放进 data/annual.csv，
#    在 00_config.R 里确认列名，然后
source("run_all.R")
```

命令行等价写法：

```bash
Rscript run_demo.R          # 演示
Rscript -e 'source("99_selftest.R")'   # 自检
```

`demo/output/` 是运行产物，已被 `.gitignore` 忽略，不会上传——结果随时可以重新跑出来，不必占用仓库空间。

## 仓库结构

```
.
├── 00_config.R        # 路径、列名、参数、时段、事件判据——只改这个文件
├── 01_load.R          # 读数据、清洗、水量平衡检查、两期聚合
├── 02_omega.R         # 布迪克曲线、参数反演、可辨识性标记
├── 03_sde.R           # s、d、e 及事件尺度偏离
├── 04_thetaI.R        # 位移强度 I 与方向角 theta（纯几何）
├── 06_events.R        # 扰动事件识别、恢复时间
├── 07_resilience.R    # 抵抗力/恢复力收口、流域汇总、四型分类（核心）
├── 05_plots.R         # 六张图
├── pipeline.R         # 主流程编排
├── run_all.R          # 真实数据入口
├── run_demo.R         # 演示数据入口
├── 99_selftest.R      # 十四组虚拟数据自检
├── make_demo_data.R   # 重新生成 demo/annual.csv
├── demo/
│   ├── annual.csv     # 虚拟流域年尺度数据（可公开）
│   └── truth.csv      # 虚拟数据的真值，用于验证反演
├── data/              # 真实数据放这里（已被 .gitignore 忽略，不会上传）
├── docs/
│   └── 代码指引.md     # 逐模块的实现说明与推导
└── .dsh/skills/       # 项目级 DSH skill：把分析流程写成可复用的技能
    └── runoff-resilience/SKILL.md
```

> `.dsh/skills/` 是给 [DeepSeek Harness](https://deepseek-harness.github.io/deepseek-harness/) 用的：
> 用 DSH 打开本仓库时，它会自动发现这个 skill，agent 就知道该怎么跑这套分析、哪些参数不能乱改。
> 不用 DSH 的话，这个目录可以完全忽略，不影响任何 R 代码。

## 数据格式

年尺度长表 CSV，每行一个流域一年：

```
basin_id, year, P, PET, AET, R
```

| 列 | 含义 | 单位 |
|---|---|---|
| `basin_id` | 流域编号 | — |
| `year` | 年份 | — |
| `P` | 年降水量 | mm |
| `PET` | 年潜在蒸散 | mm |
| `AET` | 年实际蒸散 | mm |
| `R` | 年径流 | mm |

- 有 `AET` 就直接用；没有则内部按 `P − R` 推算
- 有 `R` 时会做水量平衡检查（`|P−AET−R|/P` 超阈值只告警、不剔除）
- 列名不同就改 `00_config.R` 里的 `cfg$col`

## 方法与指标

三层收口：

```
第一层  参考曲线     每个流域用基线期率定一条布迪克曲线
   ↓
第二层  逐事件算韧性   D 扰动强度 / R 抵抗力 / tau 恢复时间
   ↓
第三层  流域汇总     取中位数 → (R, tau) → 韧性平面四型
```

**抵抗力**用自身波动标准化，避免「湿润区小偏离」和「干旱区大偏离」直接比较：

```
sd_pre = 事件前窗口内年度残差的标准差
sd_ref = max(sd_pre, 0.005)      # 噪声下界，防止比值爆炸
dep_z  = |d_evt| / sd_ref        # 偏离相当于平时波动的几倍
R      = 1 / (1 + dep_z)         # 落在 (0,1]，越接近 1 越抗
```

**恢复时间**取「残差衰减到事件峰值幅度的 25%」且连续三年满足，
而不是「回到事件前水平」——后者在噪声上几乎永远不成立。
容差可在 `cfg$event$recovery_tol` 修改，建议做 10% / 25% / 50% 敏感性检验。
超过 `tau_cap`（默认 50 年）仍未恢复的记为**删失**，在图上用空心点表示。

实现细节与推导见 [docs/代码指引.md](docs/代码指引.md)。

## 输出

| 文件 | 粒度 | 内容 |
|---|---|---|
| `resilience_basin.csv` | 一流域一行 | **主结果**：`n_events`、`R_median`、`R_worst`、`dep_z_median`、`D_z_median`、`tau_median`、`tau_max`、`year_worst`、`class` |
| `resilience_events.csv` | 一事件一行 | 起止年、持续年数、`D_expected`、`dep_z`、`R`、`recovery_time` |
| `basin_indices.csv` | 一流域一行 | 两期几何指标 `s`、`d`、`e`、`psi`、`I`、`theta` |

六张图：`fig1` 布迪克平面位移、`fig2` d–e 判据、`fig3` I–theta、
`fig4` 事件持续与恢复、`fig5` 单流域时间序列、`fig6` **韧性平面（核心图）**。

## 已知问题与适用边界

1. **`curve_source = "per_basin"` 时 `s` 恒为 0。** 参数按基准期反解，曲线必然穿过基准点，这不是 bug。要让 `s` 有信息量，改成 `"fixed"` 或 `"regional"`。
2. **干旱流域的 ω 不可辨识。** 干燥指数大时蒸发指数趋近 1，参数几乎不影响结果，反演误差被放大；代码用 `ident_ok` 标记这类流域。
3. **事件判据不能看结果再调。** 默认阈值 −1、最短 1 年是占位值，必须按文献定死并写进方法。
4. **恢复时间容差 25% 是经验值**，需要论证或做敏感性检验。
5. **`R` 的绝对值受 `resid_floor` 影响。** 对残差波动极小的湿润流域，0.005 的下界会起作用，此时跨流域可比性下降；分析时应检查 `sd_pre` 是否触底。

十四组自检里最关键的四组：

- **测试 5**：短时扰动在两期均值里被稀释（C 组 d 中位 −0.008），说明不能用两期对比处理短事件
- **测试 7**：事件尺度能捕捉到（`|d_evt|` 中位 0.097，是两期均值的十倍以上）
- **测试 13**：受扰动流域的抵抗力显著更低（A 组 R 中位 0.527 vs C 组 0.063）
- **测试 14**：四型分类能正常产出

## 引用

若本代码对你的研究有帮助，请引用配套论文（投稿后补全）：

```bibtex
@article{liu2026resilience,
  title   = {Geometric characterization of hydrological resilience under disturbance events},
  author  = {Liu, Wenqian},
  journal = {Under review},
  year    = {2026}
}
```

机器可读的引用信息见 [CITATION.cff](CITATION.cff)。

## 许可

代码采用 [MIT License](LICENSE)。使用时请保留版权声明。
如果院系或资助方对成果公开有额外要求，以那些要求为准。

---

**维护者**：[@ly-cj](https://github.com/ly-cj) · 问题请开 [Issue](https://github.com/ly-cj/runoff-resilience-paper/issues)
