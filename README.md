# EpiRadar — 真实数据重做版

**目标**：全部基于真实监测数据，方法与验证达到 Bull Math Biol / Epidemics 投稿标准。

## 目录

```
data/public/     OWID / ECDC ERVISS / FluNet 等公开真实数据
data/private/    中国流感周报、GISAID、赵老师数据（不入 git）
data/sim/        半合成验证数据（仅作方法学对照）
code/            核心 Python / R 代码
docs/papers/     文献
results/         图表与模型输出
env/             环境配置与连通性测试
```

## 环境

- conda: `D:\EpiRadar`（Anaconda3 安装目录）；项目环境 `epiradar`（Python 3.11）
- R: `D:\R\R-4.x.x`（R 4.6.1）+ RStudio
- 激活：`D:\EpiRadar\Scripts\activate.bat epiradar`

## 验证标准

- MCMC NUTS：Rhat < 1.01，ESS > 400，trace/rank plot 无趋势
- PSIS-LOO-CV：elpd_diff + SE，Pareto k < 0.7
- 统计检验：100 次独立重复，Wilcoxon p < 0.001，Cohen's d > 0.8
- 至少 1 个真实数据集的 R(t) 与 k(t) 估计
