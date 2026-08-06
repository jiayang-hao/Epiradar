# EpiRadar_论文_v6_完整版.docx — 修订跟进清单

**对照文件：** `c:\Users\lts99\Downloads\EpiRadar_论文_v6_完整版.docx`  
**生成日期：** 2026-08-02  
**触发：** 赵老师反馈 — 补充 Ho et al. (2023) 引用、结果可视化、与 Ho 工作的差异化展示

---

## 结论（是否需要改）

**需要改。** v6 正文质量高，但与 Ho et al. (2023) 的对接存在三处明显缺口：

| 缺口 | 现状（v6 docx） | 建议 |
|------|-----------------|------|
| **文献 #2** | 参考文献 [^2^] 为 Wallinga–Teunis (2004)，**未收录 Ho et al. 2023** | 新增独立条目；引言/§2 显式引用 |
| **差异化** | 表 1 对比 Cori/EpiNow2/Thompson/Endo/WIS，**无 Ho 行或 Table 1A** | 增 §2.5 + 表 1A（或表 1 增列） |
| **可视化** | 正文多处“图 2–7”为**文字描述**，docx 内未见嵌入图 | 插入 `results/fig_*.png`（见下表） |

---

## 1. Ho et al. (2023) 参考文献（完整格式）

建议在参考文献中**新增**（勿替换 Wallinga–Teunis；后者仍属更新方程谱系）：

> Ho F, Parag KV, Adam DC, Lau EHY, Cowling BJ, Tsang TK. Accounting for the Potential of Overdispersion in Estimation of the Time-varying Reproduction Number. *Epidemiology*. 2023;34(2):201–205. DOI: [10.1097/EDE.0000000000001563](https://doi.org/10.1097/EDE.0000000000001563). PMID: [36722802](https://pubmed.ncbi.nlm.nih.gov/36722802/).

**正文首次引用位置建议：** §1.2 研究缺口 或 §2.2 过离散 — 紧接“聚合层级 k 时变是否可识别”一句。

---

## 2. 与 Ho 的差异化（建议粘贴段落）

### §2.5 定位：与 Ho et al. (2023) 的关系（新增小节）

Ho 等在香港 COVID-19 数据上首次在更新方程框架内**联合估计时变 R(t) 与 k(t)**，并以 NB 相对 Poisson 的拟合改进说明过离散建模的必要性。该工作的 k(t) 在叙事上服务于 **R(t) 点估计与区间**；未给出 k 的可识别性前沿、经验区间覆盖率审计、在线序贯推断或稀疏报告下的失败边界。

本文与 Ho 的差异不在于重复证明“能估 k(t)”，而在于将 k(t) **操作化为可审计的聚合超离散监测对象**，并回答“何时可估、何时有用、何时拒答”：

| 维度 | Ho et al. 2023 | 本文 (EpiRadar / M3) |
|------|----------------|----------------------|
| k(t) 角色 | 改善 R(t) 的配套参数 | **独立监测 / 决策指标** |
| 推断 | 离线贝叶斯 | NUTS + EAKF / RBPF 在线 |
| 可识别性 | 未量化 | Fisher 平前沿 + 门控拒答 |
| 区间校准 | 未系统审计 | 仿真 ~65%、真实 cov95≈0.82；~1.4× 运营加宽 |
| 验证设计 | NB vs Poisson | 四场景已知真值 × 20 种子 + blocked K-fold |
| 外部一致性 | 香港 k 波初 <0.5 | 日本 XBB k(t) **0.22–3.31**（同量级，不同聚合窗） |

**语气：** 外部一致性写“与……一致/同量级”，避免“优于 Ho”；创新点放在**监测框架、门控、校准审计**。

---

## 3. 建议插入的图（脚本 → 文件）

在仓库根目录运行（`.venv`）：

```powershell
cd D:\epiradar_project
.\.venv\Scripts\python.exe code\plot_ho_differentiation.py
.\.venv\Scripts\python.exe code\run_phase3_real.py
.\.venv\Scripts\python.exe code\aggregate_simulation.py
.\.venv\Scripts\python.exe code\run_fisher_grid.py
.\.venv\Scripts\python.exe code\run_sensitivity_extended.py
```

| 图号（v6 正文） | 文件 | 内容 |
|----------------|------|------|
| **新增 Fig. Ho** | `results/fig_ho_vs_epiradar.png` | Ho vs EpiRadar 三面板：维度表 + 仿真 RMSE + 覆盖率 |
| 图 2 / 真实 k(t) | `results/fig_kt_rt_jpn.png` | 日本 XBB R(t)、k(t) 后验（真实 OWID） |
| 图 2 补充 | `results/fig_fisher_grid.png` | 可识别性平前沿（Fisher 网格） |
| 仿真 | `results/fig_sim_recovery.png`, `fig_sim_coverage.png` | 四场景 log-k RMSE 与 95% 覆盖 |
| 平滑偏倚 | `results/fig_s3_raw_vs_smoothed.png` | raw vs 7 日平滑 → k 膨胀（实操警示） |

**Word 操作：** 插入 → 图片 → 选上述 PNG；图注保留 v6 已有文字，**新增图** caption 示例：

> **图 Ho** 与 Ho et al. (2023) 的方法学差异及实证支撑。A：六维对比（k 角色、推断、可识别性、区间审计、失败边界、验证设计）；B：四场景仿真 log-k RMSE（20 种子）；C：k 名义 95% 区间经验覆盖率（欠覆盖 ~65% 驱动门控与 ~1.4× 校准）。日本 k(t) 0.22–3.31 与 Ho 香港早期 k<0.5 在聚合尺度上相容。

---

## 4. v6 正文其它建议微调（非 Ho 专条）

1. **§1.3 贡献（4）复现：** 与仓库一致 — GitHub-only（`https://github.com/jiayang-hao/Epiradar`，tag `v5.7-repro`），**勿写 Zenodo DOI**（用户无法访问 Zenodo）。
2. **§4.2 日本窗口：** 可补一句 Ho 外部一致性（k 量级），并指向 `fig_kt_rt_jpn.png`。
3. **§5.2 局限：** MHLW 检测量 16/35 周已提及 — 可引用 `data/public/processed/mhlw_jpn_tests_xbb_*.csv` 作补充图 S2（ρ 代理，非主分析）。
4. **表 1：** 在“Endo”与“WIS”之间增加 **Ho et al. 2023** 列，或正文保留表 1、补充材料放 **表 1A**（与 `docs/EpiRadar_v5_paper.md` 一致）。

---

## 5. 与仓库 v5.6 稿的关系

- **v6 docx** = 更完整的“门控 + RBPF + WIS + 七项实验”中文稿。  
- **v5.6 markdown** = 英文投稿骨架，**已含 Table 1A 与 Ho ref #2**。  
- 建议：**以 v6 为主稿**，从 v5.6 / `ADVISOR_ONE_PAGER.md` **移植 Table 1A + Ho 段落 + fig_ho_vs_epiradar**，避免两套叙事分叉。

---

## 6. 数据支撑（已提交仓库，可附给赵老师）

| 文件 | 用途 |
|------|------|
| `results/ho_baseline_comparison.csv` | Ho-comparable vs EpiRadar full 并排 |
| `results/kt_rt_jpn.csv` | 日本 k(t)/R(t) 数值 |
| `results/simulation_summary.csv` | 四场景汇总 |
| `results/fisher_grid.csv` | Fisher 网格 |
| `docs/ADVISOR_ONE_PAGER.md` | 一页汇报（可直接转 PDF） |

---

**下一步（需您确认）：** 若需要，可将本节 §2.5 + 表 1A + 图 Ho **直接写入 docx**（需 python-docx 改稿或您本地 Word 粘贴）。
