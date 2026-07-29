# EpiRadar — 给赵老师的一页汇报

**汇报人：** 郝家阳（202501212）｜ **日期：** 2026-07-29  
**稿件：** *EpiRadar: Time-Varying Superspreading Potential from Aggregate Surveillance Data*（v5.6）  
**代码：** https://github.com/jiayang-hao/EpiRadar

---

## 1. 回应您的核心问题：与 Ho et al. (2023) [Reference #2] 有何不同？

Ho 文标题即 *Estimation of the Time-varying Reproduction Number*——**k(t) 是改善 R(t) 的配套参数**；验证为 **NB vs Poisson 拟合比较**，未涉及可识别性量化、经验覆盖率审计、实时推断或稀疏报告失败边界。

**EpiRadar 的定位不是重复证明“能估 k(t)”**，而是：

> **把 k(t) 提升为独立监测对象，并回答“何时该信、何时不该报”。**

| 维度 | Ho et al. 2023 | EpiRadar |
|------|----------------|----------|
| k(t) 角色 | 辅助 R(t) | **独立监测 / 决策指标** |
| 推断 | 离线贝叶斯 | NUTS 参照 + **EAKF 在线**（0.007 s/35 周） |
| 可识别性 | 未量化 | **Fisher 网格**（\|ρ\| < 0.05；Japan ρ = 0.014） |
| 区间 | 未审计 | 经验覆盖率 **63–71%** → 运营 **~1.4× 加宽** |
| 失败边界 | 未刻画 | 稀疏报告 **1/20 不可识别** |
| 验证 | NB vs Poisson | **四场景已知真值** + blocked K-fold |

**外部一致性（非抢功）：** 日本 XBB 后验 k(t) **0.22–3.31**，与 Ho 香港结果（波初 k < 0.5）一致。

---

## 2. 与 modelSSE 的关系（课题组延续，非替代）

- **有密接追踪** → modelSSE（个体级，信息更全）  
- **仅有汇总周报** → EpiRadar（在**量化过的可识别性边界内**回应 modelSSE 论文自述的两项局限：固定 k、依赖密接）

---

## 3. 三个科学问题（全文骨架）

| 问题 | 结论（一句话） |
|------|----------------|
| **Q1** k(t) 可估吗？ | 中等发病率下 log-k RMSE ≈ 0.7–0.8（≈2× 乘法误差）；Fisher 网格显示 Japan 尺度 R–k 近正交 |
| **Q2** 边界在哪？ | 94% 零报告周 → 1/20 replicate 完全不可识别；k 名义区间覆盖率仅 63–71% |
| **Q3** 能部署吗？ | EAKF 3100× 加速；**1.4× 校准区间** + 可识别性门控后再输出 k(t) |

---

## 4. 新增实证（本轮）

1. **Fisher 网格热图**（Figure S4）：发病率 500–500k/周 × k 0.1–2.0 → `results/fisher_grid.csv`  
2. **Ho baseline 并排对比**（Supplement S1）：`python code/run_ho_baseline.py` → `ho_baseline_comparison.csv`  
3. **平滑偏倚**：7 日滚动平滑使 mean k 从 **0.025 → 38.9**（1560×）——实操警示

---

## 5. 请您把关的两点

1. **Table 1A / §4.2.1** 对 Ho 的差异化表述是否准确、语气是否妥当？  
2. **Fisher 网格 + 四场景仿真** 是否足以支撑“可识别性边界”_claim？（不需功能堆叠）

---

## 6. 下一步（6 周内）

- [ ] 您审阅 v5.6 引言 + Discussion（`docs/EpiRadar_v5_paper.md`）  
- [ ] 定稿后投 *Epidemics*；Cover letter 已对齐 Table 1A  
- [ ] 竞赛/产品化（Streamlit 演示）与论文分轨，不扩大正文 scope  

---

**一句话总结：** Ho 建立了离线 joint 估计的可行性；EpiRadar 将其**操作化为可审计的 k(t) 监测标准**——这正是 modelSSE future work 与汇总监测场景所需的延伸。

*附件：Table 1A（正文）、Figure S4（Fisher 网格）、`ho_baseline_comparison.csv`*
