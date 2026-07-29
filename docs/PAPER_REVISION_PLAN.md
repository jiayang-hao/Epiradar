# EpiRadar 论文单方面重规划（v5.4 → v5.5）

**目标期刊：** *Epidemics*（首选）｜ *BMC Medicine*（备选）  
**对应导师意见：** 正面区分 Reference #2（Ho et al., *Epidemiology* 2023）；不硬拗“全球首创”  
**周期建议：** 6 周（个人 4 周写作 + 赵老师 2 轮改稿）

---

## 一、核心问题：论文现在缺什么

v5.4 技术内容已够投稿，但**叙事尚未收敛**。审稿人和赵老师都会问同一个问题：

> Ho 已经能从汇总数据估时变 k(t)，你这篇**新在哪里、凭什么发**？

当前稿件把创新散在 Abstract、Table 1、§4.2 三处，**缺少一条贯穿全文的“主问题”**。v5.5 必须把主问题定为：

**「从汇总监测数据估计时变 k(t) 时，何时可估、何时不可信、区间有多诚实？」**

Estimator（EAKF/NUTS）是手段；**可识别性边界 + 校准审计**才是贡献。

---

## 二、叙事重构（IMRaD 新骨架）

| 章节 | v5.4 问题 | v5.5 改法 |
|------|-----------|-----------|
| **Title** | 偏长 | 保留；副标题可删 |
| **Abstract** | 方法堆叠 | **4 句结构**：缺口 → 设计 → 3 条结果 → 结论（每条对应一个 RQ） |
| **§1 Intro** | 贡献 2 条过宽 | 增 **3 个 Research Questions**；§1.2 专设 **Ho vs EpiRadar** 半页 |
| **§2 Methods** | EAKF 与 NUTS 并列但 k 推断路径不清 | 明确：**NUTS 为 k(t) 权威推断；EAKF 为 R(t) 运营层**；增 **identifiability gate** |
| **§3 Results** | §3.5 ECDC 占正文 | ECDC **移至 Supplement**；正文只保留 Japan + Simulation + Sensitivity |
| **§4 Discussion** | §4.2 与 Table 1 重复 | 合并为 **§4.2 Prior work** + **§4.2.1 Ho et al.** 专节 |
| **§5 Conclusion** | 与 Abstract 重复 | 压缩为 3 句，回扣 RQ |

### 三个 Research Questions（全文锚点）

- **RQ1（可估性）：** 在中等发病率、NB 型生成下，汇总数据能否在 ≈2 倍乘法误差内恢复 k(t)？稀疏报告何时使问题不可答？
- **RQ2（可信度）：** 名义 95% 区间经验覆盖率是多少？应如何校准后用于决策？
- **RQ3（相对 Ho）：** 在相同 NB 框架下，将 k(t) 作为**独立监测量**（而非 R(t) 的辅助参数）是否带来不同的运营含义与验证需求？

---

## 三、与 Ho et al. [2] 的差异化（赵老师必看页）

| 维度 | Ho et al. 2023 | EpiRadar（v5.5 表述） |
|------|----------------|----------------------|
| **科学问题** | 过离散是否改善 R(t) | **k(t) 本身是否可监测、何时不可信** |
| **k(t) 角色** | 提高 R(t) 精度的辅助参数 | **独立监测对象** |
| **推断** | 离线贝叶斯 | NUTS 参照 + EAKF 在线（0.007 s） |
| **验证** | NB vs Poisson | **四场景已知真值 + 经验覆盖率** |
| **可识别性** | 未量化 | Fisher + 稀疏失败边界 |
| **预处理** | 未讨论 | **7 日平滑使 k 虚高 >10³×** |
| **与 modelSSE** | 无衔接 | **互补**：有密接→modelSSE；无密接→EpiRadar |

**禁止表述：** “首个从汇总数据估计时变 k 的工具”  
**推荐表述：** “Ho established offline feasibility; we operationalize k(t) as an audited monitoring quantity with a characterized failure boundary.”

---

## 四、章节级修改清单

### 4.1 Abstract（≤250 词，*Epidemics*）

- [x] v5.5：Background 1 句；Methods 2 句；Results 3 句（sim / Japan / preprocessing）；Conclusions 1 句
- [ ] 删 “particle-filter 18%” 等于自曝旧稿缺陷——改提 “empirical coverage below nominal”

### 4.2 Introduction

- [x] 新增 §1.2.1 **Positioning relative to Ho et al. (2023)**
- [x] Contributions 改为 **3 条**，每条对应 RQ
- [ ] §1.1 增 1 句：冬春季多病共流行 → 仅有周报、无密接

### 4.3 Methods

- [x] §2.3 分清 NUTS（k 后验）vs EAKF（R 跟踪）
- [x] 新增 §2.4 **Operational reporting：`calibrated_interval()` + identifiability gate**
- [ ] 原 §2.4–2.8 顺延编号

### 4.4 Results

- [x] §3.1 Simulation（RQ1）
- [x] §3.2 Japan（RQ3 + 外部一致性 Ho）
- [x] §3.3 Calibration（RQ2）
- [x] §3.4 Sensitivity（含 smoothing）
- [x] §3.5 ECDC → **Supplementary only**（正文 1 句 pointer）

### 4.5 Discussion

- [x] §4.2.1 Ho 专节（不重复 Table 1 全文，只讲“为何不是重复发表”）
- [x] §4.2.2 modelSSE 互补（赵老师课题组延续）
- [x] §4.2.3 Zhang / EpiEstim 一句带过
- [ ] §4.4 Public health 删 TAI 为主线的表述，改为 k(t) 触发聚集性调查

### 4.6 图表

| 图/表 | 动作 |
|-------|------|
| **Table 1** | 保留；投稿时做 **Figure 1**（对比示意图） |
| **Table 2–4** | 保留 |
| **Table 3 (TAI)** | 移 Supplement |
| **Figure 2** | Japan k(t)/R(t) — 主图 |
| **Figure S1–S3** | 模拟 + smoothing |
| **新增 Figure 1** | Pipeline + identifiability gate 流程图（待画） |

### 4.7 References

- [x] Ho [2]、Zhang [3]、modelSSE [1] 已核实
- [ ] modelSSE 引用 Guo Z 为**合法共作者**（勿与已删伪造文献混淆）
- [ ] 增 Zhao S et al. PLoS Comput Biol 2022（R 分解，modelSSE 理论基础）— 可选

---

## 五、期刊适配

### *Epidemics*（首选）

- 强调 methodology + simulation + identifiability
- 字数 ~3,000–4,000；当前 ~2,900，可增 §2.4 gate 后达 3,200
- Highlights：3–5 bullet（从 RQ 结果提炼）

### *BMC Medicine*（备选）

- 增 **Clinical/Public health significance** 段（§4.4 扩展）
- 增 **Declarations**（Ethics / Competing / Funding / Data availability）
- Abstract 改 structured（Background / Methods / Results / Conclusions）

---

## 六、6 周执行时间表

| 周 | 任务 | 产出 |
|----|------|------|
| W1 | v5.5 骨架落地 + Ho 专节 | `EpiRadar_v5_paper.md` v5.5 |
| W2 | 赵老师第 1 轮反馈 | 修订 §1–2 |
| W3 | Figure 1 流程图 + Supplement 拆分 | `fig_pipeline.png`、Supp PDF 大纲 |
| W4 | 英文润色（Abstract/Discussion） | v5.5.1 |
| W5 | Cover letter + Highlights + 格式 | 投稿包 |
| W6 | 赵老师定稿 + 提交 | Submitted |

---

## 七、投稿前最终检查（10 项）

1. [ ] 每个 Results 数字 ↔ `results/*.csv` 一致  
2. [ ] 无 “gold standard” / “全球首个” 表述  
3. [ ] Ho [2] 在 Intro + Discussion + Table 1 三处一致  
4. [ ] GitHub URL 可访问（已公开）  
5. [ ] Adam DC [11] 页码 1714–1719  
6. [ ] ECDC 不占正文 Results 主位  
7. [ ] pytest 29/29 通过  
8. [ ] Cover letter 与 Table 1 对齐  
9. [ ] 作者单位、通讯作者邮箱  
10. [ ] Word 版与 md 版数字一致（`EpiRadar_论文_v5.4_k.docx` 需同步 v5.5）

---

## 七、优先级与工作量（v5.6 对齐 Kimi/导师反馈）

**本轮必做（2–3 周）：**

| # | 任务 | 状态 | 产出 |
|---|------|------|------|
| 1 | Fisher 网格化 + 热图 | 🔄 脚本已建 | `run_fisher_grid.py` → `fisher_grid.csv`, `fig_fisher_grid.png` |
| 2 | Ho 对比表 Table 1A + 措辞修正 | ✅ v5.6 正文 | §1.2, Table 1A |
| 3 | Ho 设定 offline baseline 复跑 | ✅ | `run_ho_baseline.py` → `ho_baseline_comparison.csv` |
| 4 | 平滑偏倚机制 §2.8 + 升格 | ✅ v5.6 | §2.8, §3.3 |
| 5 | 摘要 Q1–Q3 重写 | ✅ v5.6 | Abstract |
| 6 | 文献修正（ISPOR [12], Lloyd-Smith [9]） | ✅ v5.6 | References |
| 7 | TAI/ECDC → Supplement | ✅ | `Supplementary_Material.md` |
| 8 | Word doc 同步 v5.6 | 📋 | Desktop docx |

**明确不做：** 区县空间分层、SLIR 一体化、干预仿真引擎（下一篇/竞赛材料）。

---

*最后更新：2026-07-29 v5.6*
