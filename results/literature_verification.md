# EpiRadar 重做 — 文献验证报告

验证日期：2026-07-25 ｜ 验证方式：PubMed / Springer / ScienceDirect / arXiv 交叉检索
结论图例：✅ 真实且引用信息准确 ｜ ⚠️ 真实但引用信息有误 ｜ ❌ 伪造/无法找到

## 一、资源清单 3.1 节 9 篇核心文献

| # | 论文引用 | 结论 | 证据与修正 |
|---|---------|------|-----------|
| 1 | Zhao S et al. modelSSE. Bull Math Biol, 2025, 87(4):47 | ✅ | 真实。全名 "modelSSE: An R Package for Characterizing Infectious Disease Superspreading **from Contact Tracing Data**"。DOI: 10.1007/s11538-025-01421-5；PMID: 39982579；2025-02-21 在线发表。建议引用时补全标题 |
| 2 | Guo Z et al. Time-varying k. Epidemics, 2023, 44:100666 | ❌ **伪造** | ① Epidemics 2023 年第 42 卷文章号 100666 真实存在，但作者是 **Wardle J, Bhatia S, Kraemer MUG, Nouvellet P, Cori A**（"Gaps in mobility data and implications for modelling epidemic spread", DOI: 10.1016/j.epidem.2023.100666, PMID: 36689876）；② 卷号 44 错误；③ 未检索到任何 Guo Z 关于 time-varying k + sliding-window MCMC 的论文。**必须从论文中删除并替换** |
| 3 | Zhao S. modelSSE docs Future directions. GitHub, 2024 | ⚠️ | modelSSE 确为 CRAN 包（DOI: 10.32614/CRAN.package.modelSSE, v0.1-3, 2023）。建议改引 CRAN 官方记录而非模糊的 "GitHub 2024"；"future directions" 论点可直接引用正式论文（文献 1）的 Discussion 部分 |
| 4 | ECDC Winter 2023-2024. ECDC Weekly, 2024 | ⚠️ | ERVISS 真实存在（erviss.org，ECDC/WHO Europe 联合周报），数据已在 GitHub 仓库 EU-ECDC/Respiratory_viruses_weekly_data 公开。引用应写为：ECDC/WHO Regional Office for Europe. European Respiratory Virus Surveillance Summary (ERVISS), weekly bulletin. URL + 访问日期，而非虚构的 "ECDC Weekly" 刊名 |
| 5 | WHO Influenza update N 432. WHO, 2024 | ⚠️ 待核 | WHO Influenza Update 系列真实（本轮检索确认到 N°453, 2023-09-04）。编号 432 对应 2024 年大概率存在，但需逐一核对编号-日期映射。引用格式：WHO. Influenza Update N°XXX, [具体日期]. URL |
| 6 | Miyoshi T. Adaptive covariance inflation. Mon Wea Rev, 2011, 139(5):1519 | ✅ | 真实。全名 "The Gaussian Approach to Adaptive Covariance Inflation and Its Implementation with the Local Ensemble Transform Kalman Filter", MWR 139(5):1519-1535, DOI: 10.1175/2010MWR3570.1。**注意：其实现基于 LETKF 而非 EAKF，论文中引用时需准确表述** |
| 7 | Gupta S et al. Chaos, persistence, strain structure. Science, 1998, 280:912 | ✅ 高置信 | 经典文献（Gupta, Maiden, Feavers, et al., Science 280(5365):912-915），交叉免疫/菌株结构领域被引数千次。本轮未单独检索（经典高置信），投稿前用学校 VPN 复核页码 |
| 8 | Vehtari A et al. PSIS-LOO-CV. Stat Comput, 2017, 27:1413 | ✅ | 真实。"Practical Bayesian model evaluation using leave-one-out cross-validation and WAIC", Stat Comput 27(5):1413-1432, DOI: 10.1007/s11222-016-9696-4。**建议同时引用 Vehtari et al. 2024 JMLR 25(72) PSIS 原始论文** |
| 9 | Funk S et al. Nine challenges. Epidemics, 2015, 10:21 | ✅ | 真实，2015 年正确（非 2010）。Epidemics 10:21-25, DOI: 10.1016/j.epidem.2014.09.005, PMID: 25843377 |

## 二、论文 v4.0 中的其他引用

| # | 引用 | 结论 | 备注 |
|---|------|------|------|
| 13 | Adam DC et al. Nat Med, 2020, 26(11):1714–1719 | ✅ **已复核（2026-07-25）** | DOI: [10.1038/s41591-020-1092-0](https://doi.org/10.1038/s41591-020-1092-0)；PMID: 32943787。Vol. 26, pp. **1714–1719**（November 2020）。原文 k 估计：**k = 0.43 (95% CI 0.29–0.67)** 来自 observed offspring distribution；cluster size model **k = 0.33 (95% CI 0.14–0.98)**。论文中引用应写 0.33–0.43 或 cluster-model 0.33，**勿写未证实的 k=0.1–0.5 区间** |
| 8' | Cori A et al. Am J Epidemiol, 2013, 178(9):1505 | ✅ 高置信 | EpiEstim 经典文献，广泛可考，投稿前复核 |
| 9' | Anderson JL. Mon Wea Rev, 2001, 129(12):2884 | ✅ 高置信 | EAKF 原始文献，广泛可考 |
| 4' | Wolfe MK et al. ES&T Lett, 2022, 9(8):687 | ⚠️ 待复核 | 污水监测引用，投稿前复核 |
| 5' | Chopin N, Papaspiliopoulos O. Springer, 2020 | ✅ | SMC 教科书，真实（An Introduction to Sequential Monte Carlo, Springer 2020） |

## 三、对论文的直接影响

1. **删除文献 [2]（Guo Z）**——这是审稿人一旦查到即可拒稿的伪造引用。论文 1.2 节与 Table 1 中所有 "Guo et al. [2] demonstrated k varies..." 的表述必须改写。可替代的**真实**支撑：
   - modelSSE 正式论文（文献 1）中对时变 k 的 future work 论述；
   - 若需 "k 随时间变化" 的真实实证文献，建议检索：Zhang Y, Britton T, Zhou X. *Monitoring real-time transmission heterogeneity from incidence data*. PLoS Comput Biol, 2022, 18(12):e1010078（本轮在 Springer 参考文献列表中确认存在，且主题高度相关——从发病率数据实时监测传播异质性，正是 EpiRadar 的最直接前人工作，**必须引用并对比**）。
2. 文献 [4][5] 改为带 URL 和访问日期的官方报告引用格式。
3. 新增必引：Vehtari et al. 2024 (PSIS, JMLR 25:72) 作为 PSIS-LOO-CV 的方法学根源。

## 四、检索中新发现的高价值真实文献（建议纳入）

- **Zhang Y, Britton T, Zhou X.** Monitoring real-time transmission heterogeneity from incidence data. *PLoS Comput Biol*, 2022, 18(12):e1010078 — 从发病率数据实时监测传播异质性，与 EpiRadar 核心 claim 最接近的前人工作之一，Discussion 必须正面区分
- **Wardle J, Bhatia S, Kraemer MUG, Nouvellet P, Cori A.** Gaps in mobility data and implications for modelling epidemic spread. *Epidemics*, 2023, 42:100666 — 可支撑"聚合数据信息局限"论点（也是伪造文献 [2] 张冠李戴的真实论文）

## 五、补充验证（2026-07-25 第二轮）

| 引用 | 结论 | 证据 |
|------|------|------|
| **Ho F, Parag KV, Adam DC, Lau EHY, Cowling BJ, Tsang TK.** Accounting for the Potential of Overdispersion in Estimation of the Time-varying Reproduction Number. *Epidemiology*, 2023, 34(2):201-205 | ✅ 真实，**最接近的前人工作，必须引用并对比** | DOI: 10.1097/EDE.0000000000001563；PMID: 36722802。负二项框架同时估计 Rt 与时变 kt，应用于香港 COVID 2020-2021 汇总数据。关键实证：两波起始 kt<0.5，大聚集期间 kt 骤降至 ~0.4——可作 EpiRadar 真实数据 k(t) 估计的外部参照 |
| **Bhatia S, Wardle J, Nash RK, Nouvellet P, Cori A.** Extending EpiEstim to estimate the transmission advantage of pathogen variants in real-time. *Epidemics*, 2023, 44:100692 | ✅ 真实，**TAI 方法学直接相关，建议引用** | 在多篇 2023-24 论文参考文献中交叉确认。Epidemics 44 卷真实存在（注意：伪造文献 [2] 声称的 "44:100666" 中卷号恰好是本卷，文章号张冠李戴） |
| Adam DC et al. Nat Med, 2020 | ✅ 已复核 | DOI 10.1038/s41591-020-1092-0；PMID 32943787；pp. 1714–1719。k = 0.43 (0.29–0.67) 或 cluster model k = 0.33 (0.14–0.98) |

**对论文的新颖性定位修正（审稿意见 #4）：**
- Ho et al. (2023) 已是负二项框架下 Rt+kt 联合估计的发表工作（离线贝叶斯，香港数据）。
- EpiRadar 的差异化定位应改为：① 实时/在线部署导向；② MCMC 参照下的后验近似质量评估 + 分块 K-fold 模型选择；③ 系统的可识别性模拟研究（三噪声场景）与 CI 经验覆盖率的诚实量化；④ 多国多病原真实数据验证。
- "no existing tool enables time-varying k estimation from aggregate data" 的表述**必须删除**。
