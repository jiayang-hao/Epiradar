# EpiRadar 评审修订清单（1–2 周）

**最后更新：** 2026-07-25 ｜ **执行脚本：** `code/run_revision_pipeline.py`

| # | 任务 | 优先级 | 状态 | 产出 |
|---|------|--------|------|------|
| 1 | 模拟研究：4 场景 × 20 重复 + 汇总图 | CRITICAL | ✅ 全量已完成 | `simstudy_*.csv`, `fig_sim_*.png` |
| 2 | CI 策略：NUTS 经验覆盖率 + 校准；APF 仅点估计 | CRITICAL | ✅ | `epiradar_utils.py`, v4 已删 APF↔MCMC |
| 3 | v4 误导性验证删除；中国 daily → Discussion | CRITICAL | ✅ | `epiradar_v4_realdata_redo.py` |
| 4 | raw vs smoothed + 聚合窗口敏感性 | MAJOR | ✅ | `sensitivity_extended.csv`, `fig_s3_*.png` |
| 5 | EAKF/APF/NUTS 速度基准 | MAJOR | ✅ | `benchmark_timing.csv` (EAKF 0.007s, NUTS 21.8s) |
| 6 | Ho et al. 2023 + 新颖性重定位 | MAJOR | ✅ | `docs/EpiRadar_v5_paper.md` §1.2 |
| 7 | 「金标准」→ reference inference | MAJOR | ✅ | v5.1 全文 |
| 8 | SLIR/TAI → Future work | 中 | ✅ | v5 §4.5 |
| 9 | 文献 Guo Z 删除 | 中 | ✅ | `literature_verification.md` |
| 10 | Abstract/Table 数字对齐 CSV | 低 | ✅ 全量 20×4 | v5.2 Table 2–4 |

## 投稿前三件待办

| # | 任务 | 状态 | 说明 |
|---|------|------|------|
| A | 全量 20×4 流水线 | ✅ 完成 (~31 min) | `simulation_summary.csv` n=20/场景 |
| B | GitHub 公开 repo | 🔄 Git 已安装 | `docs/GITHUB_PUBLISH.md` + `scripts/publish_github.ps1` |
| C | Adam DC *Nat Med* 2020 | ✅ | DOI 10.1038/s41591-020-1092-0 |

## 一键复现

```bash
conda activate epiradar
cd D:\epiradar_project\code
python run_revision_pipeline.py --quick    # ~7 min 验收
python run_revision_pipeline.py            # 全量 20×4 模拟 (~1–2 h)
```

## 关键新发现（已写入论文）

- **7 日平滑严重偏 k：** 平滑 OWID 序列 mean k(t) ≈ **39** vs 原始日度 **0.025**（`sensitivity_extended.csv`）
- **速度：** EAKF **3100×** 快于 NUTS（日本 35 周）
- **场景 d：** 86% 零报告周 → 观测链断裂，部分 seed 完全不可估（`zero_frac→1.0`, NaN）

## 与 Kimi 分工

| 模块 | Kimi | 本地/Cursor |
|------|------|-------------|
| §1–2 英文润色、Cover letter | ✓ | |
| Discussion 可识别性边界表述 | ✓ | |
| Table/Figure caption | ✓ | |
| 跑数 + CSV 对齐 | | ✓ 已完成 |
| GitHub 公开 repo | | 待做 |
