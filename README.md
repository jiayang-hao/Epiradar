# EpiRadar — 真实数据重做版

**目标**：基于公开监测数据，量化 k(t) 从汇总数据可估的边界，达到 Epidemics / BMC Medicine 投稿标准。

## 快速开始

```bash
conda activate epiradar
cd D:\epiradar_project\code

# 评审修订一键流水线（推荐 --quick 验收）
python run_revision_pipeline.py --quick

# 全量模拟 20×4 场景
python run_revision_pipeline.py
```

## 目录

```
code/            核心脚本（含 run_revision_pipeline.py）
data/            OWID / ECDC / FluNet + china_xbb_cases.npy
docs/            论文 v5.1 + REVISION_CHECKLIST.md
results/         全部 CSV / 图 / JSON 产出
```

## 修订状态

见 [`docs/REVISION_CHECKLIST.md`](docs/REVISION_CHECKLIST.md)

