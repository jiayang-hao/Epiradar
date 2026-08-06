# M8 对账转运包：表 3（canonical 滚动 WIS）原始管线与产物

**来源**：本包由产生表 3 数字的原始沙箱会话直接导出。仓库路径：`experiments/rolling_wis_canonical/`。

## 1. 原始管线（不是重建）

- `scripts/run_align.py` —— 滚动起点预测原始生产脚本。
  - 数据：`data/owid_jpn_xbb_2022W44_2023W26.csv`（35 周）；
  - origins 13–31（共 19 个），horizons 1–4；
  - NUTS：**warmup 1000 / samples 1000 / 4 chains**（全窗主拟合另为 1000/2000/4）；
  - 分位数：**23 水平**；cori：`SIGMA_RW = 0.20`。
- `scripts/score_align.py` —— WIS + 配对 block bootstrap。
- `epiradar_core/` —— 产出时刻模块快照。

## 2. 与重建脚本的关系

| | Canonical（本目录） | 重建 `code/run_rolling_wis_japan.py` |
|---|---|---|
| 用途 | **表 3 / §4.2** | 交叉验证 / conformal 转储 |
| NUTS | 1000/1000/4 | 400/600/2 |
| 分位 | 23 | 3 |
| 是否进正文绝对 WIS | 是 | **否** |

英文说明见同目录 `README.md`。
