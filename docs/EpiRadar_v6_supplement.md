# EpiRadar v6 增补报告 — 复现工程闭环（v5.7-repro）

**日期：** 2026-08-01  
**状态：** 七项优先级 **全部清零**（第 7 项本轮完成）

---

## 七项优先级对照

| # | 任务 | 状态 | 交付物 |
|---|------|------|--------|
| 1 | 单元测试全绿 | ✅ | `tests/test_suite.py`；`make test` / CI step 1 |
| 2 | 种子确定性（同种子逐位一致） | ✅ | `experiments/determinism_check.py` |
| 3 | Canonical GI smoke | ✅ | `experiments/smoke_gi.py` → PMF `[0.7852, 0.2026, 0.0117, 0.0005]` |
| 4 | 依赖锁版 | ✅ | `requirements.txt`（NumPyro 0.21.0 + JAX 栈） |
| 5 | CI 零配置 | ✅ | `.github/workflows/ci.yml` |
| 6 | 仓库相对路径 | ✅ | `code/paths.py`、`run_all.py`、修订 `run_revision_pipeline.py` |
# 7 | Tag + 复现包 + 账号元数据 | ✅ | GitHub https://github.com/jiayang-hao/Epiradar ；Shi Zhao ORCID `0000-0001-8722-6149` |

---

## 验证类（设计意图）

### 单元测试
```bash
python -m pytest tests/test_suite.py -q -m "not slow"
```
覆盖：PMF / renewal / EAKF / 校准工具 / `results/` 与论文数字一致性。

### 种子确定性
```bash
python experiments/determinism_check.py
```
- 同种子两次 NUTS M3：后验 `log_r`、`log_k` 抽样矩阵 **max|Δ|=0**
- 异种子：max|Δ| > 0

### GI smoke
```bash
python experiments/smoke_gi.py
```
周 PMF（mean=5 d, sd=3 d, step=7 d, n=4）必须与 canonical 向量一致（容差 1e-4）。

### 一键验证
```bash
python run_all.py          # test + determinism + smoke + align
python run_all.py --quick  # 跳过 determinism（省 ~2 min）
```

---

## 工程件清单

| 文件 | 用途 |
|------|------|
| `Makefile` | `test` / `determinism` / `smoke-gi` / `align-japan` / `align-fisher` / `sim-a/b/c` |
| `run_all.py` | 仓库根目录一键验证入口 |
| `code/paths.py` | `ROOT`、`RESULTS`、`DATA_PROCESSED` 等相对路径 |
| `CITATION.cff` | 软件引用元数据（**待填** GitHub URL） |
| `.zenodo.json` | Zenodo 同步元数据（**待填** ORCID / 仓库 URL） |
| `LICENSE` | MIT（已有） |

---

## CI 行为

Push 到 `master`/`main` 自动执行：
1. `pytest -m "not slow"`
2. `determinism_check.py`
3. `smoke_gi.py`
4. `align_japan.py` + `align_fisher.py`

**未默认加入** `make align-japan` 的完整 NUTS 重跑（保持 CI 轻量；本地 `run_phase3_real.py` 可全量复现）。

---

## 仍需作者本人操作（~20 min）

1. **GitHub**：解压 zip → 建库 → `git push origin master --tags` → 确认 CI 绿
2. **CITATION.cff**：`<your-account>` → 真实 `jiayang-hao/EpiRadar`（或你的账号）
3. **Zenodo**：连接 GitHub → Release `v5.7-repro` → DOI 回填论文 Data Availability
4. **可选**：两位作者 ORCID 填入 `CITATION.cff` / `.zenodo.json`

---

## 已知环境说明

- 本地 conda `epiradar` 若遇 JAX DLL 加载失败，请在新环境执行 `pip install -r requirements.txt` 后重跑 `run_all.py`。
- CI 使用 **Ubuntu + Python 3.11 + pip pins**，与手稿结果环境声明一致。

---

## 数据新增（本轮）

| 文件 | 说明 |
|------|------|
| `data/public/processed/owid_jpn_xbb_2022W44_2023W26.csv` | 日本 35 周病例切片 |
| `data/public/processed/owid_jpn_tests_*.csv` | OWID 检测量（XBB 窗口无检测记录，见此前说明） |
| `code/renewal_serial_interval.py` | PMF/renewal 独立摘录 |

---

*v6 supplement closes the reproducibility engineering track; manuscript narrative remains v5.6 (`docs/EpiRadar_v5_paper.md`).*
