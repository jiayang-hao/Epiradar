# 可选交付物（v6 清单扩展）

**环境：** `D:\epiradar_project\.venv`（`scripts/setup_env.ps1` 已创建）

## 1. 账号元数据（第 7 项）

| 项 | 值 |
|---|---|
| GitHub | https://github.com/jiayang-hao/Epiradar |
| Shi Zhao ORCID | https://orcid.org/0000-0001-8722-6149 |
| Jiayang Hao ORCID | 未公开检索到 — 注册后填入 `CITATION.cff` |

## 2. MHLW 日本检测量（S2 时变 ρ 锚定）

| 文件 | 说明 |
|------|------|
| `data/public/raw/mhlw/pcr_tested_daily.csv` | 厚劳省 PCR 单日检测人数 |
| `data/public/processed/mhlw_jpn_tests_weekly.csv` | 159 周全国合计 |
| `data/public/processed/mhlw_jpn_tests_xbb_2022W44_2023W26.csv` | XBB 35 周对齐；**16 周有检测**（2022-W44–2023-W06），`rho_proxy≈0.46–0.91` |

刷新：`python run_all.py fetch-mhlw`

## 3. 场景 d 全量 20 种子

已提交：`results/simstudy_d.csv`（20/20 行，seed 6 不可识别保留）

重跑：`python run_all.py S d 1 20`

## 4. R EpiNow2 三方同图

脚本：`R/epinow2_japan.R` → `results/epinow2_jpn_rt.csv`

```r
install.packages(c("EpiNow2", "data.table"))
# 在仓库根目录：
# Rscript R/epinow2_japan.R
```

R 未在 PATH 中检测到；安装后运行上述命令即可。

## 5. 一键验证

```powershell
D:\epiradar_project\.venv\Scripts\python.exe run_all.py
```

已通过：pytest 30/30 + determinism max|Δ|=0 + GI smoke + align。
