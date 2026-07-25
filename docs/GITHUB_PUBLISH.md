# GitHub 发布指南

目标仓库：`https://github.com/HaoJiayang/EpiRadar`（论文 §2.8 / Cover letter 已预留）

## 前置条件

- ✅ **Git for Windows 2.55** 已安装（`C:\Program Files\Git\cmd\git.exe`）
- ⚠️ **gh CLI** 安装因网络失败（`0x80072efd`）；可手动在 github.com 建库后 `git push`，或稍后 `winget install GitHub.cli`

## 仓库内容策略

| 路径 | 是否入库 | 说明 |
|------|---------|------|
| `code/`, `tests/`, `docs/`, `results/` | ✅ | 可复现核心 |
| `data/public/processed/` | ✅ | 小体积处理后数据 |
| `data/public/raw/` | ❌ | `.gitignore` 已排除（OWID ~98MB） |
| `data/private/` | ❌ | 敏感数据 |
| `env/environment.yml` | ✅ | conda 环境 |

克隆后需自行下载 raw 数据，见 README §Data sources。

## 一键发布（安装 git + gh 并登录后）

```powershell
cd D:\epiradar_project

# 1. 创建远程仓库（若尚未创建）
gh repo create HaoJiayang/EpiRadar --public --source=. --remote=origin --description "Time-varying k(t) from aggregate surveillance — identifiability limits"

# 2. 若仓库已存在，仅添加 remote
git remote add origin https://github.com/HaoJiayang/EpiRadar.git

# 3. 提交当前状态（含全量 20×4 结果后）
git add README.md requirements.txt pyproject.toml LICENSE tests/ results/ docs/ code/ data/public/processed/ env/
git status   # 确认无 raw 大文件
git commit -m "Release: full 20x4 simulation + reproducibility package"
git push -u origin master
```

## 发布前检查清单

- [ ] `pytest` → 29/29 通过
- [ ] `python code/run_revision_pipeline.py --skip-sim` 通过（或全量已完成）
- [ ] `results/simulation_summary.csv` 中 `n=20` 每场景
- [ ] README 中 GitHub URL 可访问
- [ ] Cover letter 中 repo URL 与 README 一致

## 无 gh CLI 时的替代方案

1. 在 github.com 手动 New repository → `HaoJiayang/EpiRadar`
2. GitHub Desktop → Add existing repository → Push
3. 或使用网页 Upload（不推荐，丢失 git 历史）
