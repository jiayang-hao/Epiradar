# GitHub 发布指南

目标仓库：`https://github.com/jiayang-hao/EpiRadar`（论文 §2.8 / Cover letter 已预留）

## 前置条件

- ✅ **Git for Windows 2.55** 已安装（`C:\Program Files\Git\cmd\git.exe`）
- ✅ **本地提交就绪**：`7de56e8`（全量 20×4）+ `891e157`（发布文档）
- ✅ **remote 已配置**：`origin → https://github.com/jiayang-hao/EpiRadar.git`
- ⚠️ **远程仓库尚未创建**（访问返回 404）；需先在 github.com 建空库
- ⚠️ **Cursor Agent 终端无法直连 github.com:443**；请在本机 PowerShell / GitHub Desktop 中执行推送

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
gh repo create jiayang-hao/EpiRadar --public --source=. --remote=origin --description "Time-varying k(t) from aggregate surveillance — identifiability limits"

# 2. 若仓库已存在，仅添加 remote
git remote add origin https://github.com/jiayang-hao/EpiRadar.git

# 3. 提交当前状态（含全量 20×4 结果后）
git add README.md requirements.txt pyproject.toml LICENSE tests/ results/ docs/ code/ data/public/processed/ env/
git status   # 确认无 raw 大文件
git commit -m "Release: full 20x4 simulation + reproducibility package"
git push -u origin master
```

## 发布前检查清单

- [x] `pytest` → 29/29 通过
- [x] 全量 20×4 已完成（`simulation_summary.csv` n=20/场景）
- [ ] 在 github.com 创建空仓库 `jiayang-hao/EpiRadar`
- [ ] 本机执行 `powershell -ExecutionPolicy Bypass -File scripts/publish_github.ps1`
- [ ] README / Cover letter 中 repo URL 可访问

## 无 gh CLI 时的替代方案

1. 在 github.com 手动 New repository → `jiayang-hao/EpiRadar`
2. GitHub Desktop → Add existing repository → Push
3. 或使用网页 Upload（不推荐，丢失 git 历史）
