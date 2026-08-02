# Publish v5.7-repro — GitHub only (no Zenodo required)

## 1. Push code and tag

```powershell
cd D:\epiradar_project
# Clash 用户：PUSH_v57.bat 已内置 :7890 代理
git remote set-url origin https://github.com/jiayang-hao/Epiradar.git
git -c http.proxy=http://127.0.0.1:7890 push -u origin master --tags
```

Verify: https://github.com/jiayang-hao/Epiradar

## 2. GitHub Release（**推荐，替代 Zenodo**）

浏览器打开（需登录 GitHub）：

https://github.com/jiayang-hao/Epiradar/releases/new?tag=v5.7-repro

- **Title:** `v5.7-repro`
- **Description:** Reproducibility release — determinism audit, CI, MHLW tests, see `docs/EpiRadar_v6_supplement.md`
- **Attach asset（可选）:** 上传桌面 `EpiRadar_v5.7-repro.zip` 作为离线备份
- **Publish release**

## 3. 论文如何引用（无 Zenodo DOI）

**Software（推荐）：** 使用 GitHub 自动生成的 Citation（仓库页 → 右侧 **Cite this repository**），或直接写：

> Hao J, Zhao S. EpiRadar v5.7-repro [software]. GitHub: https://github.com/jiayang-hao/Epiradar (release tag v5.7-repro), 2026.

**Data availability 句（已写入 §2.9）：** 仅 GitHub + tag，不提 Zenodo。

## 4. Zenodo（可选，网络可达时再做）

若日后能访问 zenodo.org：Account → GitHub → 同步本仓库 → 从 Release 自动 mint DOI → 再补一句进论文。  
**不阻塞投稿** — Epidemics / BMC Medicine 均接受 GitHub 公开代码 + release tag。

## Troubleshooting

| Error | Fix |
|-------|-----|
| `connection reset` | 开 Clash → 运行 `PUSH_v57.bat` |
| 无 `gh` CLI | 用浏览器手动发 Release（§2） |
