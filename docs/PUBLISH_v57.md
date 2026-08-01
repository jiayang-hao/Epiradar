# Publish v5.7-repro to GitHub + Zenodo (run on your machine when GitHub is reachable)

## 1. Push code and tag

```powershell
cd D:\epiradar_project
git remote set-url origin https://github.com/jiayang-hao/Epiradar.git
git push -u origin master --tags
```

Verify: https://github.com/jiayang-hao/Epiradar  
CI should start automatically (`.github/workflows/ci.yml`).

## 2. GitHub Release (optional but recommended for Zenodo)

If `gh` is installed and authenticated:

```powershell
gh release create v5.7-repro --title "v5.7-repro" --notes "Reproducibility release: determinism audit, CI, repo-relative paths. See docs/EpiRadar_v6_supplement.md."
```

Or manually: GitHub → Releases → Draft new release → choose tag `v5.7-repro`.

## 3. Zenodo (browser, ~5 min)

1. Log in at https://zenodo.org with GitHub OAuth.
2. Account → **GitHub** → enable sync for `jiayang-hao/Epiradar`.
3. When GitHub Release `v5.7-repro` appears, Zenodo creates a deposit automatically.
4. Copy the DOI (e.g. `10.5281/zenodo.XXXXXXX`) into `docs/EpiRadar_v5_paper.md` § Data availability.

## 4. After DOI is assigned

```powershell
# Edit paper Data availability line, then:
git add docs/EpiRadar_v5_paper.md
git commit -m "docs: add Zenodo DOI to Data availability"
git push origin master
```

## Troubleshooting

| Error | Fix |
|-------|-----|
| `schannel` / `connection reset` | VPN or mobile hotspot; retry `git push` |
| `Host key verification failed` (SSH) | Use HTTPS remote (step 1) |
| Repo name | GitHub slug is `Epiradar` (redirects from `EpiRadar`) |
