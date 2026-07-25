# Push EpiRadar to GitHub (run after installing Git for Windows)
# Usage: powershell -ExecutionPolicy Bypass -File scripts/publish_github.ps1

$ErrorActionPreference = "Stop"
$Root = Split-Path -Parent (Split-Path -Parent $MyInvocation.MyCommand.Path)
Set-Location $Root

$git = @(
    "C:\Program Files\Git\cmd\git.exe",
    "C:\Program Files\Git\bin\git.exe"
) | Where-Object { Test-Path $_ } | Select-Object -First 1

if (-not $git) {
    Write-Error "Git not found. Install from https://git-scm.com/download/win then retry."
}

& $git status -sb
Write-Host "`nStaging publishable files (raw data excluded by .gitignore)..."
& $git add README.md LICENSE requirements.txt pyproject.toml tests/ docs/ code/ results/ data/public/processed/ env/ .gitignore
& $git status -sb

$msg = @"
Release: full 20x4 simulation + reproducibility package

- simulation_summary.csv: 20 replicates x 4 scenarios
- benchmark_timing.csv, sensitivity_extended.csv
- pytest 29/29; data_dictionary.md; v5.2 paper numbers aligned
"@

& $git commit -m $msg
Write-Host "`nNext: create repo at https://github.com/new (HaoJiayang/EpiRadar)"
Write-Host "Then: git remote add origin https://github.com/HaoJiayang/EpiRadar.git"
Write-Host "      git push -u origin master"
