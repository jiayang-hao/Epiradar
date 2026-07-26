# Push EpiRadar to GitHub
# Usage: powershell -ExecutionPolicy Bypass -File scripts/publish_github.ps1
# Prerequisite: create empty repo at https://github.com/new → jiayang-hao/EpiRadar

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

$remote = "https://github.com/jiayang-hao/EpiRadar.git"

Write-Host "=== EpiRadar GitHub publish ===" -ForegroundColor Cyan
& $git status -sb
& $git log -2 --oneline

$existing = & $git remote 2>$null
if ($existing -notcontains "origin") {
    & $git remote add origin $remote
    Write-Host "Added remote origin -> $remote"
} else {
    & $git remote set-url origin $remote
    Write-Host "Remote origin -> $remote"
}

Write-Host "`nPushing master..."
& $git push -u origin master

Write-Host "`nDone. Verify: https://github.com/jiayang-hao/EpiRadar" -ForegroundColor Green
