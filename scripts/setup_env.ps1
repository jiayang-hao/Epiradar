# EpiRadar environment setup (Windows + Clash proxy :7890)
# Usage: powershell -ExecutionPolicy Bypass -File scripts/setup_env.ps1

$ErrorActionPreference = "Stop"
$Proxy = "http://127.0.0.1:7890"
$env:HTTP_PROXY = $Proxy
$env:HTTPS_PROXY = $Proxy

$Root = Split-Path -Parent (Split-Path -Parent $MyInvocation.MyCommand.Path)
Set-Location $Root

Write-Host "=== EpiRadar env setup ===" -ForegroundColor Cyan

# Python venv (fallback if conda epiradar JAX broken)
$Venv = Join-Path $Root ".venv"
if (-not (Test-Path $Venv)) {
    python -m venv $Venv
}
$Py = Join-Path $Venv "Scripts\python.exe"
& $Py -m pip install --upgrade pip
& $Py -m pip install -r requirements.txt pytest

Write-Host "`nVerify:" -ForegroundColor Green
& $Py run_all.py --quick

Write-Host "`nOptional:" -ForegroundColor Yellow
Write-Host "  MHLW tests:  $Py run_all.py fetch-mhlw"
Write-Host "  Scenario d:  $Py run_all.py S d 1 20"
Write-Host "  EpiNow2:     install R + install.packages('EpiNow2'); Rscript R/epinow2_japan.R"
