@echo off
cd /d D:\epiradar_project
set HTTP_PROXY=http://127.0.0.1:7890
set HTTPS_PROXY=http://127.0.0.1:7890
echo === EpiRadar v5.7-repro push (Clash proxy :7890) ===
git remote set-url origin https://github.com/jiayang-hao/Epiradar.git
git -c http.proxy=http://127.0.0.1:7890 -c https.proxy=http://127.0.0.1:7890 push -u origin master --tags
if errorlevel 1 (
  echo PUSH FAILED - try VPN/mobile hotspot, then re-run this script.
  exit /b 1
)
echo.
echo OK: https://github.com/jiayang-hao/Epiradar
echo Next: GitHub Releases -^> v5.7-repro, then Zenodo GitHub sync
pause
