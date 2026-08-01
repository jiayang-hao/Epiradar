@echo off
cd /d D:\epiradar_project
echo === EpiRadar v5.7-repro push ===
git remote set-url origin https://github.com/jiayang-hao/Epiradar.git
git push -u origin master --tags
if errorlevel 1 (
  echo PUSH FAILED - try VPN/mobile hotspot, then re-run this script.
  exit /b 1
)
echo.
echo OK: https://github.com/jiayang-hao/Epiradar
echo Next: GitHub Releases -^> v5.7-repro, then Zenodo GitHub sync
pause
