@echo off
cd /d D:\epiradar_project
set HTTP_PROXY=http://127.0.0.1:7890
set HTTPS_PROXY=http://127.0.0.1:7890
echo === EpiRadar v6.0-submission push (Clash :7890) ===
git remote set-url origin https://github.com/jiayang-hao/Epiradar.git
git -c http.proxy=http://127.0.0.1:7890 -c https.proxy=http://127.0.0.1:7890 -c http.version=HTTP/1.1 push -u origin master
if errorlevel 1 (
  echo BRANCH PUSH FAILED
  exit /b 1
)
git -c http.proxy=http://127.0.0.1:7890 -c https.proxy=http://127.0.0.1:7890 -c http.version=HTTP/1.1 push origin v6.0-submission
if errorlevel 1 (
  echo TAG PUSH FAILED
  exit /b 1
)
echo OK: https://github.com/jiayang-hao/Epiradar/releases/tag/v6.0-submission
pause
