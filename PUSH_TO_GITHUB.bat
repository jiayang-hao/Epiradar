@echo off
setlocal
cd /d D:\epiradar_project
set GIT=C:\Program Files\Git\cmd\git.exe

echo === EpiRadar: push to jiayang-hao/EpiRadar ===
"%GIT%" remote set-url origin https://github.com/jiayang-hao/EpiRadar.git
"%GIT%" status -sb
echo.
echo Pushing master (may prompt GitHub login)...
"%GIT%" push -u origin master --force-with-lease
if errorlevel 1 (
  echo.
  echo Push failed. Try GitHub Desktop: File - Add local repository - D:\epiradar_project
  pause
  exit /b 1
)
echo.
echo Done: https://github.com/jiayang-hao/EpiRadar
pause
