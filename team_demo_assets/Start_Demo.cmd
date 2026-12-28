@echo off
setlocal
chcp 65001 >nul
powershell.exe -NoProfile -ExecutionPolicy Bypass -File "%~dp0demo_runtime.ps1" -Action Launch
if errorlevel 1 (
  echo.
  echo Demo startup failed. See README_START_HERE.md for help.
  pause
)
endlocal
