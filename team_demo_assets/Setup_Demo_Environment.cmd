@echo off
setlocal
chcp 65001 >nul
powershell.exe -NoProfile -ExecutionPolicy Bypass -File "%~dp0demo_runtime.ps1" -Action Setup
echo.
pause
endlocal
