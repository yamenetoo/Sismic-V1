@echo off
cd /d "%~dp0"
echo Research demonstration - comparing 3 regionalizers, not earthquake alerts.
if not exist ".venv\Scripts\python.exe" (
  where py >nul 2>nul
  if errorlevel 1 (
    python -m venv .venv
  ) else (
    py -3 -m venv .venv
  )
  if errorlevel 1 goto failed
)
".venv\Scripts\python.exe" -m pip install ".[geo]"
if errorlevel 1 goto failed
".venv\Scripts\python.exe" run_regionalization.py --minimum 50 %*
if errorlevel 1 goto failed
echo Results are saved in regional_results or the selected output directory.
pause
exit /b 0
:failed
echo Execution failed. Read the error above.
pause
exit /b 1
