@echo off
cd /d "%~dp0"
echo ST-JURP research demonstration. Not operational earthquake predictions.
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
".venv\Scripts\python.exe" run_iran.py %*
if errorlevel 1 goto failed
echo Results are saved in the selected output directory.
pause
exit /b 0
:failed
echo Execution failed. Read the error above. Check Python 3.10+ and Internet for dependency installation.
pause
exit /b 1
