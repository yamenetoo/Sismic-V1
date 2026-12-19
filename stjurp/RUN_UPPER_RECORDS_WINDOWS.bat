@echo off
cd /d "%~dp0"
echo Research demonstration - predicting next genuine upper-record waiting time, not earthquake alerts.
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
".venv\Scripts\python.exe" run_upper_records.py --minimum 50 %*
if errorlevel 1 goto failed
echo Results are saved in upper_record_results or the selected output directory.
pause
exit /b 0
:failed
echo Execution failed. Read the error above.
pause
exit /b 1
