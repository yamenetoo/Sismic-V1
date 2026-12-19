@echo off
cd /d "%~dp0"
call RUN_UPPER_RECORDS_WINDOWS.bat --source github --data-dir data_from_github %*
