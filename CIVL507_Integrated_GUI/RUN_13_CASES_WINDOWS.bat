@echo off
cd /d "%~dp0"
python run_all_13_cases.py
if errorlevel 1 (
 echo ERROR: check the message above.
 pause
 exit /b 1
)
echo Completed 65 OpenSeesPy time-history analyses.
pause
