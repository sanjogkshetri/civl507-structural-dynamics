@echo off
cd /d "%~dp0"
py -3.12 -m venv .venv
if errorlevel 1 (echo Install Python 3.12 and check Add Python to PATH & pause & exit /b 1)
call .venv\Scripts\activate.bat
python -m pip install --upgrade pip
python -m pip install -r requirements.txt
if errorlevel 1 (echo Installation failed & pause & exit /b 1)
python -c "import openseespy.opensees as ops; print('OpenSeesPy import OK')"
pause
