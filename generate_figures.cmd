@echo off
setlocal
cd /d "%~dp0"
if not exist ".venv\Scripts\python.exe" (
  echo Virtual environment not found.
  echo Run: py -3.14 -m venv .venv
  echo Then: .venv\Scripts\activate.bat
  exit /b 1
)
.venv\Scripts\python.exe -u reproduce_all_figures.py
if errorlevel 1 exit /b 1
echo.
echo Manuscript figures regenerated in figures\generated
endlocal
