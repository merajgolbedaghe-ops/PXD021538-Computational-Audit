@echo off
setlocal
cd /d "%~dp0"
if not exist ".venv\Scripts\python.exe" (
  echo Virtual environment not found.
  echo Run: py -3.14 -m venv .venv
  echo Then: .venv\Scripts\activate.bat
  exit /b 1
)
.venv\Scripts\python.exe -m unittest discover -s tests -v
endlocal
