@echo off
setlocal
cd /d "%~dp0"
if not exist ".venv\Scripts\python.exe" (
  echo Virtual environment not found.
  echo Run: py -3.14 -m venv .venv
  echo Then: .venv\Scripts\activate.bat
  exit /b 1
)
.venv\Scripts\python.exe reanalysis_pipeline.py --input data\demo\sample_level_xic_template.csv --output-dir results\demo_synthetic
if errorlevel 1 exit /b 1
echo.
echo Demo completed. This is SYNTHETIC output, not study evidence.
echo Check results\demo_synthetic\QC_report.txt
endlocal
