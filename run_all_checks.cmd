@echo off
setlocal
cd /d "%~dp0"
call run_tests.cmd
if errorlevel 1 exit /b 1
call run_demo.cmd
if errorlevel 1 exit /b 1
call generate_figures.cmd
if errorlevel 1 exit /b 1
echo.
echo All available code checks completed.
echo NOTE: Demo output is synthetic and must not be reported as study findings.
endlocal
