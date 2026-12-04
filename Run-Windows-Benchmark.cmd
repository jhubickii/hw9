@echo off
setlocal
cd /d "%~dp0" || exit /b 1
if exist second-pc.csv (
    echo second-pc.csv already exists. Move it before running again.
    goto :failed
)
echo Running HW9 on this computer. Leave this window open.
bench-par.exe --suite datasets second-pc > second-pc.partial.csv
if errorlevel 1 goto :failed
move "second-pc.partial.csv" "second-pc.csv" > nul
if errorlevel 1 goto :failed
(
    ver
    reg query "HKLM\SOFTWARE\Microsoft\Windows NT\CurrentVersion" /v DisplayVersion
) > second-pc-windows.txt
echo Done. Send back second-pc.csv and second-pc-windows.txt from this folder.
pause
exit /b 0

:failed
echo Benchmark stopped. Send the error shown above.
pause
exit /b 1
