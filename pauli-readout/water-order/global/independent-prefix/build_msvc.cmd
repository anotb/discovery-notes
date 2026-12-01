@echo off
call "%~1" >nul
if errorlevel 1 exit /b 1
cl /nologo /std:c++17 /EHsc /O2 %~4 "%~2" /Fe:"%~3" /Fo:"%~3.obj"
