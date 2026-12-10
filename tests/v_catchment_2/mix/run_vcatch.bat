@echo off
setlocal
pushd "%~dp0"
if errorlevel 1 exit /b 1
if not exist output mkdir output
"..\..\bin\gsflow-usg.exe" vcatch2_cont.control
set "EXITCODE=%ERRORLEVEL%"
popd
exit /b %EXITCODE%
