@echo off
setlocal
cd /d "%~dp0"
if not exist output mkdir output
"%~dp0..\bin\gsflow-usg.exe" usg_sagehen_cont.control
exit /b %ERRORLEVEL%
