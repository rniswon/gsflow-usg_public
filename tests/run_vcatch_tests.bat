@echo off
setlocal
pushd "%~dp0"
if errorlevel 1 exit /b 1
set "RUN_FAILED=0"
set "PAUSE_AT_END=1"
if /I "%~1"=="--no-pause" set "PAUSE_AT_END=0"
if not "%~1"=="" if /I not "%~1"=="--no-pause" (
  echo Usage: run_vcatch_tests.bat [--no-pause]
  popd
  exit /b 2
)
set "WINDOWS_POWERSHELL=%SystemRoot%\System32\WindowsPowerShell\v1.0\powershell.exe"
if not exist "%WINDOWS_POWERSHELL%" (
  echo FAILED: Windows PowerShell is required. See tests\README.md.
  set "RUN_FAILED=1"
  goto finish
)
"%WINDOWS_POWERSHELL%" -NoLogo -NoProfile -NonInteractive -ExecutionPolicy Bypass -File "scripts\check_windows_dependencies.ps1" -Executable "bin\gsflow-usg.exe"
if errorlevel 1 (
  set "RUN_FAILED=1"
  goto finish
)
echo Running four V-catchment models using tests\bin\gsflow-usg.exe.
echo Comparing new output with each model's test-out folder.
call :run_case all_recharge
call :run_case all_recharge_uzf
call :run_case mix
call :run_case mix_uzf
:finish
echo.
if "%RUN_FAILED%"=="0" (
  echo PASSED: all four models reproduced the saved test-out results.
) else (
  echo FAILED: installation or saved-results checks. See each model's output folder.
)
popd
if "%PAUSE_AT_END%"=="1" pause
exit /b %RUN_FAILED%
:run_case
echo.
echo Running %~1...
if not exist "v_catchment_2\%~1\vcatch2_cont.control" (
  echo FAILED: missing %~1 model control file.
  set "RUN_FAILED=1"
  exit /b 1
)
pushd "v_catchment_2\%~1"
if errorlevel 1 (
  set "RUN_FAILED=1"
  exit /b 1
)
if not exist output mkdir output
if not exist output goto case_failed
rem Remove the old comparison output so a stale result cannot pass.
if exist "output\vcatch2.gag1.go" del /q "output\vcatch2.gag1.go"
if exist "output\vcatch2.gag1.go" goto case_failed
rem Keep argv[0] relative: the model's command-line parser expects this.
"..\..\bin\gsflow-usg.exe" vcatch2_cont.control > "output\vcatch_run.log" 2>&1
if errorlevel 1 goto case_failed
"%SystemRoot%\System32\findstr.exe" /C:"Normal termination of simulation" "output\vcatch_run.log" >nul
if errorlevel 1 goto case_failed
"%WINDOWS_POWERSHELL%" -NoLogo -NoProfile -NonInteractive -ExecutionPolicy Bypass -File "..\..\scripts\compare_vcatch_results.ps1" -ModelDirectory "." > "output\vcatch_compare.log" 2>&1
if errorlevel 1 goto case_failed
type "output\vcatch_compare.log"
echo Results: v_catchment_2\%~1\output
popd
exit /b 0
:case_failed
echo FAILED: %~1. See output\vcatch_run.log and output\vcatch_compare.log.
set "RUN_FAILED=1"
popd
exit /b 1
