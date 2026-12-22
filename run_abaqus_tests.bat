@echo off
setlocal EnableExtensions DisableDelayedExpansion
rem Author: Jan Machacek, jan-machacek@outlook.com
rem 22.12.2026, J. Machacek - Run and verify all Abaqus/Standard jobs
set "root=%~dp0"
set "abq=abaqus"
if not "%~1"=="" set "abq=%~1"
:new_run
set "work=%root%runs\abq-%RANDOM%-%RANDOM%"
if exist "%work%" goto new_run
mkdir "%work%" || exit /b 1
pushd "%work%" || exit /b 1
echo Results in "%work%"
call "%abq%" python "%root%tools\bundle.py" user.for
if errorlevel 1 goto setup_error
if not exist user.for goto setup_error
set /a failed=0
for %%J in (ssc_oedometer ssc_triaxial) do call :run %%J
echo.
echo Failed jobs: %failed%
echo Logs and output in "%work%"
popd
exit /b %failed%

:run
echo.
echo ==== %1 ====
copy /y "%root%examples\abaqus\%1.inp" "%1.inp" >nul || goto failed_job
call "%abq%" job=%1 input=%1.inp user=user.for cpus=1 interactive >"%1-launch.log" 2>&1
if errorlevel 1 goto failed_job
if not exist "%1.odb" goto failed_job
findstr /i /c:"THE ANALYSIS HAS COMPLETED SUCCESSFULLY" "%1.sta" >nul || goto failed_job
call "%abq%" python "%root%tests\check_results.py" "%1.odb" >"%1-check.log" 2>&1
if errorlevel 1 goto failed_job
findstr /x /c:"PASS %1" "%1-check.log" >nul || goto failed_job
type "%1-check.log"
exit /b 0

:failed_job
echo FAIL %1. See %1-launch.log, %1.msg, %1.dat and %1-check.log.
if exist "%1-check.log" type "%1-check.log"
set /a failed+=1
exit /b 0

:setup_error
echo Could not prepare user.for. Run from an Abaqus command prompt or pass the launcher as argument 1.
popd
exit /b 1
