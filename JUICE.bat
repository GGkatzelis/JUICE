@echo off
rem JUICE launcher: opens the JUICE start window.  Every run is a NEW, independent window and
rem returns immediately, so another window can be opened while others are still open.
rem A file dropped on this launcher (or its shortcut) opens straight in the right window:
rem   .cs -> results viewer, .study.json -> study window, .experiment.json -> experiment window.
rem
rem Python is looked for in this order, and the first one that HAS JUICE's packages is taken:
rem   1. <JUICE folder>\.venv            (the README's install)
rem   2. <JUICE folder>\..\..\.venv      (one environment shared by several projects)
rem   3. python on the PATH
rem Until 30 Nov 2026 the first environment that existed was taken unchecked and started with
rem pythonw (no console): one without PyQt6 gave no window and no message (F. Rohrer).
setlocal EnableDelayedExpansion
set "HERE=%~dp0"
rem the 'juice' package is in this folder
set "PYTHONPATH=%HERE:~0,-1%;%PYTHONPATH%"
set "CHECK=import importlib.util as u, sys; sys.exit(0 if all(u.find_spec(m) for m in ('PyQt6', 'numba', 'scipy', 'pandas', 'matplotlib', 'juice')) else 1)"
set "PYW="
for %%D in ("%HERE%.venv\Scripts" "%HERE%..\..\.venv\Scripts") do (
    if not defined PYW if exist "%%~D\pythonw.exe" (
        "%%~D\python.exe" -c "!CHECK!" >nul 2>&1 && set "PYW=%%~D\pythonw.exe"
    )
)
if not defined PYW (
    python.exe -c "!CHECK!" >nul 2>&1 && set "PYW=pythonw.exe"
)
if not defined PYW (
    echo.
    echo JUICE did not start: no Python environment with its packages was found
    echo ^(PyQt6, numba, scipy, pandas, matplotlib^).
    echo.
    echo Looked in:  !HERE!.venv
    echo             !HERE!..\..\.venv
    echo             python on the PATH
    echo.
    echo Set it up as the README says ^(section Install^), in the JUICE folder:
    echo     python -m venv .venv
    echo     .venv\Scripts\activate
    echo     pip install -e .
    echo.
    pause
    exit /b 1
)
start "" "%PYW%" -m juice.gui.juice_start %*
endlocal
