@echo off
REM Windows entry point for run.py. Prefer this repo's .venv interpreter so the
REM launcher works from Explorer and tools that do not activate the environment.
REM Fall back to "python" for an activated Conda or system environment.
REM
REM Usage (same arguments as run.py itself — see its own --help):
REM     run.bat                    MOC-only (default): discovers every populated
REM                                assay under DATA\, computes and outputs only MOC,
REM                                no viewer
REM     run.bat --runFull          the full analysis: every colocalization metric,
REM     run.bat runFull            representative panels, and the HTML viewer
REM                                (either spelling works)
REM     run.bat --assay PLA        just PLA's own chain
REM     run.bat --run-dir <path>   attach to an existing run.py-created folder
REM
REM See "Running on Windows" in README.md for setup (pip install -r requirements.txt).

setlocal
cd /d "%~dp0"
if exist "%~dp0.venv\Scripts\python.exe" (
    set "PYTHON=%~dp0.venv\Scripts\python.exe"
) else (
    set "PYTHON=python"
)
"%PYTHON%" run.py %*
if errorlevel 1 (
    echo.
    echo run.py exited with an error - see the output above.
    exit /b %errorlevel%
)
endlocal
