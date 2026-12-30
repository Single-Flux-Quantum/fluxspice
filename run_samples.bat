@echo off
setlocal enabledelayedexpansion
chcp 65001 >nul 2>&1

echo =======================================================================
echo          FluxSPICE: Official Sample Simulation Runner
echo =======================================================================

set CLI_BIN=
if exist "build\fluxspice-cli.exe" (
    set "CLI_BIN=build\fluxspice-cli.exe"
) else if exist "build\Release\fluxspice-cli.exe" (
    set "CLI_BIN=build\Release\fluxspice-cli.exe"
) else if exist "bin\fluxspice-cli.exe" (
    set "CLI_BIN=bin\fluxspice-cli.exe"
) else if exist "..\build\fluxspice-cli.exe" (
    set "CLI_BIN=..\build\fluxspice-cli.exe"
) else if exist "fluxspice-cli.exe" (
    set "CLI_BIN=fluxspice-cli.exe"
)

if "%CLI_BIN%"=="" (
    echo [ERROR] No binary found. Build first with: cmake -S . -B build -DCMAKE_BUILD_TYPE=Release ^&^& cmake --build build --parallel
    exit /b 1
)

echo [*] Using CLI binary: %CLI_BIN%
echo.

if not exist "sample_waveforms" mkdir sample_waveforms

echo [SAMPLE 1] Simulating ISCAS-85 c17 Benchmark [Threads=1]...
%CLI_BIN% -v -t 1 -o sample_waveforms\c17_waveforms.csv circuits\c17.cir
if %errorlevel% neq 0 (
    echo [FAILED] Sample 1 c17 simulation failed!
    exit /b %errorlevel%
)
echo [+] Sample 1 PASSED.
echo.

echo [SAMPLE 2] Simulating 2-Bit SFQ ALU Core [Threads=1]...
%CLI_BIN% -v -t 1 -o sample_waveforms\alu_waveforms.csv circuits\alu.cir
if %errorlevel% neq 0 (
    echo [FAILED] Sample 2 alu simulation failed!
    exit /b %errorlevel%
)
echo [+] Sample 2 PASSED.
echo.

echo [SAMPLE 3] Simulating Brent-Kung 4-bit Parallel Prefix Adder [Threads=4]...
%CLI_BIN% -v -t 4 -o sample_waveforms\brent_kung_waveforms.csv circuits\brent_kung_4b.cir
if %errorlevel% neq 0 (
    echo [FAILED] Sample 3 brent_kung_4b simulation failed!
    exit /b %errorlevel%
)
echo [+] Sample 3 PASSED.
echo.

echo [SAMPLE 4] Simulating 8-bit Synchronous SFQ Shift Register [Threads=2]...
%CLI_BIN% -v -t 2 -o sample_waveforms\shift_reg_waveforms.csv circuits\shift_register_left.cir
if %errorlevel% neq 0 (
    echo [FAILED] Sample 4 shift_register_left simulation failed!
    exit /b %errorlevel%
)
echo [+] Sample 4 PASSED.
echo.

echo [SAMPLE 5] Simulating Kogge-Stone 4-bit Fast Adder [Threads=4]...
%CLI_BIN% -v -t 4 -o sample_waveforms\kogge_stone_waveforms.csv circuits\kogge_stone_4b.cir
if %errorlevel% neq 0 (
    echo [FAILED] Sample 5 kogge_stone_4b simulation failed!
    exit /b %errorlevel%
)
echo [+] Sample 5 PASSED.
echo.

echo =======================================================================
echo   [SUCCESS] All 5 FluxSPICE sample simulations completed cleanly!
echo   Waveform CSV traces exported to: sample_waveforms\
echo =======================================================================
exit /b 0
