@echo off
setlocal
cd /d "%~dp0"

if exist "%USERPROFILE%\miniconda3\envs\fallpose\python.exe" (
  "%USERPROFILE%\miniconda3\envs\fallpose\python.exe" emg_gui.py
) else (
  python emg_gui.py
)
