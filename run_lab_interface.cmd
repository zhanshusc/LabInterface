@echo off
setlocal
set "LAB_INTERFACE_PYTHON=%USERPROFILE%\anaconda3\envs\LabInterface\python.exe"
if not exist "%LAB_INTERFACE_PYTHON%" (
    echo LabInterface conda environment was not found at "%LAB_INTERFACE_PYTHON%".
    exit /b 1
)
cd /d "%~dp0LabInterfaceApp"
"%LAB_INTERFACE_PYTHON%" "%~dp0LabInterfaceApp\lab_interface.py" %*
