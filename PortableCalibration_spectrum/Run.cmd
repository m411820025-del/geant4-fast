@echo off
setlocal
pushd "%~dp0"
if exist "%CD%\data\G4EMLOW9.0" (
  set "GEANT4_DATA_DIR=%CD%\data"
  set "G4LEDATA=%CD%\data\G4EMLOW9.0"
  set "G4ENSDFSTATEDATA=%CD%\data\G4ENSDFSTATE3.0"
  set "G4LEVELGAMMADATA=%CD%\data\PhotonEvaporation6.1.2"
)
set "PROGRAM=exampleB1.exe"
if exist "build-win\exampleB1.exe" set "PROGRAM=build-win\exampleB1.exe"
if not exist "%PROGRAM%" (
  echo Build the program with windows\Build.ps1 first.
  popd
  exit /b 1
)
"%PROGRAM%" %*
set "RESULT=%ERRORLEVEL%"
popd
exit /b %RESULT%
