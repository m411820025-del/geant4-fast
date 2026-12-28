[CmdletBinding(DefaultParameterSetName="Existing")]
param(
    [Parameter(Mandatory=$true,ParameterSetName="Existing")][string]$Geant4Dir,
    [Parameter(Mandatory=$true,ParameterSetName="Source")][string]$Geant4Source,
    [int]$Jobs=4
)
$ErrorActionPreference = "Stop"
function Invoke-BuildStep {
    param([string]$Program, [string[]]$Arguments)
    & $Program @Arguments
    if ($LASTEXITCODE -ne 0) { throw "$Program exited with $LASTEXITCODE" }
}
$project = Split-Path -Parent $PSScriptRoot
$build = Join-Path $project "build-win"
if ($Jobs -lt 1) { throw "Set Jobs to a positive integer." }
foreach ($tool in "cmake","ninja","g++","gcc") {
    Get-Command $tool -ErrorAction Stop | Out-Null
}
if ((& g++ -dumpmachine) -notmatch "x86_64-w64-mingw32") {
    throw "Use 64-bit MinGW-w64 g++ (MSYS2 UCRT64 with POSIX threads)."
}
$common = @("-G","Ninja","-DCMAKE_BUILD_TYPE=Release","-DCMAKE_CXX_COMPILER=g++")
if ($PSCmdlet.ParameterSetName -eq "Source") {
    $kernel = Join-Path $project "build-g4-mingw"
    $source = (Resolve-Path $Geant4Source).Path
    $options = @("-S",$source,"-B",$kernel) + $common + @(
        "-DCMAKE_PROJECT_Geant4_INCLUDE=$PSScriptRoot/MinGWGeant4.cmake",
        "-DCMAKE_C_COMPILER=gcc","-DGEANT4_BUILD_MULTITHREADED=ON",
        "-DGEANT4_BUILD_TLS_MODEL=auto","-DBUILD_SHARED_LIBS=OFF","-DBUILD_STATIC_LIBS=ON",
        "-DGEANT4_USE_SYSTEM_EXPAT=OFF","-DGEANT4_INSTALL_DATA=OFF",
        "-DCMAKE_CXX_FLAGS=-DNOMINMAX -DWIN32_LEAN_AND_MEAN -Wa,-mbig-obj")
    Invoke-BuildStep cmake $options
    Invoke-BuildStep cmake @("--build",$kernel,"--target","G4physicslists-static","--parallel",$Jobs)
    $Geant4Dir = $kernel
}
$g4 = (Resolve-Path $Geant4Dir).Path
if (-not (Test-Path (Join-Path $g4 "Geant4Config.cmake"))) {
    throw "Geant4Dir must contain Geant4Config.cmake."
}
Invoke-BuildStep cmake (@("-S",$project,"-B",$build,"-DGeant4_DIR=$g4") + $common)
Invoke-BuildStep cmake @("--build",$build,"--parallel",$Jobs)
Invoke-BuildStep ctest @("--test-dir",$build,"-R","inputs_and_sampling|absolute_efficiency","--output-on-failure")
Write-Host "Built $build\exampleB1.exe. Set GEANT4_DATA_DIR or run windows\Install-Data.ps1 for 11.5.0."
