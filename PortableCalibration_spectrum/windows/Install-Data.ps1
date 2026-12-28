# Dataset versions and checksums from Geant4 11.5.0 G4DatasetDefinitions.cmake.
param([string]$Directory = (Join-Path (Split-Path -Parent $PSScriptRoot) "data"))
$ErrorActionPreference = "Stop"
$archives = @(
    @("G4ENSDFSTATE.3.0","G4ENSDFSTATE3.0","c500728534ce3e9fb2fefa0112eb3a74"),
    @("G4PhotonEvaporation.6.1.2","PhotonEvaporation6.1.2","d80ba9bdefcf9e23487a26adfa273304"),
    @("G4EMLOW.9.0","G4EMLOW9.0","be7b5c1c811b879a78be569bcebd0eae")
)
New-Item -ItemType Directory -Force -Path $Directory | Out-Null
foreach ($entry in $archives) {
    $target = Join-Path $Directory $entry[1]
    if (Test-Path (Join-Path $target ".download-complete")) { continue }
    if (Test-Path $target) { throw "An existing dataset is present at $target. Choose another -Directory or use the existing data." }
    $name = $entry[0]+".tar.gz"
    $path = Join-Path $Directory $name
    if (-not (Test-Path $path)) {
        Write-Host "Downloading $name from CERN"
        & curl.exe --fail --location --retry 3 --output "$path.part" "https://cern.ch/geant4-data/datasets/$name"
        if ($LASTEXITCODE -ne 0) { throw "Download failed for $name" }
        Move-Item "$path.part" $path
    }
    if ((Get-FileHash -Path $path -Algorithm MD5).Hash -ne $entry[2]) {
        throw "Checksum mismatch for $name"
    }
    & tar.exe -xf $path -C $Directory
    if ($LASTEXITCODE -ne 0 -or -not (Test-Path $target)) { throw "Cannot unpack $name" }
    New-Item -ItemType File -Path (Join-Path $target ".download-complete") | Out-Null
}
$env:GEANT4_DATA_DIR = (Resolve-Path $Directory).Path
Write-Host "GEANT4_DATA_DIR=$env:GEANT4_DATA_DIR"
