# One-folder build of ChemRD on Windows (PowerShell).
# Run it inside the python env that has rdkit and pyside6, from any folder that
# also contains chemrd.py.  If scripts are blocked, run:
#   powershell -ExecutionPolicy Bypass -File .\build.ps1
$ErrorActionPreference = "Stop"
Set-Location $PSScriptRoot

$version = (Select-String -Path .\chemrd.py -Pattern '__version__ = "(.*?)"').Matches[0].Groups[1].Value
Write-Host "Building ChemRD $version"
python -m pip install --quiet pyinstaller
if ($LASTEXITCODE -ne 0) { throw "could not install pyinstaller" }

foreach ($p in @("build", "dist", "ChemRD.spec")) {
    if (Test-Path $p) { Remove-Item -Recurse -Force $p }
}

python -m PyInstaller --noconfirm --windowed --name ChemRD chemrd.py
if ($LASTEXITCODE -ne 0) { throw "PyInstaller failed" }

# Smoke test. The windowed exe has no console, so we read its exit code
# (0 = OK) instead of its printed output.
Write-Host "Smoke test of the built program..."
$env:QT_QPA_PLATFORM = "offscreen"
$proc = Start-Process -FilePath ".\dist\ChemRD\ChemRD.exe" `
        -ArgumentList "--selftest" -Wait -PassThru
Remove-Item Env:QT_QPA_PLATFORM
if ($proc.ExitCode -eq 0) {
    Write-Host "selftest: OK"
} else {
    Write-Warning ("selftest exit code " + $proc.ExitCode + " - open dist\ChemRD\ChemRD.exe by hand to check it")
}

Compress-Archive -Path ".\dist\ChemRD" -DestinationPath ".\dist\ChemRD-$version-windows.zip" -Force
Write-Host "Done: dist\ChemRD-$version-windows.zip   (run dist\ChemRD\ChemRD.exe)"
