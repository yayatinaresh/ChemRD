#!/usr/bin/env bash
# One-folder build of ChemRD (run on the OS you want a build for).
# Needs the python env that has rdkit and pyside6 installed.
set -euo pipefail
cd "$(dirname "$0")"

python -m pip install --quiet pyinstaller
rm -rf build dist ChemRD.spec

python -m PyInstaller --noconfirm --windowed --name ChemRD chemrd.py

echo "Smoke test of the built program..."
QT_QPA_PLATFORM=offscreen ./dist/ChemRD/ChemRD --selftest

(cd dist && tar czf ChemRD-linux.tar.gz ChemRD)
echo "Done: dist/ChemRD-linux.tar.gz  (run dist/ChemRD/ChemRD)"
