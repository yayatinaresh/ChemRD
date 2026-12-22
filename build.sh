#!/usr/bin/env bash
# One-folder build of ChemRD (run on the OS you want a build for).
# Needs the python env that has rdkit and pyside6 installed.
set -euo pipefail
cd "$(dirname "$0")"

VERSION=$(python -c "import re; print(re.search(r'__version__ = \"(.*?)\"', open('chemrd.py').read()).group(1))")
echo "Building ChemRD $VERSION"
python -m pip install --quiet pyinstaller
rm -rf build dist ChemRD.spec

python -m PyInstaller --noconfirm --windowed --name ChemRD chemrd.py

echo "Smoke test of the built program..."
QT_QPA_PLATFORM=offscreen ./dist/ChemRD/ChemRD --selftest

(cd dist && tar czf "ChemRD-$VERSION-linux.tar.gz" ChemRD)
echo "Done: dist/ChemRD-$VERSION-linux.tar.gz  (run dist/ChemRD/ChemRD)"
