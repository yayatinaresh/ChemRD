# Installation

[← User guide](README.md)

ChemRD is one Python file. It needs Python 3 with two packages, `rdkit` and
`PySide6`. A third, `matplotlib`, is optional: it typesets
[LaTeX in text](input.md#latex-in-text).

- [Install with conda, mamba or micromamba](#install-with-conda-mamba-or-micromamba-recommended)
- [Install with pip](#install-with-pip)
- [Get ChemRD](#get-chemrd)
- [Run it](#run-it)
- [A launcher or keyboard shortcut](#a-launcher-or-keyboard-shortcut)
- [Build a standalone app](#build-a-standalone-app)
- [Installation problems](#installation-problems)

---

## Install with conda, mamba or micromamba (recommended)

```bash
micromamba create -n chemrd -c conda-forge python=3.12 rdkit pyside6 matplotlib
micromamba activate chemrd
```

`conda` and `mamba` take the same arguments. A fresh environment avoids the
most common problem, Qt DLL conflicts on Windows.

## Install with pip

```bash
python -m venv chemrd-env
source chemrd-env/bin/activate        # Windows: chemrd-env\Scripts\activate
pip install rdkit PySide6 matplotlib
```

## Get ChemRD

```bash
git clone https://github.com/yayatinaresh/ChemRD.git
cd ChemRD
```

Or download just `chemrd.py`: nothing else is needed to run it.

On a minimal Linux system Qt may ask for a few system libraries (for example
`libxkbcommon-x11-0`, `libxcb-cursor0`); the error message names the one
missing.

## Run it

```bash
python chemrd.py                  # starts empty; press Example to see one
python chemrd.py molecules.smi    # opens a file
python chemrd.py --selftest       # checks the installation, prints "selftest: OK"
```

On a machine without a display (SSH, CI), set `QT_QPA_PLATFORM=offscreen`
before `--selftest`. The PubChem features need an internet connection;
everything else works offline.

Start-up takes a couple of seconds, because RDKit and Qt are loaded each
time.

## A launcher or keyboard shortcut

Running from the environment is as good as a build, and updating is just
`git pull`.

**Windows**: save as `ChemRD.bat` with your own paths, put it on the Desktop
or pin a shortcut to it (a shortcut can have a shortcut key):

```bat
@echo off
set "ENV=C:\path\to\miniconda3\envs\chemrd"
set "PATH=%ENV%;%ENV%\Library\mingw-w64\bin;%ENV%\Library\usr\bin;%ENV%\Library\bin;%ENV%\Scripts;%PATH%"
start "" "%ENV%\pythonw.exe" "C:\path\to\ChemRD\chemrd.py"
```

`pythonw.exe` avoids a console window. Putting the environment first on
`PATH` avoids DLL conflicts with other Qt installations.

**Linux**: save as `~/bin/chemrd` and make it executable:

```bash
#!/usr/bin/env bash
exec micromamba run -n chemrd python /path/to/ChemRD/chemrd.py "$@"
```

Then bind it to a key in your desktop or window manager (Hyprland:
`bind = SUPER, D, exec, ~/bin/chemrd`).

## Build a standalone app

Ready-made builds of each version are on the
[Releases](https://github.com/yayatinaresh/ChemRD/releases) page; build your
own only if you need one for another version or system. The build
is a PyInstaller one-folder app (it starts faster than a one-file app). Build
on the operating system you are targeting, inside the environment that has
rdkit and PySide6.

**Linux:**

```bash
bash build.sh
```

This installs PyInstaller, builds `dist/ChemRD/`, runs the result with
`--selftest`, and writes `dist/ChemRD-<version>-linux.tar.gz` (the version
is read from `__version__` in `chemrd.py`). A build made on a new
distribution may not run on a much older one (glibc), so build on the oldest
system you need.

**Windows (PowerShell):**

```powershell
powershell -ExecutionPolicy Bypass -File .\build.ps1
```

This produces `dist\ChemRD-<version>-windows.zip`. The Windows script has had less
testing than the Linux one. Some managed computers block unsigned programs;
there, a launcher (above) is simpler.

## Installation problems

| Symptom | Cause and fix |
|---------|---------------|
| `ImportError: DLL load failed while importing QtGui` (Windows) | Usually an old Python, or another Qt/MSVC runtime earlier on `PATH`. Make a fresh environment with a current Python, install `rdkit` and `pyside6` from the same channel, and put that environment first on `PATH` (see the launcher). |
| `conda: invalid choice` in PowerShell | A known conda/PowerShell argument-passing bug. Use an Anaconda/Miniforge Prompt, or run `$PSNativeCommandArgumentPassing = 'Legacy'` first. |
| `qt.qpa.plugin: Could not load the Qt platform plugin "xcb"` (Linux) | A missing system library; the lines above the error name it. Install it with your package manager. |
| `--selftest` prints `FAILED` | Something in the drawing pipeline does not work with these package versions. Please open an issue with the output and `python -c "import rdkit, PySide6; print(rdkit.__version__, PySide6.__version__)"`. |
