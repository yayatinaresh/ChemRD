# ChemRD

Draw publication-style 2D chemical structures and reaction schemes from SMILES
or PubChem names, and get clean **ACS 1996-style SVG** files that open directly
in Inkscape, Illustrator, Affinity or a LaTeX/Word workflow.

ChemRD is a small desktop app (Python + [RDKit](https://www.rdkit.org/) +
Qt/PySide6). It runs on Linux and Windows, needs no ChemDraw licence, and is a
single self-contained Python file.

> **Note:** this software, including this documentation, was written by
> [Claude](https://www.anthropic.com/claude) (Anthropic's AI model, via Claude
> Code) in collaboration with the repository owner, who specified the features
> and tested it. Expect rough edges and please report them as issues.
> ChemRD is not affiliated with any other software of a similar name.

![ChemRD main window](docs/gui.png)

---

## Contents

1. [What it does](#what-it-does)
2. [Installation](#installation)
3. [Running it](#running-it)
4. [Quick start](#quick-start)
5. [Input format](#input-format)
6. [Reaction schemes](#reaction-schemes)
7. [Alignment, orientation and rotation](#alignment-orientation-and-rotation)
8. [Stereochemistry](#stereochemistry)
9. [Ions, radicals, salts and small molecules](#ions-radicals-salts-and-small-molecules)
10. [PubChem lookup](#pubchem-lookup)
11. [Getting the drawings out](#getting-the-drawings-out)
12. [Window reference](#window-reference)
13. [Building a standalone app](#building-a-standalone-app)
14. [Launchers and shortcuts](#launchers-and-shortcuts)
15. [Troubleshooting](#troubleshooting)
16. [Limitations](#limitations)
17. [How it works](#how-it-works)
18. [Credits and licence](#credits-and-licence)

---

## What it does

- Type or paste one molecule per line as `SMILES  name`; previews update on
  demand (or live while typing).
- Every structure is drawn with RDKit's **ACS 1996 preset**: fixed bond length,
  line widths and label font size, so all molecules in a figure have the same
  scale without any manual resizing.
- **Automatic alignment**: molecules that share a skeleton (for example a set
  of furan derivatives, or a series of diols) are drawn in the same
  orientation. A single chain is drawn as a straight zigzag.
- **Reaction schemes**: write `A + B -[conditions above | below]-> C -> D` on
  one line and get one SVG with structures, plus signs and arrows, where the
  arrow labels are real, editable `<text>`. Arrow labels may contain structures
  too.
- **Stereochemistry** shown with wedges, a warning badge when stereo is
  undefined, and optional CIP labels (R/S, E/Z).
- **Rotate** any structure by an angle, **flip** the whole set, and **level**
  the ends of a chain, all without touching the atom labels afterwards (labels
  stay upright and wedges stay correct).
- **PubChem lookup** by name or CAS number.
- **Copy to clipboard as SVG** (paste into Inkscape) or **export** one SVG per
  molecule.

The output is deliberately plain SVG: bonds are paths, atom labels are text,
and the background is transparent, so you can still edit everything in
Inkscape.

## Installation

You need Python with two packages: `rdkit` and `PySide6`. A fresh environment
is recommended; an old Python or a mixed-up environment is the usual cause of
Qt "DLL load failed" errors on Windows.

### conda / mamba / micromamba (recommended)

```bash
micromamba create -n chemrd -c conda-forge python=3.12 rdkit pyside6
micromamba activate chemrd
```

(`conda` and `mamba` accept the same arguments.)

### pip

```bash
python -m venv chemrd-env
source chemrd-env/bin/activate        # Windows: chemrd-env\Scripts\activate
pip install rdkit PySide6
```

### Get the program

Clone the repository, or just download `chemrd.py`. It has no other files
to install.

```bash
git clone <your-repository-url>
cd ChemRD
```

On a minimal Linux install Qt may need a few system libraries (for example
`libxkbcommon-x11-0`, `libxcb-cursor0`); the Qt error message names the one
that is missing.

## Running it

```bash
python chemrd.py                  # starts with an example
python chemrd.py molecules.smi    # opens a file of molecules
python chemrd.py --selftest       # headless smoke test, prints "selftest: OK"
```

On a machine without a display (CI, SSH) set `QT_QPA_PLATFORM=offscreen`
before `--selftest`.

## Quick start

1. Start the program. The editor on the left contains an example.
2. Replace it with your own lines, for instance

   ```
   OCc1ccc(C=O)o1         HMF
   OCc1ccc(CO)o1          BHMF
   OC(=O)c1ccc(C(=O)O)o1  FDCA
   ```

3. Press **Run** (`Ctrl+Enter`).
4. Click a tile to select it, then **Copy SVG** (or double-click a tile), and
   paste into Inkscape with `Ctrl+V`.

## Input format

One item per line. Blank lines are skipped, and a line starting with `#` is a
comment.

```
SMILES  name  (degrees)
```

| Part | Required | Meaning |
|------|----------|---------|
| `SMILES` | yes | The structure. No spaces inside it. |
| `name` | no | Free text; used as the tile label and the exported file name. Defaults to `mol0`, `mol1`, ... |
| `(degrees)` | no | Rotate the drawing counterclockwise by this many degrees, e.g. `CCO ethanol (90)`. Negative values rotate clockwise. `(45 deg)` also works. |

Examples:

```
CC(=O)O  acetic_acid
c1ccccc1O  phenol (30)
OC[C@@H](O)[C@@H](O)[C@H](O)[C@@H](O)CO  sorbitol
```

SMILES is case sensitive: `c` is an aromatic carbon, `C` an aliphatic one, so
`cc(=o)o` is not acetic acid, `CC(=O)O` is. Lines containing an arrow (`->`)
are treated as [reaction schemes](#reaction-schemes).

A file of such lines can be opened and saved with **Open .smi** / **Save .smi**.
The file is plain text.

## Reaction schemes

Any line containing an arrow becomes one scheme, rendered as a single SVG row.

```
O=Cc1ccco1 furfural + N -[MeOH | 25 C]-> OC(N)c1ccco1 hemiaminal -[-H_2O]-> N=Cc1ccco1 imine -[H_2 ; cat. | 80 C]-> NCc1ccco1 furfurylamine
```

![A reaction scheme](docs/schemes_gui.png)

### Syntax

| Element | Written as | Notes |
|---------|-----------|-------|
| Species | `SMILES name (degrees)` | Name and rotation optional, as for single molecules. The name is printed under the structure. |
| Plus sign | `A + B` | The plus must have a space on each side. (`[NH4+]` is fine: its plus has no spaces.) |
| Plain arrow | `->` | An arrow without a label. |
| Arrow with label | `-[above \| below]->` | Text above the arrow, then `\|`, then text below it. Either side may be empty. |
| Several label lines | `-[MeOH ; 80 C \| H_2 ; Pd/C]->` | Separate lines with `;`. |
| Structure on the arrow | `-[@C=O ; cat. \| @CC(=O)O ; 100 C]->` | An entry starting with `@` is read as `@SMILES (degrees)` and drawn as a structure instead of text. |

Everything is on **one line**: the scheme is a single row. Structures are
centred on the arrow line and sized identically.

### Subscripts and superscripts in text

In arrow labels and species names:

| You type | You get | Notes |
|----------|---------|-------|
| `H_2O` | H, subscript 2, O | `_` followed by digits or one letter |
| `Fe_{12}` | subscript 12 | `_{...}` for anything longer |
| `H^+` | H, superscript + | `^` followed by an optional digit and a sign, or digits, or one letter |
| `Fe^{3+}` | Fe, superscript 3+ | `^{...}` for anything longer |
| `SO_4^{2-}` | sulfate | combine freely |

Because `_` is a subscript marker, avoid underscores in species names inside a
scheme (use a hyphen or a space). Outside schemes, in the plain `SMILES name`
lines, underscores in names are literal.

The text is real SVG `<text>` in Arial/Helvetica, so in Inkscape you can edit
it, change the font, or nudge a superscript by hand.

### Aligning species in a scheme

The species of a scheme are aligned to each other with the same rules as
ordinary molecules (see below). Very small species (fewer than three heavy
atoms, such as NH3 or H2O) are simply drawn on their own.

The checkbox **Names under structures in schemes** switches the species names
on or off.

## Alignment, orientation and rotation

When several molecules share a core, they should look the same way up, so that
the reader sees the reaction at the functional group. ChemRD decides this
with the **Align on core** field:

| Value | Behaviour |
|-------|-----------|
| `auto` (default, or empty) | Align on the largest skeleton shared by all molecules (found by maximum common substructure). If there is only one molecule, or nothing is shared, the molecule's own longest chain is straightened. |
| a SMILES or SMARTS, e.g. `c1ccoc1` or `OCCCCCCO` | Always use this core, and it takes priority over `auto`. Molecules that do not contain it are drawn normally. |
| `none` | No alignment: every molecule gets RDKit's default layout. |

**Heteroatom** (`up`, `down`, `free`): for ring cores, rotate the drawing so the
ring heteroatom points straight up or down from the ring centre (for example
the furan oxygen at the top). `free` leaves the orientation as RDKit made it.
It has no effect on chain cores.

Other layout controls:

- **Level chain ends (small tilt)**: a zigzag chain with an even number of
  bonds has its two ends half a step apart vertically. This option tilts the
  drawing slightly so both ends sit at the same height.
- **Flip vertical / Flip horizontal**: mirror all drawings. Wedges are
  recomputed from the chirality, so flipping a drawing never changes the
  stereochemistry it represents.
- **`(degrees)`** after a structure: rotate that structure counterclockwise.
  Atom labels are re-drawn upright, so you do not have to rotate labels one at
  a time in Inkscape.

If aligning on a shared template would draw an E/Z double bond with the wrong
geometry, ChemRD falls back to an unaligned drawing for that molecule and
puts a `not aligned` warning on its tile instead of silently drawing the wrong
isomer.

![Aligned diols](docs/align_gui.png)

## Stereochemistry

Stereochemistry comes from the SMILES. Use an isomeric SMILES (`@`, `@@`,
`/`, `\`) when you need it; for known compounds, get it from PubChem (see
below). Specified centres are drawn with wedges and hashes.

Each tile with possible stereo elements gets a badge, for example
`stereo: 4 of 4 defined`. If fewer are defined than possible the badge is shown
in amber. It is only a **warning**: the structure is still drawn, without wedges
for the undefined centres. That is right for a racemate or an unspecified
isomer and a hint to check the SMILES otherwise.

**Show CIP labels (R/S, E/Z)** writes the CIP descriptors (R, S, E, Z) into the
drawing, next to the stereocentres and double bonds. The new CIP labeller is
used, which handles the difficult cases correctly.

![CIP labels](docs/cip_gui.png)

### Open-chain sugars and polyols

Searching PubChem for `glucose` returns the pyranose ring form. For the
open-chain form, search for the specific names, for example
`aldehydo-D-glucose` or `keto-D-fructose`, or paste an isomeric open-chain
SMILES yourself. Alditols such as sorbitol (`D-glucitol`) are acyclic already.

## Ions, radicals, salts and small molecules

Charges and radicals are written in SMILES inside square brackets.

**Ions** (charge inside the brackets; give the hydrogen count explicitly):

| Species | SMILES |
|---------|--------|
| ammonium | `[NH4+]` |
| hydroxide | `[OH-]` |
| acetate | `CC(=O)[O-]` |
| methylammonium | `C[NH3+]` |
| iron(III), copper(II) | `[Fe+3]`, `[Cu+2]` |

**Salts** are written with a dot between the parts: `[Na+].[Cl-]`,
`CC(=O)[O-].[Na+]`. The parts are laid out side by side with a gap.

**Radicals** are bracket atoms with an explicit H count:

| Species | SMILES |
|---------|--------|
| methyl | `[CH3]` |
| hydroxyl | `[OH]` |
| ethyl | `C[CH2]` |
| benzyl | `c1ccccc1[CH2]` |
| methoxy | `C[O]` |
| superoxide | `[O-][O]` |
| triplet oxygen (diradical) | `[O][O]` |
| closed-shell oxygen | `O=O` |

Watch out: a bare `[O-]` is a radical anion; hydroxide is `[OH-]`.

**Single atoms and small molecules** with no bonds, such as `N` (ammonia),
`O` (water), `C` (methane) and the ions above, are drawn with the same
ACS-style fonts. The structure `*` draws a dummy atom, which is a convenient
placeholder for a catalyst surface site.

**Hydrogen-only species** (H2, H+) cannot be drawn as structures, because
RDKit does not draw hydrogens; the tile shows an explanatory message. Write them
as text, for example `H^+` or `H_2` in an arrow label.

![Ions and radicals](docs/ions_gui.png)

Bare metal ions are drawn without a radical dot, even though RDKit counts a
radical electron on them.

## PubChem lookup

Type one or more compound names or CAS numbers (separated by `;`) into the
field above **Add from PubChem** and press the button or `Enter`. The
requests run in the background; each result is appended to the editor as a
`SMILES  name` line (the name you typed is used as the name) and the preview
re-renders.

An internet connection is needed for this feature only. If a name is not found,
or the connection fails, the status bar says which.

## Getting the drawings out

| Action | What you get |
|--------|--------------|
| Click a tile | Selects it (blue frame). |
| **Copy SVG** or double-click a tile | Puts that SVG on the clipboard (both `image/svg+xml` and plain text). Paste with `Ctrl+V` into Inkscape. If only one tile is shown, the button copies it without selecting. |
| **Copy all as one SVG** | All successful drawings in one SVG, side by side. |
| **Export all SVGs...** | One `.svg` per tile in a folder you choose. Molecule names become file names (unsafe characters replaced by `_`); schemes are `scheme_1.svg`, `scheme_2.svg`, ... |
| **Save .smi** | The editor text as a `.smi` file. |

The preview zoom and the number of columns only affect the on-screen preview,
not the SVGs.

### Notes on the SVG

- Transparent background (the white backdrop RDKit normally adds is removed).
- Structures follow the ACS 1996 settings: constant bond length and line width
  for all molecules, so mixing structures from several runs gives consistent
  figures.
- Atom labels are text, bonds are paths. Scheme conditions are `<text>`.

### Clipboard on Windows Subsystem for Linux

WSLg does not bridge custom clipboard types, so a Qt program in WSL cannot put
an `image/svg+xml` clipboard entry into Windows applications. Use **Export all
SVGs...** and open the files from the Windows side, or run ChemRD natively
on Windows.

## Window reference

| Control | Function |
|---------|----------|
| Editor | One item per line (molecules and schemes). |
| PubChem field / button | Add compounds by name or CAS. |
| Align on core | `auto`, a SMILES/SMARTS, or `none`. |
| Heteroatom | `up`, `down`, `free`. |
| Preview zoom | Size of the on-screen preview (0.5 to 4 times). |
| Columns | Tiles per row (1 to 10). |
| Level chain ends | Tilt chains so the ends are level. |
| Flip vertical / horizontal | Mirror all structures. |
| Show CIP labels | Add R/S and E/Z descriptors. |
| Names under structures in schemes | Show species names in schemes. |
| Live update while typing | Re-render about 0.35 s after each edit. Off by default, so it never fights you while typing. |
| Run (`Ctrl+Enter`) | Render now. |
| Copy SVG / Copy all | Clipboard (see above). |
| Open .smi / Save .smi | Load and save the editor text. |
| Export all SVGs... | Write the files. |

Changing heteroatom, zoom, columns or a checkbox re-renders after a short
delay. Editing the text or the **Align on core** field re-renders only when
live update is on or when you press Run.

Errors are shown in the tile of the offending line (invalid SMILES, hydrogen
only, and so on) and never stop the other lines from drawing.

## Building a standalone app

You do not need to build anything to use ChemRD; this is only for handing
it to people who do not want to install Python. The build is a PyInstaller
**one-folder** application (faster to start than one-file). Build it on the
operating system you want to target.

### Linux

```bash
cd ChemRD
bash build.sh
```

This installs PyInstaller, builds `dist/ChemRD/`, runs the built program
with `--selftest`, and writes `dist/ChemRD-linux.tar.gz`. A build made on
a new distribution may not run on a much older one (glibc); build on the oldest
system you need to support.

### Windows (PowerShell)

Run inside the Python environment that has rdkit and PySide6:

```powershell
cd ChemRD
powershell -ExecutionPolicy Bypass -File .\build.ps1
```

This produces `dist\ChemRD-windows.zip`. The Windows script has had less
testing than the Linux one. Some managed (institutional) computers block
unsigned executables; in that case running from the Python environment (next
section) is simpler than building.

## Launchers and shortcuts

Running from an environment is as good as a build and makes updating trivial.

**Windows** (`ChemRD.bat`, with your own environment path; put it on the
Desktop or pin a shortcut and give it a shortcut key):

```bat
@echo off
set "ENV=C:\path\to\miniconda3\envs\chemrd"
set "PATH=%ENV%;%ENV%\Library\mingw-w64\bin;%ENV%\Library\usr\bin;%ENV%\Library\bin;%ENV%\Scripts;%PATH%"
start "" "%ENV%\pythonw.exe" "C:\path\to\ChemRD\chemrd.py"
```

Using `pythonw.exe` avoids a console window. Putting the environment on `PATH`
first is what avoids DLL conflicts with other Qt installations.

**Linux** (`~/bin/chemrd`):

```bash
#!/usr/bin/env bash
exec micromamba run -n chemrd python /path/to/ChemRD/chemrd.py "$@"
```

Make it executable, then bind it to a key in your desktop or window manager
(for Hyprland: `bind = SUPER, D, exec, ~/bin/chemrd`).

Start-up takes a couple of seconds because RDKit and Qt are imported each time.

## Troubleshooting

| Symptom | Cause and fix |
|---------|---------------|
| `ImportError: DLL load failed while importing QtGui` (Windows) | Usually an old Python, or another Qt/MSVC runtime earlier on `PATH`. Create a fresh environment with a current Python and install `rdkit` and `pyside6` from the same channel, and put that environment first on `PATH` (see the launcher). |
| `conda: invalid choice` in PowerShell | A known conda/PowerShell argument-passing bug. Use an Anaconda/Miniforge Prompt, or run `$PSNativeCommandArgumentPassing = 'Legacy'` first. |
| "Invalid SMILES" | Check case: aromatic atoms are lowercase, everything else is uppercase. Check brackets and ring-closure digits. |
| "Bad core" | The text in **Align on core** is not valid SMILES/SMARTS. Use `auto` or `none` to clear it. |
| "H2 / H+ cannot be drawn" | Hydrogen-only species have no drawable atoms; write them as text. |
| Tile with `not aligned` | The shared core would have drawn a double bond with the wrong E/Z geometry, so the molecule was drawn on its own layout. |
| Atom labels or structures look wrong after rotation | Rotation is applied to coordinates, and labels are re-drawn. If a structure overlaps itself, try a different angle or `Flip`. |
| PubChem: "no connection" | No internet, or a proxy/firewall blocking `pubchem.ncbi.nlm.nih.gov`. |
| Paste into a Windows program fails from WSL | See the WSL clipboard note above; use Export. |

## Limitations

- A scheme is one row on one line; there is no automatic line wrapping.
  Split long schemes into several lines and arrange them in Inkscape.
- Only a single forward arrow type; no equilibrium, resonance or curved
  (mechanism) arrows. Draw those in Inkscape.
- No stoichiometric coefficients; type them as part of a species name, or add
  them in Inkscape.
- No Fischer or Haworth projections, only standard skeletal formulas.
- Organometallic and coordination compounds use RDKit's generic layout, which
  is not tuned for them; expect to tidy those by hand.
- Stereochemistry is never guessed. A SMILES without stereo is drawn without
  wedges.
- The text width in schemes is estimated from Arial metrics, so a different
  substitute font in your SVG editor may shift label centring slightly.

## How it works

For each line, ChemRD:

1. Parses the SMILES with RDKit and builds 2D coordinates with CoordGen.
2. If a template applies (the typed core, the automatic common core, or the
   molecule's own longest chain), redraws the molecule aligned to that template
   with RDKit's depiction-matching, then applies the heteroatom, rotation and flip
   rules. Wedges are recomputed from the chirality at the end, so every
   geometric transformation keeps the stereochemistry.
3. Draws with `DrawMoleculeACS1996`, which fixes bond length, line width, font
   size and margins, into an SVG sized to the molecule.
4. For schemes, positions the per-species SVGs, arrows and `<text>` labels in a
   single SVG using group transforms.

Everything lives in `chemrd.py`, in this order: input parsing, template and
alignment logic, drawing helpers, PubChem lookup, SVG composition for schemes,
the Qt widgets, and the self-test.

## Credits and licence

- Written by Claude (Anthropic) with the repository owner.
- Chemistry engine: [RDKit](https://www.rdkit.org/) (BSD licence).
- GUI: [Qt for Python / PySide6](https://doc.qt.io/qtforpython/) (LGPL).
- Compound data: [PubChem](https://pubchem.ncbi.nlm.nih.gov/) (public domain
  data from NCBI).

ChemRD is dedicated to the public domain under
[CC0 1.0 Universal](LICENSE): you can copy, modify and use it for any purpose,
including commercially, without asking and without attribution. Note that the
dependencies keep their own licences (see above).
