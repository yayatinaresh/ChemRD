# ChemRD

**Publication-ready chemical structures and reaction schemes from SMILES,
as clean SVG in ACS, Nature, RSC or Wiley style.**

Type molecules as SMILES (or fetch them from PubChem by name), arrange them
on a canvas, draw reaction and mechanism arrows, check their properties and
mass spectra, and copy the result straight into Inkscape, Word or LaTeX.
ChemRD is a free desktop app for Linux and Windows built on
[RDKit](https://www.rdkit.org/) and Qt. It is a single Python file and needs
no ChemDraw licence.

![ChemRD main window](docs/gui.png)

> **Note:** ChemRD was made with the help of
> [Claude](https://www.anthropic.com/claude) (Anthropic's AI model, via Claude
> Code): it wrote the code and the documentation, from features the
> repository owner specified and tried out. **Not all of the code has been
> fully verified**, so check anything that matters (structures, masses,
> literature values) before you publish it.
>
> This is a personal project, not seriously maintained: issues may not be
> answered and there is no release schedule. If you like it, you are very
> welcome to fork it, change it for your own needs, or send a pull request.
> ChemRD is not affiliated with any other software of a similar name.

## Features

**Structures**
- Every molecule drawn at the same fixed bond length, line width and label
  size, in the **ACS 1996, Nature, RSC or Wiley** style, or your own.
- **Automatic alignment**: molecules that share a skeleton face the same way;
  chains are drawn as straight zigzags.
- Correct **stereochemistry** (wedges from the SMILES, a warning when it is
  undefined, optional R/S and E/Z labels), ions, radicals and salts.

**Schemes and the canvas**
- One-line **reaction schemes** with conditions above and below the arrows
  (`A + B -[H_2 ; Pd/C | 80 °C]-> C`), structures on arrows, and **branches**.
- A **canvas** with a ChemDraw-like tool palette: reaction, equilibrium,
  resonance, retrosynthetic and curved (electron-pushing) arrows that stay
  attached to molecules, and text with sub- and superscripts or inline
  LaTeX math.
- **Structure editing**: rotate or flip part of a molecule or all of it, show
  lone pairs, hydrogens and carbon labels, and clean up the layout.
- **Mechanism steps**: change bond orders, take off or add H⁺, delete atoms,
  set charges and join two molecules with a bond. Charges follow the
  electrons (O–H → O⁻, C=O → C–O⁻).

**Data**
- A **properties panel**: formula, masses, elemental analysis, logP, TPSA,
  Lipinski counts and all 217 RDKit descriptors; on request PubChem's CAS
  number, IUPAC name, melting and boiling points, solubility, pKa and GHS
  hazards, and NIST WebBook thermochemistry (ΔfH°, S°, Cp, ΔvapH, Antoine
  constants, ionization energy). Paste any of it **below the structure**.
- A **reaction builder**: write a reaction in boxes (reactants, reagents
  above and below the arrow, products), step by step, with names looked up
  on PubChem or the NIST WebBook and a live preview. It writes an ordinary scheme line.
- **IR spectra** from the NIST WebBook (mostly gas phase), with the main
  bands picked, ready to paste as an `IR: νmax ... cm⁻¹` line.
- **Mass spectrometry**: m/z and isotope patterns of the common ions, a ready
  "HRMS calcd for" line, candidate fragment ions marked on the structure, and
  reference spectra (full NIST EI spectra, and PubChem's) with their peaks
  assigned.

**Output**
- Plain, transparent **SVG** at true journal size: copy to the clipboard and
  paste into Inkscape, or export one file per molecule. Texts stay editable.
- Everything, including the canvas layout, saved in a plain `.smi` text file.

## Install and run

**Ready-made programs (no Python needed):** download the latest version from
[Releases](https://github.com/yayatinaresh/ChemRD/releases/latest):

- **Windows:** `ChemRD-<version>-windows.zip`. Unzip it and run
  `ChemRD\ChemRD.exe`. The program is not signed, so the first time Windows
  may say "Windows protected your PC": click **More info**, then
  **Run anyway**.
- **Linux:** `ChemRD-<version>-linux.tar.gz`. Unpack it
  (`tar xzf ChemRD-*-linux.tar.gz`) and run `ChemRD/ChemRD`. It needs a
  recent distribution (glibc 2.39 or newer, e.g. Ubuntu 24.04 or Fedora 40).

**From source** (any system with Python):

```bash
micromamba create -n chemrd -c conda-forge python=3.12 rdkit pyside6 matplotlib   # or conda / mamba
micromamba activate chemrd
git clone https://github.com/yayatinaresh/ChemRD.git
cd ChemRD
python chemrd.py
```

With pip instead: `pip install rdkit PySide6 matplotlib` (matplotlib is
optional, for LaTeX in texts). Launchers, standalone builds
and fixes for install problems are in [Installation](docs/installation.md).

## A first figure in five minutes

**1. Type molecules.** The editor starts empty. Type one molecule per line,
`SMILES  name` (press **Example** above the editor to see every feature
written out, and again to get your own text back):

```
OCc1ccc(C=O)o1         HMF
OCc1ccc(CO)o1          BHMF
OC(=O)c1ccc(C(=O)O)o1  FDCA
```

Press **Run** (`Ctrl+Enter`). The three furans appear on the **Canvas**, all
the same way up. Don't know a SMILES? Type the name (`aspirin`) or CAS number
into the field under the editor and press **Add from PubChem**.

**2. Pick a style.** Choose the journal under **Journal style**; everything
resizes to it.

**3. Draw arrows.** Choose the reaction arrow in the palette on the right of
the canvas and drag from HMF to BHMF. With the arrow selected, type
`H_2 ; Pd/C` into **Above** and `80 °C` into **Below** in the bar above the
canvas (`°` is on the symbol bar at the bottom). Move the molecules: the
arrow follows.

Prefer to write a whole reaction at once? Press **Reaction builder** above
the editor: put the reactants, the reagents above and below the arrow, and
the products in their boxes (SMILES, or just names, looked up on PubChem or
the NIST WebBook), watch the preview, and press **Add to editor**. Go back
with the **Canvas** tab. See [Reaction builder](docs/input.md#reaction-builder).

**4. Add data.** Click HMF and press **Properties** (top right of the
canvas) to open the properties panel. Tick what you want
(formula and MW are ticked already) and press **Paste below molecule**. On the
**Mass spec** tab, choose `[M + H]+` and press **Paste HRMS line**.

**5. Get it out.** Press **Copy whole canvas as one SVG** and paste into
Inkscape with `Ctrl+V`, or **Save .smi** to keep working on it later.

Or write the whole scheme as one line of text and let ChemRD lay it out:

```
OCc1ccc(C=O)o1 HMF -[H_2 ; Pd/C | 80 °C]-> OCc1ccc(CO)o1 BHMF
> HMF -[O_2 | Au]-> OC(=O)c1ccc(C(=O)O)o1 FDCA
```

## Documentation

The [user guide](docs/README.md) covers everything in detail:

| | |
|---|---|
| [Installation](docs/installation.md) | conda or pip, launchers, standalone builds |
| [Writing molecules and schemes](docs/input.md) | SMILES lines, schemes, the reaction builder, branches, text markup, ions, stereo, alignment |
| [The canvas](docs/canvas.md) | Arrows, text, structure editing, symbol bar, shortcuts |
| [Journal styles](docs/journal-styles.md) | The presets, their sources and limits |
| [Properties and mass spectra](docs/properties.md) | Properties, PubChem and NIST data, HRMS, fragments, reference MS and IR spectra |
| [Getting the drawings out](docs/output.md) | SVG, Inkscape, Word, LaTeX, the `.smi` format |
| [Reference](docs/reference.md) | All controls, troubleshooting, limitations, internals |

## Quick reference

**Text markup** (scheme conditions, names, canvas texts):

| Type | Get | | Type | Get |
|------|-----|-|------|-----|
| `H_2O` | H₂O | | `Fe^{3+}` | Fe³⁺ |
| `Fe_{12}` | Fe₁₂ | | `SO_4^{2-}` | SO₄²⁻ |
| `H^+` | H⁺ | | `fr\_ester` | fr_ester (literal `_`) |

Anything else as LaTeX math: `l"\Delta G^\circ_{298}"`, `l"\frac{k_B T}{h}"`
(see [LaTeX in text](docs/input.md#latex-in-text)).

**Scheme syntax:** `A + B -[above ; second line | below]-> C -> D`, an
`@SMILES` entry draws a structure on the arrow, and a following
`> C -[...]-> E` line adds a branch (`>v` down, `>^` up).

**Keys:** `Ctrl+Enter` run · `Esc` select tool · `Del` delete ·
`Ctrl+Z` / `Ctrl+Y` undo / redo · arrow keys nudge (`Shift` ×10) ·
`Ctrl+D` duplicate · `Ctrl`+drag horizontal/vertical only · `Shift`+drag 15° steps ·
`Ctrl`+wheel zoom. All of them: [Keyboard and mouse](docs/canvas.md#keyboard-and-mouse).

## Checking an installation

```bash
python chemrd.py --selftest      # prints "selftest: OK"
python chemrd.py --version       # prints the version, e.g. "ChemRD 1.1.0"
```

What changed in each version: [CHANGELOG](CHANGELOG.md).

Use `QT_QPA_PLATFORM=offscreen` on a machine without a display.

## Credits and licence

- Written by Claude (Anthropic) with the repository owner.
- Chemistry: [RDKit](https://www.rdkit.org/) (BSD licence).
- GUI: [Qt for Python / PySide6](https://doc.qt.io/qtforpython/) (LGPL).
- Compound data and reference spectra: [PubChem](https://pubchem.ncbi.nlm.nih.gov/)
  (NCBI). Reference spectra keep the licences of their sources (NIST, MoNA,
  MassBank ...), listed in each spectrum's details.
- Thermochemistry and IR spectra: the [NIST Chemistry WebBook](https://webbook.nist.gov/)
  (NIST SRD 69, © U.S. Secretary of Commerce), fetched on request, not
  included in ChemRD.
- Journal style values: the publishers' guidelines linked in
  [Journal styles](docs/journal-styles.md).

ChemRD is dedicated to the public domain under
[CC0 1.0 Universal](LICENSE): copy, modify and use it for any purpose,
including commercially, without asking. Its dependencies keep their own
licences.
