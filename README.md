# ChemRD

Draw publication-style 2D chemical structures and reaction schemes from SMILES
or PubChem names, and get clean SVG files in **ACS 1996, Nature, RSC or Wiley
style** (or your own settings) that open directly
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
7. [The canvas: drawing arrows by hand](#the-canvas-drawing-arrows-by-hand)
8. [Journal styles](#journal-styles)
9. [Alignment, orientation and rotation](#alignment-orientation-and-rotation)
10. [Stereochemistry](#stereochemistry)
11. [Ions, radicals, salts and small molecules](#ions-radicals-salts-and-small-molecules)
12. [PubChem lookup](#pubchem-lookup)
13. [Getting the drawings out](#getting-the-drawings-out)
14. [Window reference](#window-reference)
15. [Building a standalone app](#building-a-standalone-app)
16. [Launchers and shortcuts](#launchers-and-shortcuts)
17. [Troubleshooting](#troubleshooting)
18. [Limitations](#limitations)
19. [How it works](#how-it-works)
20. [Credits and licence](#credits-and-licence)

---

## What it does

- Type or paste one molecule per line as `SMILES  name`; previews update on
  demand (or live while typing).
- Every structure is drawn at a fixed bond length, line width and label size,
  so all molecules in a figure have the same scale without any manual
  resizing. **Journal styles**: ACS 1996 (default), Nature, RSC, Wiley 17 pt,
  or custom values.
- **Automatic alignment**: molecules that share a skeleton (for example a set
  of furan derivatives, or a series of diols) are drawn in the same
  orientation. A single chain is drawn as a straight zigzag.
- **Reaction schemes**: write `A + B -[conditions above | below]-> C -> D` on
  one line and get one SVG with structures, plus signs and arrows, where the
  arrow labels are real, editable `<text>`. Arrow labels may contain structures
  too.
- **Branched schemes**: continue a scheme from any of its species with a
  `>` line; the branch is drawn with a vertical arrow and its own row.
- **Canvas with a drawing toolbar**: every molecule and scheme is a movable
  item on one canvas. Draw reaction, dashed, equilibrium, resonance,
  retrosynthetic and curved (electron-pushing) arrows and text with the
  ChemDraw-style tool palette on the right; arrows drawn between molecules
  stay attached when you move them.
- **Structure editing on the canvas**: select atoms and rotate or flip that
  part of the molecule (a substituent turns about the atom it hangs on),
  rotate or flip whole molecules, and switch on lone pairs, drawn hydrogens
  and carbon labels (C, CH2, CH3) for chosen atoms.
- **Symbol bar** along the bottom: °, °C, ±, Δ, ‡, hν, Greek letters and more,
  typed at the cursor of whichever text field you are in.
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

3. Press **Run** (`Ctrl+Enter`). The molecules appear on the **Canvas**.
4. Drag them where you want them, draw arrows between them with the tools on
   the right, then **Copy whole canvas as one SVG** and paste into Inkscape
   with `Ctrl+V`.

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
| Plain arrow | `->` | An arrow without a label. Put a space on each side. |
| Arrow with label | `-[above \| below]->` | Text above the arrow, then `\|`, then text below it. Either side may be empty. |
| Several label lines | `-[MeOH ; 80 C \| H_2 ; Pd/C]->` | Separate lines with `;`. |
| Structure on the arrow | `-[@C=O ; cat. \| @CC(=O)O ; 100 C]->` | An entry starting with `@` is read as `@SMILES (degrees)` and drawn as a structure instead of text. |

A scheme line is a single row; for more rows, add [branches](#branched-schemes).
Structures are centred on the arrow line and sized identically.

### Branched schemes

A line starting with `>` is a **branch** of the scheme line above it. It
names a species already in the scheme, then continues like a scheme line:

```
O=Cc1ccc(CO)o1 HMF -[H_2 | Pt]-> OCc1ccc(CO)o1 BHMF -[H_2]-> OCC1CCC(CO)O1 BHMTHF
> HMF -[O_2 | Au]-> O=Cc1ccc(C=O)o1 DFF -[O_2]-> OC(=O)c1ccc(C(=O)O)o1 FDCA
>^ HMF -[H_2O | H^+]-> CC(=O)CCC(=O)O levulinic acid
```

![A branched scheme](docs/branches_gui.png)

| Element | Written as | Notes |
|---------|-----------|-------|
| Branch | `> species -[...]-> product ...` | `species` is the name (or the SMILES) of a species earlier in the scheme, including one from an earlier branch. If two species match, the latest one is used. |
| Branch downwards | `>v species ...` | Force the branch below its species. |
| Branch upwards | `>^ species ...` | Force the branch above its species. |

- The first arrow of a branch is vertical, from the species to the branch
  product, and the rest of the branch is a normal row continuing to the right.
- Labels of a vertical arrow: the part before `\|` goes on the right, the part
  after it on the left. `;` and `@SMILES` work as on horizontal arrows.
- Plain `>` goes down if there is room, otherwise up. Rows are packed: a
  branch goes into the nearest row (below or above) where it and its arrow
  fit without overlapping anything.
- A species can have at most one branch going down and one going up. A third
  branch from the same species is reported as an error.
- Branch lines must follow their scheme line directly (blank and `#` comment
  lines in between are fine). All species of the scheme, branches included,
  are aligned together.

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

## The canvas: drawing arrows by hand

The right side of the window has two tabs. **Canvas** (the default) shows
every molecule and every scheme of the editor as one item on a single drawing
area, cropped to its ink, so neighbouring structures sit close together with
no tile frames in between. **Tiles** is the old grid: one tile per line, with
error messages and the stereo badges.

The tool palette on the right edge of the canvas:

The palette has three groups: **Draw**, **Structure** and **Layout**.

| Tool | Use |
|------|-----|
| Atom select | Select atoms to edit part of a molecule; see [Editing structures](#editing-structures). |
| Select (pointer) | Click to select, drag to move, drag a box to select several (`Ctrl`+click adds). Hold `Ctrl` while dragging to move only horizontally or vertically. Arrow keys nudge the selection by 1 (with `Shift`, 10). |
| Reaction arrow, dashed arrow | Drag from one point to another. |
| Equilibrium arrow | Two half-headed arrows (⇌). |
| Resonance arrow | Double-headed arrow (↔). |
| Retrosynthetic arrow | Open double arrow (⇒). |
| Curved arrow, fishhook | Electron-pair and single-electron mechanism arrows, with a bend you can drag. |
| Text (T) | Click where the text goes and type: the cursor jumps to the property bar above the canvas and the text appears on the canvas as you type, e.g. `+`, `H_2O` or `Fe^{3+}`. `Enter` finishes; a text left empty is dropped. Click a text to edit it. |
| Align in a row / column | Give the selected molecules the same centre height (row) or the same centre x (column). |
| Re-arrange | Forget all molecule positions and lay everything out again. |
| Delete, Undo, Redo | Also `Del`, `Ctrl+Z`, `Ctrl+Shift+Z` / `Ctrl+Y`. |

**Connecting molecules.** Start a drag on one molecule and release it on
another: the arrow is attached to both, follows them when you move them, and
stops at the edge of each structure. If the two molecules are too close for an
arrow, the target (and everything beyond it in the same row or column) moves
aside to make room. An end released on empty canvas is free. Hold `Ctrl`
while drawing (or while dragging an end) to keep the arrow exactly horizontal
or vertical, or `Shift` for 15 degree steps.
Curved arrows can start and end on the same molecule (from an atom to a bond,
say) and follow it too.

**Editing an arrow.** Select it to see its handles: drag an end to move it,
re-attach it to another molecule or detach it, and drag the middle handle of a
curved arrow to change its bend. Dragging the line itself moves the free ends
(with `Ctrl`, only horizontally or vertically). The property bar above the
canvas shows the selected arrow's type and conditions; double-click the arrow
to jump into its **Above** field. The conditions are the same text as in
schemes (`;` for a new line, `_2` subscript, `^+` superscript, `@SMILES` for a
structure). They update on the canvas as you type and go above and below a
horizontal arrow, right and left of a vertical one.

### The property bar

There are no pop-up dialogs: the bar between the tabs and the canvas edits
whatever is selected.

| Selection | The bar shows |
|-----------|---------------|
| One arrow | Its type, and **Above** / **Below** conditions. |
| One text | The text. |
| Molecules or atoms | **Rotate by** an angle (`Enter` or **Rotate**), **Clean up**, **Reset**. |
| Nothing | A short reminder of the modifier keys. |

Edits show on the canvas while you type. Each finished edit (`Enter`, or
clicking elsewhere) is one undo step. The symbol bar at the bottom types into
the bar's fields too.

**What is kept.** Positions, arrows and texts survive **Run** and option
changes; molecules are recognised by their name (scheme `n` by its number). If
you rename or remove a molecule, the arrow ends that were attached to it stay
where they were, as free ends. **Save .smi** writes the canvas into the file as
one last comment line starting with `#@canvas`, and **Open .smi** restores it;
other programs reading the file see only a comment.

`Ctrl` + mouse wheel zooms the canvas; **Preview zoom** sets its zoom too.

### Editing structures

The **Structure** buttons act on the atoms selected with the **Atom select**
tool, or, if no atoms are selected, on the molecules selected with the
pointer.

Selecting atoms (Atom select tool):

- Click an atom; `Shift`+click adds or removes one.
- Drag a box around atoms (`Shift` adds to the selection). A selection
  belongs to one molecule.
- Double-click an atom to select its whole molecule.
- `Esc` leaves the tool and clears the selection.

| Button | On selected atoms | On selected molecules |
|--------|-------------------|-----------------------|
| Rotate 15° left / right | Turns the atoms by 15° (`Left`/`Right` keys too; with `Shift`, 1°). | Turns each molecule about its centre. |
| Rotate by an angle | Puts the cursor in the **Rotate by** field of the property bar (counterclockwise; negative = clockwise). | Same. |
| Clean up | Lays out just the selected atoms again; the rest stays where it is. | Draws each molecule afresh, turned (or mirrored) to match its present orientation. |
| Flip left-right / up-down | Mirrors a substituent across the bond it hangs on. | Mirrors the molecule. |
| Lone pairs | Shows/hides the lone pairs of those atoms. | All atoms except carbon. |
| Hydrogens | Draws the H of those atoms as bonds (C–H, O–H). | All atoms with H. |
| Carbon labels | Writes C, CH, CH2, CH3 at those carbons. | All carbons. |
| Reset structure | Removes all of the above for the molecule. | Same. |

**Free rotation:** with atoms selected, drag one of the selected atoms
around. The selection turns as you drag. Hold `Shift` for 15° steps, or
`Ctrl` to stop the dragged atom exactly level with, or exactly above or below,
the pivot (to make a bond horizontal or vertical).

**Clean up** fixes what free rotation can leave behind (stretched bonds,
squashed angles, a ring turned about the wrong point). With atoms selected it
redraws only those, so a tidy part of the molecule is not disturbed. On a
whole molecule it makes a fresh RDKit layout and fits it onto the old
drawing, so the molecule keeps the orientation you gave it. **Reset** instead
drops all edits and returns to the original layout.

**Pivot.** If the selected atoms hang on a single atom of the rest of the
molecule, they turn about that atom and their bonds keep their length. This
covers an OH, a CH2OH or an ester's OEt by one bond, and the two O atoms of a
COOH that share a carbon. Otherwise they turn about their own centre.

All of this changes only the 2D drawing, never the molecule: wedges are
recomputed from the chirality, so the stereocentres stay as the SMILES says.
A change that would draw a double bond with the wrong E/Z geometry is refused
with a message in the status bar.

Labels stay upright whatever the rotation. Lone pairs are worked out from
the valence shell of main-group atoms: two on an alcohol O, three on a
halogen or an O⁻, one on an amine N, none on an ammonium N. They are placed
away from the bonds, the H of the label and the charge.

Edits are stored per molecule, with the canvas layout. They survive **Run**
and option changes, and are saved in the `.smi` file. Changing a molecule's
SMILES in the editor drops its edits, because the atoms no longer match.
While a molecule has rotation or flip edits, the global alignment, flip and
`(degrees)` options no longer change its drawing; **Reset structure** hands it
back to them.

Schemes written as text are fixed pictures on the canvas: they can be moved
but not edited atom by atom. For full control, put the species on lines of
their own and connect them with canvas arrows.

### Symbol bar

The row of buttons along the bottom of the window types a symbol at the
cursor: °, °C, ±, ×, ·, →, ⇌, Δ (heat), ‡ (transition state), hν, •, ⊕, ⊖,
δ+, δ−, ≈, ≤, ≥, α β γ δ ε λ μ ν π σ, Å and ‰. It works in the editor (for
species names and arrow conditions, e.g. `-[H_2 | 80 °C]->`), in the PubChem
field, and in the property bar (arrow conditions, texts).

To add a symbol to a text on the canvas, select the text with the pointer
and click the symbol. Files are read and written as UTF-8, so the symbols
survive saving.

![Lone pairs, drawn hydrogens, a rotated ester group and a mechanism arrow](docs/structure_gui.png)

## Journal styles

**Journal style** (left panel) sets the size of everything: bond length, line
width, label size and double-bond spacing of the structures. Scheme arrows,
gaps, arrowheads, conditions, names, canvas texts and lone-pair dots scale
with it, so a figure stays consistent when you switch.

| Style | Bond length | Line width | Labels | Bond spacing | Source |
|-------|-------------|------------|--------|--------------|--------|
| ACS 1996 (default) | 14.4 pt (0.508 cm) | 0.6 pt | 10 pt | 18% | ACS 1996 document settings, RDKit's built-in preset |
| Nature | 10.8 pt (0.381 cm) | 0.6 pt (0.021 cm) | 6 pt | 18% | [Nature Portfolio style guide for chemical structures](https://www.nature.com/documents/nr-chemical-structures-guide.pdf) |
| RSC | 12.2 pt (0.43 cm) | 0.45 pt (0.016 cm) | 7 pt | 20% | RSC author guidelines as published (e.g. [Chemical Science](https://www.rsc.org/publishing/publish-with-us/publish-a-journal-article/chemical-science)); spacing as in ChemDraw's RSC style sheet |
| Wiley 17 pt | 17 pt | 0.75 pt | 12 pt | 18% | Settings given by some Wiley journals, e.g. [Chinese Journal of Chemistry](https://onlinelibrary.wiley.com/page/journal/16147065/homepage/2260_graphics.html) and [Magnetic Resonance in Chemistry](https://analyticalsciencejournals.onlinelibrary.wiley.com/hub/journal/1097458xa/homepage/forauthors.html) |
| Custom | your values | | | | |

Wiley has no single house style: Angewandte, Chemistry – A European Journal
and others each give their own settings (some are the ACS 1996 numbers). The
RSC and Wiley values were taken from the publishers' pages as quoted in search
results, and the pages themselves could not be opened to check them. Before
submitting, compare them with the journal's current author guidelines or
ChemDraw template, and use **Custom** if they differ.

The four boxes under the menu show the style's bond length, line width, label
size and bond spacing. They can be edited when **Custom** is chosen. The style
is saved in the `.smi` file as a `#@style` comment line, which is written only
when the style is not ACS 1996.

What a style cannot set:

- **Font**: labels are drawn with RDKit's built-in sans-serif font (Roboto),
  not Arial or Helvetica. At these sizes it looks very close; if a journal
  insists, change the font of the scheme texts in Inkscape.
- **Wedge (bold) width, hash spacing and margin width**: RDKit has no options
  for these. They follow RDKit's own proportions.
- **Label size** is a whole number of points.

1 pt in these settings is 1 px in the SVG (1 cm = 28.35 pt), so a figure
placed at 100% has the journal's sizes.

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
| **Copy whole canvas as one SVG** | The canvas exactly as laid out: molecules, schemes, arrows and texts, cropped to the drawing. |
| **Copy SVG** on the Canvas tab | Only the selected canvas items, as one SVG. |
| **Copy SVG** on the Tiles tab, or double-click a tile | That tile's SVG. If only one tile is shown, the button copies it without selecting. |
| **Export all SVGs...** | One `.svg` per tile in a folder you choose, plus `canvas.svg` with the whole canvas. Molecule names become file names (unsafe characters replaced by `_`); schemes are `scheme_1.svg`, `scheme_2.svg`, ... |

The clipboard gets both `image/svg+xml` and plain text; paste with `Ctrl+V`
into Inkscape.
| **Save .smi** | The editor text as a `.smi` file. |

The preview zoom and the number of columns only affect the on-screen preview,
not the SVGs. Selection frames and handles are never exported.

### Notes on the SVG

- Transparent background (the white backdrop RDKit normally adds is removed).
- Structures follow the chosen journal style: constant bond length and line
  width for all molecules, so mixing structures from several runs gives
  consistent figures (in the same style).
- Bonds and atom labels are paths: RDKit draws label letters as outlines, so
  in Inkscape they move and recolour but cannot be retyped. Scheme conditions,
  species names and canvas texts are real `<text>`.

### Clipboard on Windows Subsystem for Linux

WSLg does not bridge custom clipboard types, so a Qt program in WSL cannot put
an `image/svg+xml` clipboard entry into Windows applications. Use **Export all
SVGs...** and open the files from the Windows side, or run ChemRD natively
on Windows.

## Window reference

| Control | Function |
|---------|----------|
| Editor | One item per line (molecules and schemes). |
| Canvas tab | All drawings on one canvas, with the tool palette on the right (see [The canvas](#the-canvas-drawing-arrows-by-hand)). |
| Tiles tab | One tile per line, with errors and stereo badges; **Columns** applies here. Tiles do not show canvas edits. |
| Property bar (above the canvas) | Edits the selected arrow, text or rotation in place. |
| Symbol bar (bottom) | Types °, °C, Δ, Greek letters ... at the cursor. |
| PubChem field / button | Add compounds by name or CAS. |
| Journal style | ACS 1996, Nature, RSC, Wiley 17 pt or Custom, with its four values below. |
| Align on core | `auto`, a SMILES/SMARTS, or `none`. |
| Heteroatom | `up`, `down`, `free`. |
| Preview zoom | Size of the on-screen preview and the canvas (0.5 to 4 times). |
| Columns | Tiles per row (1 to 10). |
| Level chain ends | Tilt chains so the ends are level. |
| Flip vertical / horizontal | Mirror all structures. |
| Show CIP labels | Add R/S and E/Z descriptors. |
| Names under structures in schemes | Show species names in schemes. |
| Live update while typing | Re-render about 0.35 s after each edit. Off by default, so it never fights you while typing. |
| Run (`Ctrl+Enter`) | Render now. |
| Copy SVG / Copy whole canvas | Clipboard (see above). |
| Open .smi / Save .smi | Load and save the editor text and the canvas layout. |
| Export all SVGs... | Write the files. |

Changing heteroatom, zoom, columns or a checkbox re-renders after a short
delay. Editing the text or the **Align on core** field re-renders only when
live update is on or when you press Run.

Errors are shown in the tile of the offending line, on the **Tiles** tab
(invalid SMILES, hydrogen only, and so on); the status bar counts them. An error
never stops the other lines from drawing.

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

- There is no automatic line wrapping of long rows. Split long schemes into
  several lines (or branches) and arrange them in Inkscape.
- Branches diverge only: a branch cannot point back into an existing species
  (no converging or cyclic schemes), and its first arrow is always vertical.
- In text schemes there is only the forward arrow. Equilibrium, resonance,
  retrosynthetic and curved arrows are drawn on the canvas.
- Canvas arrows attach to a molecule as a whole, not to a particular atom: a
  curved arrow keeps its place relative to the molecule, but does not know
  which atom or bond it points at, so it does not follow a change of the
  drawing itself (another rotation, flip or alignment).
- Molecules cannot be added or deleted on the canvas, only in the editor, and
  bonds and atoms cannot be changed there: the structure is always the SMILES.
- Atom-level editing (part rotation, lone pairs, H, C labels) works on
  molecules, not on text schemes.
- Lone-pair dots are placed automatically. In crowded spots (an atom with
  three or four bonds and a label), move the dots in Inkscape if needed.
- Arrow ends attached to a molecule keep their relative place in its box when
  the molecule is rotated or flipped; check them after large rotations.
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
3. Draws with RDKit's ACS 1996 mode, which fixes bond length, line width, font
   size and margins, re-scaled to the chosen journal style, into an SVG sized
   to the molecule.
4. For schemes, positions the per-species SVGs, arrows and `<text>` labels in a
   single SVG using group transforms.
5. On the canvas, each drawing is one Qt graphics item, cropped to its ink.
   Arrows and texts are generated as SVG elements from a small model (type,
   ends, bend, labels), which is both what is shown on screen and what is
   exported, so the canvas and the exported SVG always agree.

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
