# Reference

[← User guide](README.md)

- [The window](#the-window)
- [Left panel](#left-panel)
- [Troubleshooting](#troubleshooting)
- [Limitations](#limitations)
- [How it works](#how-it-works)

---

## The window

![The main window](gui.png)

| Part | Function | Guide |
|------|----------|-------|
| Editor | One molecule or scheme per line; starts empty. | [Writing molecules and schemes](input.md) |
| Example button | Shows an example; press again to return to your work. | [Writing molecules and schemes](input.md) |
| PubChem field | Add compounds by name or CAS number. | [Adding compounds](input.md#adding-compounds-from-pubchem) |
| Canvas tab | All drawings on one canvas, with arrows and text. | [The canvas](canvas.md) |
| Tiles tab | One tile per line, with errors and stereo badges. | [Stereochemistry](input.md#stereochemistry) |
| Property bar | Edits the selected arrow, text, or rotation. | [The property bar](canvas.md#the-property-bar) |
| Tool palette | Draw, Structure and Layout tools. | [The tool palette](canvas.md#the-tool-palette) |
| Properties button and panel | Top right of the canvas: shows or hides the properties and mass spectra of the selected molecule (hidden at start). | [Properties and mass spectra](properties.md) |
| Symbol bar | Types °, °C, Δ, Greek letters ... at the cursor. | [Symbol bar](canvas.md#symbol-bar) |
| Status bar | Messages, counts of items and errors. | |

The three columns are separated by splitters: drag them to resize, or drag a
side panel to the edge to hide it.

## Left panel

| Control | Function |
|---------|----------|
| Journal style | ACS 1996, Nature, RSC, Wiley 17 pt or Custom; the four boxes below show (and for Custom, set) its bond length, line width, label size and bond spacing. See [Journal styles](journal-styles.md). |
| Align on core | `auto`, a SMILES/SMARTS, or `none`. See [Alignment](input.md#alignment-orientation-and-rotation). |
| Heteroatom | `up`, `down` or `free`: where a ring core's heteroatom points. |
| Preview zoom | Size of tiles and canvas on screen (0.5 to 4 times); does not change the SVG. |
| Columns | Tiles per row (1 to 10). |
| Level chain ends | Tilt even zigzags so both ends are level. |
| Flip vertical / horizontal | Mirror all structures. |
| Show CIP labels | Write R/S and E/Z. |
| Names under structures in schemes | Show species names in text schemes. |
| Live update while typing | Redraw 0.35 s after each change in the editor. Off by default. |
| Run (`Ctrl+Enter`) | Draw now. |
| Copy SVG | The canvas selection, or the selected tile. |
| Copy whole canvas as one SVG | Everything on the canvas. |
| Open .smi / Save .smi | Load and save the editor text, canvas and style. |
| Export all SVGs... | One file per tile plus `canvas.svg`. |

Changes to the style, heteroatom, zoom, columns and checkboxes redraw after a
short delay. Changes to the editor text and **Align on core** redraw on
**Run**, or while typing with live update on.

Errors (invalid SMILES, an unknown branch species, ...) are shown on the
tile of the offending line, on the **Tiles** tab, and counted in the status
bar. An error never stops the other lines from drawing.

## Troubleshooting

| Symptom | Cause and fix |
|---------|---------------|
| "Invalid SMILES" | Check case (aromatic atoms lowercase), brackets and ring-closure digits. |
| "Bad core" | **Align on core** is not valid SMILES/SMARTS. Use `auto` or `none`. |
| "H2 / H+ cannot be drawn" | Hydrogen-only species have no drawable atoms; write them as text (`H_2`, `H^+`). |
| A tile says `not aligned` | Aligning would have drawn an E/Z double bond wrongly, so that molecule was drawn on its own layout. |
| A molecule ignores the flip / rotation options | It has canvas edits. Select it and press **Reset structure**. |
| Positions or edits were lost after editing a line | They belong to the molecule's name (edits also to its SMILES). Renaming or changing the SMILES starts fresh. |
| A structure overlaps itself after rotating part of it | Select those atoms and press **Clean up**, or **Reset**. |
| "branch: no species ... earlier in this scheme" | The branch line must name a species of the scheme above it, by its name or SMILES, spelled exactly. |
| The properties panel is missing or empty | Press **Properties** (top right of the canvas). Select exactly one molecule. Species inside text schemes cannot be shown; put the molecule on its own line. |
| PubChem: "no connection" | No internet, or a proxy/firewall blocking pubchem.ncbi.nlm.nih.gov. |
| PubChem: "not in PubChem" | PubChem has no compound with exactly this structure (stereo and charge included). |
| Paste into a Windows program fails from WSL | See [Clipboard on WSL](output.md#clipboard-on-wsl); use Export. |
| Install or start-up errors | See [Installation problems](installation.md#installation-problems). |

## Limitations

**Drawing**

- Molecules are added and removed only in the editor. The canvas can change
  bonds, delete atoms, move H⁺ and set charges, but it cannot add new atoms
  or elements (write them in the editor) and does not draw from scratch.
- An edited structure is drawn kekulized; E/Z and stereocentres next to an
  edit may be lost.
- No Fischer or Haworth projections, only skeletal formulas.
- Organometallic and coordination compounds use RDKit's generic layout and
  may need tidying by hand.
- Stereochemistry is never guessed: no stereo in the SMILES, no wedges.
- Lone-pair dots are placed automatically; in crowded spots move them in
  Inkscape.
- Atom-label font is RDKit's Roboto; wedge width and hash spacing cannot be
  set (see [Journal styles](journal-styles.md#what-a-style-cannot-set)).

**Schemes and arrows**

- Long scheme rows are not wrapped; split them into branches or arrange
  separate molecules on the canvas.
- Branches only diverge (no converging or cyclic schemes), and a branch's
  first arrow is vertical.
- Text schemes have only forward arrows; other arrow types are canvas only.
- Canvas arrows attach to a molecule as a whole, not to an atom: after a
  large rotation or flip of that molecule, check where they point.
- No stoichiometric coefficients; write them into the species name.
- Text widths are estimated from Arial metrics, so a substitute font in your
  SVG editor may shift centring slightly.

**Data**

- Fragment ions are rule-based candidates without intensities, not a
  predicted spectrum.
- PubChem reference spectra contain only the five highest peaks.
- A salt written as two ions is treated as one entry with both parts.
- RSC and Wiley style values could not be checked against the publishers'
  own pages (see [Journal styles](journal-styles.md#how-reliable-the-presets-are)).

## How it works

For each editor line, ChemRD:

1. parses the SMILES with RDKit and makes 2D coordinates with CoordGen;
2. if a template applies (the typed core, the shared core, or the molecule's
   longest chain), lays the molecule out on it with RDKit's depiction
   matching, then applies the heteroatom, rotation and flip rules, and
   recomputes the wedges from the chirality;
3. draws it with RDKit's ACS 1996 drawing mode, rescaled to the journal
   style, into an SVG sized to the molecule;
4. for a scheme, places the species SVGs, arrows and `<text>` labels into one
   SVG with group transforms.

On the canvas each drawing is one Qt graphics item, cropped to its ink.
Arrows and texts are built as SVG elements from a small model (type, ends,
bend, labels), which is both what is drawn on screen and what is exported,
so screen and SVG always agree. Structure edits are stored as atom
coordinates and flags per molecule and applied when it is drawn.

Properties come from RDKit's descriptor functions; masses, isotope patterns
and fragments from ChemRD's own code (see
[How the numbers are computed](properties.md#how-the-numbers-are-computed));
PubChem data from its PUG REST and PUG View services.

Everything is in `chemrd.py`, in this order: input parsing, templates and
alignment, PubChem lookup, properties and mass spectra, drawing, scheme
composition, the Qt widgets, and the self-test (`--selftest`).
