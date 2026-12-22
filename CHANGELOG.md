# Changelog

Versions follow [semantic versioning](https://semver.org/): the last number
goes up for bug fixes, the middle one for new features, the first one for
changes that break files or habits from earlier versions.

## 1.1.1 (2026-12-22)

### Fixed
- With a dark system theme (Windows dark mode), the reaction builder's
  preview was drawn on the dark theme colour; it is white now, like the
  canvas. The canvas tool palette is light, so its black icons show.
- The reaction scheme in the builder can be copied: **Copy SVG** in the
  builder, and **Copy SVG (selection / selected tile)** copies it while the
  builder is open (it asked for a tile before).

## 1.1.0 (2026-12-22)

### Added
- **Reaction builder** (button above the editor): a reaction written in
  boxes, reactants, reagents above and below the arrow, and products, step
  by step, with a live preview, in its own tab next to Canvas and Tiles.
  Names are looked up on PubChem, the NIST WebBook, or PubChem then NIST.
  It writes an ordinary scheme line, and loads one from the editor to
  change it.

## 1.0.0 (2026-12-22)

First numbered release, with ready-made programs for Windows and Linux.

### Added
- NIST Chemistry WebBook data in the properties panel (**Fetch from
  NIST**): gas and condensed phase thermochemistry, phase change data
  (boiling and melting points, ΔvapH, Antoine constants), Henry's law and
  ion energetics, with all values and references in the tooltips.
- **IR** tab: the WebBook's IR spectra (mostly gas phase), with the main
  bands picked and ready to paste as `IR (gas): νmax ... cm⁻¹`, and the
  data to copy.
- Full NIST EI mass spectra among the **Reference spectra** (Mass spec
  tab), next to PubChem's, with their peaks assigned.
- `--version` option; the version is shown in the window title.

### Fixed
- The Text tool on some Windows systems (pen, touch, touchpad, input
  methods): a new text vanished and the typing went nowhere.

### Earlier work (before version numbers)
Structures and reaction schemes from SMILES in journal styles, the canvas
with reaction and mechanism arrows, structure editing, PubChem lookup, the
properties panel and the mass spectrometry tools.
