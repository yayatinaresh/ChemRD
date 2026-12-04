# Getting the drawings out

[← User guide](README.md)

- [Copying and exporting](#copying-and-exporting)
- [What the SVG contains](#what-the-svg-contains)
- [Into Inkscape, Word or LaTeX](#into-inkscape-word-or-latex)
- [The .smi file](#the-smi-file)
- [Clipboard on WSL](#clipboard-on-wsl)

---

## Copying and exporting

| Action | What you get |
|--------|--------------|
| **Copy whole canvas as one SVG** | The canvas as laid out: molecules, schemes, arrows and texts, cropped to the drawing. |
| **Copy SVG** on the Canvas tab | Only the selected items, as one SVG. Texts attached to a molecule are separate items: include them in the selection. |
| **Copy SVG** on the Tiles tab, or double-click a tile | That tile's SVG. With only one tile, the button copies it without selecting. |
| **Export all SVGs...** | One `.svg` per tile in a folder you choose, plus `canvas.svg` with the whole canvas. Names become file names (characters other than letters, digits, `-`, `_` and `.` become `_`); schemes are `scheme_1.svg`, `scheme_2.svg` ... |
| **Save .smi** | The editor text with the canvas layout and style (see [below](#the-smi-file)). |

The clipboard gets both `image/svg+xml` and plain text, so `Ctrl+V` in
Inkscape pastes the drawing. Selection frames, handles and atom highlights are
never exported. Preview zoom and the number of tile columns affect only the
screen.

## What the SVG contains

- **Transparent background** (RDKit's white backdrop is removed).
- **Real sizes**: 1 px in the SVG is 1 pt of the [journal style](journal-styles.md),
  and every molecule has the same bond length and line width, so drawings
  from different runs match.
- **Bonds and atom labels are paths.** RDKit draws label letters as
  outlines: in Inkscape they move and recolour but cannot be retyped.
- **Texts are real `<text>`**: scheme conditions, species names, canvas
  texts and pasted properties, in Arial/Helvetica, with sub- and superscripts
  as `<tspan>`s. They stay editable.
- **Structure**: each molecule is one group (`<g>`); arrows and texts are
  separate elements on top. Ungroup in Inkscape to adjust anything.

## Into Inkscape, Word or LaTeX

- **Inkscape / Illustrator / Affinity**: paste with `Ctrl+V`, or open the
  exported file. Place at 100% to keep the journal sizes.
- **Word / PowerPoint** (recent versions): Insert → Pictures → the `.svg`
  file. Older versions need a PDF or EMF: convert in Inkscape.
- **LaTeX**: convert to PDF, for example
  `inkscape figure.svg --export-type=pdf`, then `\includegraphics{figure.pdf}`.
  Or use the `svg` package, which runs Inkscape for you.

## The .smi file

**Save .smi** writes a plain text file: the editor text, line for line, plus
up to two comment lines at the end that ChemRD reads back:

```
OCc1ccc(C=O)o1  HMF
OCc1ccc(CO)o1   BHMF
#@style {"name":"Nature","bond":10.8,"line":0.6,"font":6,"spacing":0.18}
#@canvas {"pos":{"HMF":[0.0,0.0],"BHMF":[120.5,0.0]},"arrows":[...],"texts":[...],"edits":{...}}
```

| Line | Contents | Written when |
|------|----------|--------------|
| `#@style` | Journal style name and its four values. | The style is not ACS 1996. |
| `#@canvas` | Molecule positions, arrows (type, ends, bend, conditions), texts (with the molecule they are attached to), and structure edits. | The canvas has anything to keep. |

Other programs see these as comments, so the file stays a normal SMILES
list. Files are UTF-8. `python chemrd.py file.smi` opens a file at start.

## Clipboard on WSL

WSLg does not pass custom clipboard types to Windows, so a Qt program in WSL
cannot paste `image/svg+xml` into Windows applications. Use
**Export all SVGs...** and open the files from Windows, or run ChemRD on
Windows directly.
