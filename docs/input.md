# Writing molecules and schemes

[← User guide](README.md)

Everything ChemRD draws comes from the editor on the left: one item per line,
written as text. This page covers what you can write there.

The editor starts empty. **Example**, above the editor, swaps your text and
canvas for an example of molecules, schemes and branches with the syntax
explained in comments; press it again to get your own work back. Changes
made to the example are not kept, and opening a file ends the example.

- [Molecules](#molecules)
- [Reaction schemes](#reaction-schemes)
- [Branched schemes](#branched-schemes)
- [Subscripts, superscripts and new lines in text](#subscripts-superscripts-and-new-lines-in-text)
- [Ions, radicals, salts and small molecules](#ions-radicals-salts-and-small-molecules)
- [Stereochemistry](#stereochemistry)
- [Alignment, orientation and rotation](#alignment-orientation-and-rotation)
- [Adding compounds from PubChem](#adding-compounds-from-pubchem)

---

## Molecules

```
SMILES  name  (degrees)
```

| Part | Required | Meaning |
|------|----------|---------|
| `SMILES` | yes | The structure. No spaces inside it. |
| `name` | no | Free text, spaces allowed. Used as the tile label, the canvas key and the exported file name. Defaults to `mol0`, `mol1`, ... |
| `(degrees)` | no | Rotate the drawing counterclockwise, e.g. `CCO ethanol (90)`. Negative values turn clockwise; `(45 deg)` also works. |

```
CC(=O)O  acetic acid
c1ccccc1O  phenol (30)
OC[C@@H](O)[C@@H](O)[C@H](O)[C@@H](O)CO  sorbitol
```

- Blank lines are skipped; a line starting with `#` is a comment.
- SMILES is case sensitive: `c` is an aromatic carbon, `C` an aliphatic one,
  so `cc(=o)o` is not acetic acid but `CC(=O)O` is.
- Names identify molecules on the canvas. Two lines with the same name get
  the keys `name` and `name#2`. If you rename a molecule, its canvas position
  and edits are forgotten (they belong to the old name).
- A line containing an arrow is a [reaction scheme](#reaction-schemes)
  instead.

Press **Run** (`Ctrl+Enter`) to draw, or tick **Live update while typing**.

## Reaction schemes

Any line containing an arrow is one scheme, drawn as a single picture:

```
O=Cc1ccco1 furfural + N -[MeOH | 25 °C]-> OC(N)c1ccco1 hemiaminal -[−H_2O]-> N=Cc1ccco1 imine -[H_2 ; cat. | 80 °C]-> NCc1ccco1 furfurylamine
```

![A reaction scheme](schemes_gui.png)

| Element | Written as | Notes |
|---------|-----------|-------|
| Species | `SMILES name (degrees)` | Name and rotation optional. The name is printed under the structure. |
| Plus sign | `A + B` | A space on each side. (`[NH4+]` is fine: its plus has no spaces.) |
| Plain arrow | `->` | A space on each side. |
| Arrow with conditions | `-[above \| below]->` | Text above the arrow, `\|`, text below. Either side may be empty: `-[H_2]->`, `-[\| 80 °C]->`. |
| Several lines | `-[MeOH ; 80 °C \| H_2 ; Pd/C]->` | `;` starts a new line. |
| Structure on the arrow | `-[@C=O ; cat. \| @CC(=O)O ; 100 °C]->` | An entry starting with `@` is `@SMILES (degrees)`, drawn as a structure. |

- All structures in a scheme are drawn at the same scale and centred on the
  arrow line.
- The species of a scheme are aligned to each other like ordinary molecules
  (see [alignment](#alignment-orientation-and-rotation)). Very small species
  (fewer than three heavy atoms, such as NH3 or H2O) are drawn on their own.
- **Names under structures in schemes** switches the names on or off.
- A scheme line is one row. For more rows, add branches, or draw the scheme
  on the [canvas](canvas.md) from separate molecules.
- Text schemes have only the forward arrow. Equilibrium, resonance,
  retrosynthetic and curved arrows are drawn on the canvas.

### Reaction builder

If you prefer boxes to typing the syntax, press **Reaction builder** above
the editor, or open the **Reaction builder** tab next to **Canvas** and
**Tiles**. Go back with the **Canvas** tab or **Back to canvas**; the
builder keeps what is in it. It is laid out like a reaction:

| Box | What goes in |
|-----|--------------|
| **Reactants** (left) | One species per line: a SMILES, optionally followed by a label (`O=Cc1ccco1 furfural`), or simply a **name** (`ammonia`, `benzaldehyde`), which is looked up a moment after you stop typing |
| **Above the arrow** | One entry per line (reagents, catalyst). `@SMILES` draws a structure |
| **Below the arrow** | One entry per line (solvent, temperature, time) |
| **Products** (right) | Like the reactants |

- The **preview** shows the scheme as it will be drawn, and the line below it
  is the scheme line it writes. **Copy SVG** (or the main **Copy SVG**
  button while the builder is open) copies the scheme to the clipboard.
- **Add step →** continues the scheme: the products of this step are the
  starting materials of the next. ◀ ▶ go back and forth between the steps;
  **Remove this step** takes out the current arrow and its products.
- **Add to editor** appends the scheme as a new line and draws it. After
  that, the button becomes **Update line N**: change something and press it
  again to replace that line.
- To change a scheme that is already in the editor, put the cursor on its
  line and press **Reaction builder**: the line is loaded into the boxes.
- **Look names up on** chooses where names are looked up: **PubChem, then
  NIST** (the default: the NIST Chemistry WebBook is tried for names PubChem
  does not know), **PubChem** or **NIST** only. Below the preview, each name
  is listed with the SMILES found and where it came from. A name neither
  knows is shown in red; write its SMILES instead.
  Branches (`>` lines) are not edited in the builder; add them in the editor.

## Branched schemes

A line starting with `>` is a **branch** of the scheme line above it. It names
a species already in the scheme and continues from there:

```
O=Cc1ccc(CO)o1 HMF -[H_2 | Pt]-> OCc1ccc(CO)o1 BHMF -[H_2]-> OCC1CCC(CO)O1 BHMTHF
> HMF -[O_2 | Au]-> O=Cc1ccc(C=O)o1 DFF -[O_2]-> OC(=O)c1ccc(C(=O)O)o1 FDCA
>^ HMF -[H_2O | H^+]-> CC(=O)CCC(=O)O levulinic acid
```

![A branched scheme](branches_gui.png)

| Written as | Meaning |
|-----------|---------|
| `> species -[...]-> product ...` | Branch from `species`: its name or SMILES, anywhere earlier in the scheme (an earlier branch too). If two species match, the latest one is used. |
| `>v species ...` | Branch downwards. |
| `>^ species ...` | Branch upwards. |

- The first arrow of a branch is vertical; the rest of the branch is a normal
  row continuing to the right.
- On a vertical arrow the part before `|` goes on the right, the part after
  it on the left.
- Plain `>` goes down if there is room, otherwise up. Each branch goes into
  the nearest row where it fits without overlapping anything.
- A species can have one branch going down and one going up; a third is
  reported as an error.
- Branch lines must follow their scheme line (comment and blank lines in
  between are fine). Branches only diverge: a branch cannot point back into
  an existing species.

## Subscripts, superscripts and new lines in text

This markup works everywhere text is drawn: species names in schemes, arrow
conditions, and canvas texts.

| You type | You get | Rule |
|----------|---------|------|
| `H_2O` | H₂O | `_` + digits, or `_` + one letter |
| `Fe_{12}` | Fe₁₂ | `_{...}` for anything longer |
| `H^+` | H⁺ | `^` + optional digits and a sign, or digits, or one letter |
| `Fe^{3+}` | Fe³⁺ | `^{...}` for anything longer |
| `SO_4^{2-}` | SO₄²⁻ | combine freely |
| `fr\_ester` | fr_ester | a backslash makes the next `_`, `^`, `\|` or `\` literal |
| `MW 180.16 \| m.p. 135 °C` | two lines | canvas texts only: `\|` starts a new line |

- Because `_` is a subscript marker, avoid underscores in species names
  inside schemes (use a hyphen or a space). In plain `SMILES name` lines,
  underscores in names are literal.
- The text is real SVG `<text>` in Arial/Helvetica, so it stays editable in
  Inkscape.
- The [symbol bar](canvas.md#symbol-bar) at the bottom of the window types
  °, Δ, hν, ‡, Greek letters and more.

## LaTeX in text

For anything the markup above cannot do, write LaTeX math between `l"` and
`"`. It can be mixed with normal text and markup on the same line:

| You type | You get |
|----------|---------|
| `l"\Delta G^\circ_{298}" = -45 kJ mol^{-1}` | Δ*G*°₂₉₈ = −45 kJ mol⁻¹ |
| `l"k = \frac{k_B T}{h} e^{-\Delta G^\ddagger/RT}"` | the Eyring equation, with a real fraction |
| `l"\mathrm{TOF} = 120\,\mathrm{h}^{-1}"` | upright TOF and h with a thin space |
| `l"\alpha,\beta"-unsaturated` | α,β-unsaturated |

- Everything inside `l"..."` is math mode, as between `$...$` in LaTeX:
  letters are italic (use `\mathrm{...}` for upright), and spaces are
  ignored (use `\,` or `\ `).
- It is typeset by matplotlib's *mathtext*, which needs no LaTeX installation
  but understands only the common subset of LaTeX math: Greek letters,
  sub/superscripts, `\frac`, `\sqrt`, `\sum`, accents, arrows, `\mathrm`,
  `\mathbf` and most symbols. There is no `\usepackage`, `\ce{}` (mhchem) or
  matrix environment.
- The math font is Arial when matplotlib can find it, otherwise DejaVu Sans.
- LaTeX is drawn as outlines (`<path>`), not as `<text>`, so in Inkscape it
  scales and recolours but cannot be retyped.
- LaTeX that mathtext cannot read is shown as typed, `l"..."` included, so a
  mistake is easy to spot.
- `l"` only starts LaTeX after a space or punctuation, so `Cl"` is not
  affected. In a canvas text, `|` inside `l"..."` is part of the LaTeX, not
  a new line. In scheme conditions, LaTeX cannot contain `;`, `|` or `]`,
  which separate the conditions.
- It needs the `matplotlib` package (see [Installation](installation.md));
  without it `l"..."` is shown as typed.

## Ions, radicals, salts and small molecules

Charges and radicals go inside square brackets.

**Ions** (give the hydrogen count explicitly):

| Species | SMILES |
|---------|--------|
| ammonium | `[NH4+]` |
| hydroxide | `[OH-]` |
| acetate | `CC(=O)[O-]` |
| methylammonium | `C[NH3+]` |
| iron(III), copper(II) | `[Fe+3]`, `[Cu+2]` |

**Salts** have a dot between the parts: `[Na+].[Cl-]`, `CC(=O)[O-].[Na+]`.
The parts are laid out side by side.

**Radicals** are bracket atoms with fewer hydrogens than normal:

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

Watch out: a bare `[O-]` is a radical anion; hydroxide is `[OH-]`. Bare metal
ions are drawn without a radical dot, even though RDKit counts one.

**Small molecules** without bonds (`N`, `O`, `C` and the ions above) are drawn
in the same style. `*` draws a dummy atom, handy as a placeholder for a
catalyst surface site.

**Hydrogen-only species** (H2, H+) have no drawable atoms. Write them as text,
for example `H^+` or `H_2` in arrow conditions.

![Ions and radicals](ions_gui.png)

## Stereochemistry

Stereochemistry comes from the SMILES (`@`, `@@`, `/`, `\`); it is never
guessed. Defined centres are drawn with wedges and hashes.

On the **Tiles** tab, a molecule with stereo elements gets a badge such as
`stereo: 4 of 4 defined`, amber if some are undefined. That is a warning
only: undefined centres are drawn without wedges, which is right for a
racemate and a hint to check the SMILES otherwise.

**Show CIP labels (R/S, E/Z)** writes the CIP descriptors next to the
stereocentres and double bonds, using RDKit's new CIP labeller.

Every rotation, flip and alignment recomputes the wedges from the chirality,
so changing the drawing never changes the stereochemistry it shows.

![CIP labels](cip_gui.png)

**Open-chain sugars.** PubChem returns `glucose` as the pyranose ring. For the
open chain ask for `aldehydo-D-glucose` or `keto-D-fructose`, or type an
isomeric open-chain SMILES. Alditols such as sorbitol (`D-glucitol`) are
acyclic already.

## Alignment, orientation and rotation

Molecules that share a core should face the same way, so the reader sees the
change at the functional group. The **Align on core** field decides how:

| Value | Behaviour |
|-------|-----------|
| `auto` (default, or empty) | Align on the largest skeleton all molecules share. One molecule, or nothing shared: straighten the molecule's longest chain into a zigzag. |
| a SMILES or SMARTS, e.g. `c1ccoc1` or `OCCCCCCO` | Always align on this core. Molecules without it are drawn normally. |
| `none` | No alignment: RDKit's default layout. |

![Aligned diols](align_gui.png)

| Control | Effect |
|---------|--------|
| **Heteroatom** `up` / `down` / `free` | For ring cores: turn the drawing so the ring heteroatom (the furan O, say) points straight up or down. `free` leaves RDKit's orientation. No effect on chain cores. |
| **Level chain ends** | A zigzag with an even number of bonds has its ends half a step apart; this tilts it slightly so both ends are level. |
| **Flip vertical / horizontal** | Mirror all drawings. |
| `(degrees)` after a SMILES | Rotate that structure. Labels are redrawn upright. |

If aligning would draw an E/Z double bond with the wrong geometry, that
molecule is drawn unaligned and its tile says `not aligned`, rather than
silently drawing the wrong isomer.

These options apply to every molecule. To turn or flip one molecule, or part
of one, use the [structure tools on the canvas](canvas.md#editing-structures).

## Adding compounds from PubChem

Type compound names or CAS numbers into the field under the editor, separated
by `;`, and press **Add from PubChem** or `Enter`:

```
aspirin; 50-78-2; caffeine
```

Each result is appended to the editor as a `SMILES  name` line, with the name
you typed. The requests run in the background; the status bar reports names
that were not found. This sends the names you typed to
pubchem.ncbi.nlm.nih.gov.
