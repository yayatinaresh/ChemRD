# The canvas

[← User guide](README.md)

The **Canvas** tab holds every molecule and scheme from the editor as an item
you can move. Draw arrows and text on it, edit the drawing of each structure,
and copy the result as one SVG.

- [Overview](#overview)
- [The tool palette](#the-tool-palette)
- [Arrows](#arrows)
- [Text](#text)
- [The property bar](#the-property-bar)
- [Editing structures](#editing-structures)
- [Changing bonds, atoms and charges (mechanisms)](#changing-bonds-atoms-and-charges-mechanisms)
- [Duplicating](#duplicating)
- [Symbol bar](#symbol-bar)
- [What is kept, and where](#what-is-kept-and-where)
- [Keyboard and mouse](#keyboard-and-mouse)

![Lone pairs, drawn hydrogens, a rotated ester group and a mechanism arrow](structure_gui.png)

---

## Overview

- Each drawing is cropped to its ink, so neighbouring structures can sit
  close together.
- New molecules are placed left to right below what is already there. After
  that, their positions are yours: they survive **Run**, style changes and
  saving.
- The **Tiles** tab is the other view: one tile per editor line, with error
  messages and stereo badges. Tiles do not show canvas edits.
- `Ctrl` + mouse wheel zooms; **Preview zoom** in the left panel sets the
  zoom too.
- Molecules are added and removed in the editor, not on the canvas.

## The tool palette

The palette on the right of the canvas has three groups.

**Draw** (one tool is active at a time; `Esc` returns to Select):

| Tool | Use |
|------|-----|
| Select (pointer) | Click to select, drag to move, drag a box to select several, `Ctrl`+click to add. Hold `Ctrl` while dragging to move only horizontally or vertically. |
| Atom select | Select atoms to edit part of a molecule (see [Editing structures](#editing-structures)). |
| Reaction arrow, dashed arrow | Drag from start to end. |
| Equilibrium arrow | Two half-headed arrows (⇌). |
| Resonance arrow | Double-headed arrow (↔). |
| Retrosynthetic arrow | Open double arrow (⇒). |
| Curved arrow, fishhook | Electron-pair and single-electron arrows for mechanisms, with a bend you can drag. |
| Text (T) | Click and type (see [Text](#text)). |

**Structure**: first five tools that change the structure itself, clicked on
atoms and bonds: Bond, Erase, positive charge, negative charge and add H⁺ (see
[Changing bonds, atoms and charges](#changing-bonds-atoms-and-charges-mechanisms)).
Then buttons that act on the selected atoms or molecules: rotate 15°
left/right, rotate by an angle, clean up, reset, flip left-right, flip
up-down, lone pairs, hydrogens, carbon labels (see
[Editing structures](#editing-structures)).

**Layout:**

| Button | Use |
|--------|-----|
| Align in a row / column | Give the selected items the same centre height (row) or centre x (column). |
| Re-arrange | Forget all molecule positions and lay everything out again. |
| Duplicate | Copy the selection (`Ctrl+D`); see [Duplicating](#duplicating). |
| Delete | Delete the selected arrows and texts (`Del`). |
| Undo, Redo | `Ctrl+Z`, `Ctrl+Shift+Z` or `Ctrl+Y`. Up to 100 steps. |

## Arrows

**Drawing.** Pick an arrow tool and drag. Hold `Ctrl` for an exactly
horizontal or vertical arrow, `Shift` for 15° steps.

**Connecting molecules.** Start the drag on one molecule and release it on
another. The arrow is attached to both: it stops at the edge of each
structure and follows when you move them. If the molecules are too close for
an arrow, the target, and everything beyond it in that row or column, moves
aside to make room. An end released on empty canvas is free. Curved arrows
may start and end on the same molecule (from a lone pair to a bond, say).

**Editing.** Select an arrow to see its handles:

- drag an end to move it, attach it to another molecule, or detach it;
- drag the middle handle of a curved arrow to change its bend;
- drag the line itself to move the free ends (with `Ctrl`, along one axis).

**Conditions.** With one arrow selected, the [property bar](#the-property-bar)
shows its type and its **Above** and **Below** fields; double-click the arrow
to jump into **Above**. The text uses the scheme syntax: `;` for a new line,
`H_2`, `Fe^{3+}`, and `@SMILES` for a structure. It updates as you type, and
goes right and left of a vertical arrow. Curved arrows have no conditions.

## Text

With the **Text** tool, click where the text should go and type. The cursor
jumps to the property bar and the text appears on the canvas as you type;
`Enter` finishes. A text left empty is dropped.

- Edit a text later by clicking it with the Text tool, or by double-clicking
  it with the pointer.
- Use the [text markup](input.md#subscripts-superscripts-and-new-lines-in-text):
  `H_2O`, `Fe^{3+}`, and ` | ` for a new line, or
  [LaTeX](input.md#latex-in-text) as `l"\Delta G^\circ"`.
- Texts are drawn in the journal style's label size.
- Texts pasted from the [properties panel](properties.md) are attached to
  their molecule and move with it.

## The property bar

The bar above the canvas edits whatever is selected; there are no pop-up
dialogs.

| Selection | The bar shows |
|-----------|---------------|
| One arrow | Its type, and **Above** / **Below** conditions. |
| One text | The text. |
| Molecules or atoms | **Rotate by** an angle (`Enter` or **Rotate**), **Clean up**, **Reset**. |
| Nothing | A reminder of the modifier keys. |

Changes show while you type. Each finished edit (`Enter`, or clicking
elsewhere) is one undo step.

## Editing structures

The **Structure** buttons act on the atoms selected with **Atom select**, or,
if no atoms are selected, on the molecules selected with the pointer.

**Selecting atoms** (Atom select tool):

- click an atom; `Shift`+click adds or removes one;
- drag a box around atoms (`Shift` adds); a selection belongs to one molecule;
- double-click an atom to select its whole molecule;
- `Esc` leaves the tool and clears the selection.

| Button | On selected atoms | On selected molecules |
|--------|-------------------|-----------------------|
| Rotate 15° left / right | Turn the atoms by 15° (`Left`/`Right` keys too; with `Shift`, 1°). | Turn each molecule about its centre. |
| Rotate by an angle | Put the cursor in **Rotate by** (counterclockwise; negative = clockwise). | Same. |
| Clean up | Lay out just these atoms again; the rest stays put. | Draw each molecule afresh, in its present orientation. |
| Flip left-right / up-down | Mirror a substituent across the bond it hangs on. | Mirror the molecule. |
| Lone pairs | Show or hide the lone pairs of these atoms. | All atoms except carbon. |
| Hydrogens | Draw the H of these atoms as bonds (C–H, O–H). | All atoms with H. |
| Carbon labels | Write C, CH, CH2, CH3 at these carbons. | All carbons. |
| Reset structure | Remove all of the above, and all bond, atom and charge changes, for the molecule. | Same. |

**Free rotation.** With atoms selected, drag one of them: the selection turns
as you drag. `Shift` gives 15° steps; `Ctrl` stops the dragged atom exactly
level with, or exactly above or below, the pivot, to make a bond horizontal
or vertical.

**Pivot.** If the selected atoms hang on one atom of the rest of the
molecule, they turn about that atom and their bonds keep their length: an OH,
a CH2OH, an ester's OEt, or the two O atoms of a COOH. Otherwise they turn
about their own centre.

**Clean up** repairs what free rotation can leave behind (stretched bonds,
squashed angles). **Reset** drops all edits and returns to the original
layout.

**Lone pairs** are counted from the valence shell of main-group atoms: two on
an alcohol O, three on a halogen or an O⁻, one on an amine N, none on an
ammonium N. They are placed away from bonds, the H of the label and the
charge. In crowded spots, move the dots in Inkscape.

**What changes.** These buttons change only the 2D drawing, never the
molecule (the tools in the next section do change it). Wedges are
recomputed from the chirality, and a change that would draw a double bond
with the wrong E/Z geometry is refused with a message in the status bar.
Labels stay upright at any angle.

**How long edits last.** Edits belong to the molecule's name and survive
**Run**, option changes and saving. Changing the molecule's SMILES drops
them, because the atoms no longer match. While a molecule has rotation or
flip edits, the global alignment, flip and `(degrees)` options leave it
alone; **Reset structure** hands it back to them.

Schemes written as text are fixed pictures: they can be moved but not edited
atom by atom. For full control, put the species on lines of their own and
connect them with canvas arrows.

## Changing bonds, atoms and charges (mechanisms)

Five tools in the **Structure** group change the molecule itself, to draw the
steps of a mechanism. Choose the tool, then click on the structure.

| Tool | Click | Also |
|------|-------|------|
| Bond (=) | A bond: single → double → triple → single. | `Shift`+click or right-click: one order lower (C=O → C–O). Drag from an atom to another atom: a new bond (or one order more if they are bonded). |
| Erase | An atom: delete it with its bonds. A bond: break it. A drawn H: take it off as H⁺. | `Del` deletes the atoms selected with Atom select. |
| ⊕ / ⊖ | An atom: charge +1 / −1. | |
| H⁺ | An atom: protonate it (one more H, charge +1). | The Erase tool on that H takes it off again. |

**To delete an H, draw it first**: select the atom (or molecule) and press
**Hydrogens**, then click the H with Erase.

**Charges follow the electrons.** Each change moves an electron pair, and
the charges are set the way a curved arrow would set them:

| You do | You get | Why |
|--------|---------|-----|
| Erase the H of O–H | O⁻ | The H leaves as H⁺; the pair stays on O. |
| Erase the H of a C–H | C⁻ (carbanion) | Same. |
| Join HO⁻ to a carbonyl C | HO–C, the O neutral | The O⁻ lone pair forms the bond. |
| C=O to C–O (`Shift`+click) | O⁻ | The π pair goes to the more electronegative atom. |
| Erase the C–Br bond | C⁺ and Br⁻ (erasing the Br atom leaves the C⁺) | Same. |
| Protonate one C of C=C, then C=C to C–C | C⁺ on the other carbon | The π pair forms the new C–H bond. |
| C–C to C=C in ethane, or a new C–C bond closing a ring | each C loses an H | No atom has a lone pair to give, so it is an ordinary drawing change. |
| Click the same bond back to its old order | what it was before | Undone exactly, if nothing else changed those atoms. |

**A step half done** is allowed. In arrow pushing, one bond forms while
another breaks. Make one change, then the next. In between, an atom with the
wrong number of bonds for its charge is **ringed in red** on screen, never in
the SVG. The status bar says which element it is. For example, the carbonyl
carbon has five bonds after HO⁻ joins it, until the C=O becomes C–O.

**Joining two molecules.** Drag from an atom of one molecule to an atom of
another. The second molecule moves next to the first, so the new bond has
the usual length, and becomes part of the first one. Its own canvas item disappears, and
attached arrows and texts become free. Put both on one editor line instead
(`CC(C)=O.[OH-]  acetone + HO-`) to keep them as one item from the start.
**Reset structure** on the joined molecule brings the other one back.

**Example: enolate of acetone.**

1. `CC(C)=O  acetone` in the editor, Run.
2. Atom select: click a CH3 carbon, press **Hydrogens**.
3. Erase: click one of its H. It becomes CH2⁻.
4. Bond: click the CH2–C bond. It becomes C=C, and the carbonyl C is ringed.
5. Bond with `Shift`: click C=O. The result is the enolate, CH2=C(O⁻)CH3,
   with nothing ringed.

![Acetone and its enolate, made with the Erase and Bond tools](mechanism.png)

For a whole mechanism, select the molecule and press `Ctrl+D` for each next
step ([Duplicating](#duplicating)), edit each copy, and connect them with
arrows. Curved arrows go on the earlier step.

**What is kept.** The edited structure is saved with the canvas and survives
**Run**, but, like the other edits, it is dropped when that line's SMILES
changes. The properties panel shows the edited molecule, but only once no
atom is ringed. Edited structures are drawn kekulized (alternating single and
double bonds), and double-bond E/Z and stereocentres next to a change may be
lost: check the wedges.

## Duplicating

`Ctrl+D` (or **Duplicate** in the palette) copies the selected molecules,
arrows and texts, and places the copy to the right of the selection.

- Each molecule gets a **new line at the end of the editor**, since
  molecules come from the editor: `CC(C)=O  acetone` gives
  `CC(C)=O  acetone 2`, then `acetone 3`. A rotation such as `(30)` is
  kept.
- The copy keeps **all canvas edits**: rotations, flips, lone pairs, H, C
  labels, and bond, atom and charge changes. Duplicate a molecule, edit the
  copy, and you have the next step of a mechanism.
- Texts attached to a copied molecule are copied with it. A copied arrow
  connects the copies when both of its molecules were copied, and has free
  ends otherwise.
- Schemes written as text are not duplicated: copy their line in the editor.
- The new lines are ordinary editor lines: rename them there (the canvas
  edits stay with the old name, so rename before editing). The editor's own
  undo (`Ctrl+Z` in the editor) takes them out again.

## Symbol bar

The row along the bottom of the window types a symbol at the cursor:
°, °C, ±, ×, ·, →, ⇌, Δ (heat), ‡ (transition state), hν, •, ⊕, ⊖, δ+, δ−,
≈, ≤, ≥, α β γ δ ε λ μ ν π σ, Å and ‰.

It types into whichever text field has the cursor: the editor, the PubChem
field, or the property bar. To add a symbol to a canvas text, select the text
with the pointer and click the symbol. Files are read and written as UTF-8, so
symbols survive saving.

## What is kept, and where

| What | Kept across Run | Saved in the `.smi` file |
|------|-----------------|--------------------------|
| Molecule positions | yes, by name | yes |
| Arrows, their conditions and attachments | yes | yes |
| Texts (including pasted properties) | yes | yes |
| Structure edits (rotations, flips, lone pairs, H, C labels, bonds, atoms, charges) | yes, until the SMILES changes | yes |
| Journal style | yes | yes, unless it is ACS 1996 |

If you rename or remove a molecule, the arrow ends attached to it stay where
they were as free ends, and attached texts stay where they were. See
[the file format](output.md#the-smi-file) for how this is stored.

## Keyboard and mouse

| Key or action | Effect |
|---------------|--------|
| `Ctrl+Enter` | Run (draw the editor again). |
| `Esc` | Back to the Select tool; clear the selection. |
| `Del` or `Backspace` | Delete the selected arrows and texts, or the atoms selected with Atom select. |
| `Shift`+click or right-click (Bond tool) | Lower a bond's order by one. |
| Arrow keys | Move the selection by 1 pt (`Shift`: 10 pt). |
| `Left` / `Right` with Atom select | Rotate the selected atoms by 15° (`Shift`: 1°). |
| `Ctrl+A` | Select everything on the canvas. |
| `Ctrl+D` | Duplicate the selection (molecules get a new editor line). |
| `Ctrl+Z`, `Ctrl+Shift+Z` / `Ctrl+Y` | Undo, redo. |
| `Ctrl` + wheel | Zoom. |
| `Ctrl` while dragging | Horizontal or vertical only (items, arrows, arrow ends, atom rotation). |
| `Shift` while drawing an arrow or rotating | 15° steps. |
| Double-click an arrow | Edit its conditions. |
| Double-click a text | Edit it. |
| Double-click an atom (Atom select) | Select the whole molecule. |
| Double-click a tile | Copy its SVG. |
