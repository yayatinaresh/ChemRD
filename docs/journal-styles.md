# Journal styles

[← User guide](README.md)

**Journal style** in the left panel sets the size of everything: the bond
length, line width, label size and double-bond spacing of the structures.
Scheme arrows, gaps, arrowheads, conditions, names, canvas texts and lone-pair
dots scale with it, so a figure stays consistent when you switch styles.

| Style | Bond length | Line width | Labels | Bond spacing | Source |
|-------|-------------|------------|--------|--------------|--------|
| ACS 1996 (default) | 14.4 pt (0.508 cm) | 0.6 pt | 10 pt | 18% | ACS 1996 document settings (RDKit's built-in preset) |
| Nature | 10.8 pt (0.381 cm) | 0.6 pt (0.021 cm) | 6 pt | 18% | [Nature Portfolio style guide for chemical structures](https://www.nature.com/documents/nr-chemical-structures-guide.pdf) |
| RSC | 12.2 pt (0.43 cm) | 0.45 pt (0.016 cm) | 7 pt | 20% | RSC author guidelines as published (e.g. [Chemical Science](https://www.rsc.org/publishing/publish-with-us/publish-a-journal-article/chemical-science)); spacing as in ChemDraw's RSC style sheet |
| Wiley 17 pt | 17 pt | 0.75 pt | 12 pt | 18% | Settings given by some Wiley journals, e.g. [Chinese Journal of Chemistry](https://onlinelibrary.wiley.com/page/journal/16147065/homepage/2260_graphics.html) and [Magnetic Resonance in Chemistry](https://analyticalsciencejournals.onlinelibrary.wiley.com/hub/journal/1097458xa/homepage/forauthors.html) |
| Custom | your values | | | | |

## Using a style

1. Pick the style before you arrange the canvas: positions are kept when you
   switch, but structures change size, so gaps change too.
2. For a journal not listed, choose **Custom** and type its four values into
   the boxes under the menu (**Bond**, **Line**, **Labels**, **Spacing**).
   The boxes are read-only for the presets.
3. Place the exported SVG at **100%** in the manuscript: 1 pt in these
   settings is 1 px in the SVG (1 cm = 28.35 pt), so 100% gives the journal's
   sizes.

The style is saved in the `.smi` file as a `#@style` line (only when it is not
ACS 1996), so a figure reopens in the style it was made in.

## How reliable the presets are

- **ACS 1996** and **Nature** come from the primary sources (RDKit's ACS
  preset and Nature's own style guide).
- **RSC** and **Wiley** were taken from the publishers' pages as quoted in
  search results; the pages themselves could not be opened to check them.
- Wiley has no single house style: Angewandte, Chemistry – A European Journal
  and others each give their own settings, some identical to ACS 1996.

Before submitting, compare the numbers with the journal's current author
guidelines or ChemDraw template, and use **Custom** if they differ.

## What a style cannot set

- **Font.** Atom labels are drawn with RDKit's built-in sans-serif (Roboto),
  not Arial or Helvetica. At these sizes it looks very close. Scheme and
  canvas texts are real text in Arial/Helvetica.
- **Wedge width, hash spacing, margins.** RDKit has no options for these;
  they follow its own proportions.
- **Label size** is a whole number of points.
