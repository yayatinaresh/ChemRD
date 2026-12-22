# Properties and mass spectra

[← User guide](README.md)

Press **Properties** at the top right of the canvas to open the panel (press
it again to hide it; it starts hidden). It shows data for the molecule selected on
the canvas (or the selected tile): computed properties, PubChem and NIST data,
ions, isotope patterns, candidate fragments, reference mass spectra and IR
spectra. What you
need for a paper or an SI can be pasted straight under the structure.

- [Properties tab](#properties-tab)
- [Pasting properties below a molecule](#pasting-properties-below-a-molecule)
- [NIST data](#nist-data)
- [Mass spec tab](#mass-spec-tab)
- [Fragments](#fragments)
- [Reference spectra](#reference-spectra)
- [Worked example: characterisation data for aspirin](#worked-example-characterisation-data-for-aspirin)
- [IR tab](#ir-tab)
- [What is sent to PubChem and NIST](#what-is-sent-to-pubchem-and-nist)
- [How the numbers are computed](#how-the-numbers-are-computed)

![Properties of aspirin, pasted below it](properties_gui.png)

Select **one** molecule to fill the panel. Molecules inside text schemes are
pictures, so the panel cannot show them; put the molecule on a line of its
own. Drag the splitter to widen the panel, or all the way right to hide it.

---

## Properties tab

Computed by RDKit, instantly and offline:

| Group | Contents |
|-------|----------|
| Identity | Formula, SMILES, InChI, InChIKey |
| Mass | Molecular weight, monoisotopic mass, nominal mass, elemental analysis (C, H, N, S) |
| Composition | Mass % of each element |
| Drug-likeness | cLogP (Crippen), molar refractivity, TPSA, H-bond donors and acceptors, rotatable bonds, Lipinski violations, Veber rule, fraction sp3, QED |
| Structure | Heavy atoms, all atoms, heteroatoms, rings, aromatic rings, double bond equivalents, stereocentres (undefined ones in brackets), stereo double bonds, charge, radical electrons |
| All RDKit descriptors | All 217 RDKit descriptors (collapsed) |

Type into the **filter** box (`logp`, `mass`, `melting` ...) to find a
property among the 250 or so.

**Fetch from PubChem** adds:

| Group | Contents |
|-------|----------|
| PubChem | CID, name, IUPAC name, formula, weights, XLogP3, TPSA, complexity, counts, 3D volume, InChIKey, **CAS number**, synonyms |
| Experimental (PubChem) | Whatever PubChem holds: physical description, colour/form, odour, **melting and boiling point**, flash point, **solubility**, **density**, vapour pressure, logP, stability, decomposition, **pKa**, Kovats retention index ... |
| Safety (PubChem, GHS) | Pictograms, signal word, hazard statements (H codes), precautionary statement codes |

Experimental fields often have several values from different sources (and
in different units). The panel shows the first; hover over it to see all of
them. PubChem's answers are kept for the rest of the session.

**Copy** puts the ticked rows (all rows, if none is ticked) on the clipboard
as tab-separated text, ready for a spreadsheet or a table in the SI.

## NIST data

**Fetch from NIST** asks the [NIST Chemistry WebBook](https://webbook.nist.gov/)
for the compound and adds what it holds:

| Group | Contents |
|-------|----------|
| NIST | Name, WebBook ID, link to the WebBook page, CAS number |
| NIST: gas phase thermochemistry | ΔfH°gas, S°gas, ΔcH°gas, Cp,gas (at 298 K where given), Shomate equation coefficients |
| NIST: condensed phase thermochemistry | ΔfH° and S° of the liquid or solid, ΔcH°, Cp |
| NIST: phase change | **Boiling, melting and triple point** (in K and °C), critical constants, **ΔvapH**, ΔsubH, ΔfusH, Antoine equation parameters, boiling points at reduced pressure |
| NIST: Henry's law | Henry's law constants in water |
| NIST: ion energetics | Ionization energy, proton affinity, gas basicity, appearance energies |

Where the WebBook gives many values (several measurements, or a value at
many temperatures), the row shows one: NIST's evaluated value, or the one at
298 K. Hover over it to see all of them with their method and reference. A
ticked NIST row pastes as, for example, `ΔfH°gas = −234 ± 2 kJ/mol`.

The WebBook has no API, so ChemRD reads its pages. It needs a few seconds,
because it waits half a second between requests: NIST limits how fast it
may be asked, and answers "rate limit" if asked too often. If that happens,
wait a minute and press the button again. The WebBook covers a few tens of
thousands of mostly small molecules: many larger or new compounds are not
in it. Answers are kept for the rest of the session.

The WebBook's data are © the U.S. Secretary of Commerce (NIST Standard
Reference Database 69). Cite the WebBook and the original reference (in the
tooltip) when you use a value.

## Pasting properties below a molecule

1. Tick the properties you want. Your ticks are remembered for the next
   molecule.
2. Optionally **double-click a value** to change it first, for example to
   keep one of several melting points, or convert °F to °C.
3. Press **Paste below molecule**.

The ticked properties appear under the structure, one per line, in the
journal style's label size, written the way papers write them:

```
C9H8O4            (with subscripts)
MW 180.16
cLogP 1.31
CAS 50-78-2
m.p. 135 °C
```

The pasted text is **attached** to the molecule. It follows when you move,
rotate or redraw the molecule; you can drag it to another spot and it keeps
that offset. Pasting again **replaces** it, so change the ticks and paste
again as often as you like. Otherwise it is an ordinary canvas text: select it
to edit it in the property bar, `Del` deletes it, and it is exported and saved
with the canvas.

## Mass spec tab

![Mass spec tab: an EI fragment marked on the structure, and a PubChem reference spectrum with assigned peaks](mass_spec_gui.png)

**Ion.** Choose the ion to work with:

| Ion | Typical source |
|-----|----------------|
| M+• | EI |
| [M + H]+, [M + Na]+, [M + K]+, [M + NH4]+ | ESI, APCI positive |
| [M − H]−, [M + Cl]−, [M + HCOO]− | ESI negative |

A molecule that is already charged (a quaternary ammonium, say) is its own
ion, M+.

For the chosen ion the panel shows its **m/z** (electron mass included), its
formula, the relative heights of M+1, M+2 ..., and a plot of the full
**isotope pattern**. All isotopes of all atoms are combined, so Cl, Br, S,
Si and metal patterns come out right.

**Paste HRMS line** writes the line journals expect below the molecule:

```
HRMS (ESI) m/z: [M + H]+ calcd for C9H9O4+ 181.0495
```

Add your measured value ("found 181.0491") by editing the text.

## Fragments

The table lists fragment ions the chosen ion could plausibly give, highest
m/z first, each with its formula and how it forms:

- **Simple bond cleavages** of every acyclic single bond, with the charge on
  either piece, named by the cation it gives (acylium, benzylic,
  α-cleavage/onium, aryl, vinyl, alkyl). Also the same pieces after a
  hydrogen transfer (M+•: one H more; [M + H]+: two H more; [M − H]−: two H
  fewer). Adduct ions such as [M + Na]+ get neutral losses only.
- **McLafferty** rearrangement: a carbonyl with a γ-hydrogen loses an alkene.
- **Retro-Diels–Alder** cleavage of cyclohexene rings, with the charge on
  either part.
- **Neutral losses** suggested by the structure, up to three in a row: H2O
  (alcohols, acids), CO, CO2 (acids, esters), ketene (acetates, acetamides),
  CH2O, CH3OH, C2H4, HCN, HF/HCl/HBr/HI, SO2, H2S. For M+• also radical
  losses (H•, CH3•, OH•, OCH3•, C2H5•, halogen atoms, NO2•) and the lost group
  itself carrying the charge (for example m/z 28, CO+•).

Each formula appears once; if several routes give it, they are listed
together.

- **Click a fragment** to mark its atoms on the structure (the atoms kept, or
  for a loss, the group lost).
- **Add fragment to the editor** adds a simple-cleavage fragment as a new
  line, such as `O=[C+]c1ccccc1  m/z 105.0335`, so you can draw it and build
  a fragmentation scheme with canvas arrows.

> **These are candidates, not a predicted spectrum.** The list says nothing
> about which peaks appear or how strong they are, and real spectra contain
> rearrangement ions no simple rule produces. Use it to propose assignments
> for peaks you have measured. For predicted spectra with intensities, use a
> dedicated tool such as CFM-ID.

## Reference spectra

**Reference spectra** fetches the experimental mass spectra PubChem holds for
the compound: GC-MS (NIST, MoNA), LC-MS and MS/MS (MassBank and others). With
**NIST** ticked (the default), it also fetches the EI mass spectra of the
[NIST Chemistry WebBook](#nist-data), which come first in the list. If NIST
does not have the compound, has no spectrum of it or asks to slow down,
PubChem's spectra are shown alone, and the status bar says why. Pick one
from the list:

- The plot shows its peaks. A NIST spectrum is the **full spectrum**, every
  peak. PubChem stores only the **five highest peaks** of each spectrum, so
  that is all there is for those.
- Each peak is matched against the candidate fragments of the spectrum's
  precursor ion: within ±0.5 for unit-resolution spectra, or the larger of
  10 ppm and 5 mDa for accurate masses. Assigned peaks are drawn in blue.
- An accurate-mass peak that no fragment explains gets the elemental formulas
  that fit (marked "formula only").
- Click a row to mark the fragment on the structure; hover to see all
  candidates and the spectrum's details (instrument, collision energy, ID).
- **Paste peak list below molecule** writes `MS (EI) m/z (%): ...` with these
  peaks (the 12 strongest, for a full spectrum).

These are literature reference data. Use them to compare with your own
spectrum, and cite the source (the spectrum ID is in the list) if you quote
them.

## IR tab

The **IR** tab shows the IR spectra the NIST WebBook holds for the compound.
Press **Fetch from NIST** (here or on the Properties tab), then pick a
spectrum from the list. Full-range gas phase spectra come first, then
condensed phase ones, then high-resolution quantitative sets.

The WebBook often keeps a compound's spectra under another of its entries:
the racemate, the entry without stereochemistry, or one stereoisomer. If the
entry that matches your structure has no IR spectrum, ChemRD looks in those
entries too, and their spectra are listed with the entry's name in front
(for example `2-Butanol: gas`).

- The plot is in % transmittance against wavenumber, high wavenumbers on the
  left. Spectra stored as absorbance or in micrometres are converted.
- The strongest bands are picked and labelled: s, m, w = strong, medium,
  weak. Band picking is automatic: check it against the plot before you
  quote it.
- **Paste bands** writes `IR (gas): νmax 1738 (s), 1366 (s), ... cm⁻¹`
  below the molecule.
- **Copy data** puts the spectrum on the clipboard as two columns, cm⁻¹ and
  %T, to plot it with your own data.
- **WebBook page** opens the compound's WebBook page in the browser.

Gas phase spectra differ from the ATR or KBr spectra of the solid. For
example, benzoic acid shows a free O–H at 3582 cm⁻¹ and its C=O at
1770 cm⁻¹ as a gas, where the hydrogen-bonded solid gives a broad O–H and
C=O near 1690 cm⁻¹.

## Worked example: characterisation data for aspirin

1. Type `CC(=O)Oc1ccccc1C(=O)O aspirin` and press `Ctrl+Enter`.
2. Click the structure on the canvas and press **Properties**. The panel
   shows C9H8O4, MW 180.16.
3. Press **Fetch from PubChem**. CAS 50-78-2, the melting points and the
   GHS data appear.
4. Tick Formula, Molecular weight, CAS number and Melting Point;
   double-click the melting point and type `135 °C`; press
   **Paste below molecule**.
5. On the **Mass spec** tab choose **[M + H]+** and press
   **Paste HRMS line**.
6. Press **Reference spectra** and pick a GC-MS EI spectrum: the peaks at
   m/z 120 (loss of ketene and H2O), 92 (then CO), 42 (ketene) and 28 (CO)
   are assigned. Click 120 to see which atoms remain.
7. Drag a selection box around the molecule and its texts and press
   **Copy SVG**: structure, properties and HRMS line come out as one SVG.

## What is sent to PubChem and NIST

Nothing is sent until you press **Fetch from PubChem**,
**Reference spectra** (to NIST as well, if NIST is ticked) or
**Fetch from NIST**. Then the structure's InChIKey
is sent to pubchem.ncbi.nlm.nih.gov (or, if PubChem does not know that key,
the SMILES); for NIST, its InChI is sent to webbook.nist.gov (and, if the
WebBook does not know it, the CAS number PubChem gave, if PubChem was asked
first). Nothing else leaves your computer. A structure a database does not
have (exact stereochemistry and charge included) gives "not in PubChem" or
"not in the NIST WebBook"; the RDKit properties still work.

## How the numbers are computed

- **Masses** use the most abundant isotope of each element, as RDKit's exact
  mass does, and the electron mass for ions. Isotope-labelled atoms
  (`[13CH3]`, `[2H]`) count with their own mass.
- **Elemental analysis** uses average atomic weights.
- **Isotope pattern**: every isotope of every atom is combined; peaks closer
  than 0.01 Da are added together; peaks under 0.05% are dropped.
- **Double bond equivalents** = C − (H + X)/2 + N/2 + 1 (halogens as H,
  Si as C, P and B as N), shown for organic formulas only.
- **Fragments** come from cutting bonds in the molecular graph, and from
  SMARTS patterns for the McLafferty and retro-Diels–Alder rearrangements and
  for the groups behind each neutral loss.
- A salt written as two ions (`[Na+].[O-]C(=O)C`) is treated as one entry
  containing both parts.
