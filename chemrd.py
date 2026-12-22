#!/usr/bin/env python
"""
ChemRD: Qt app that draws molecules and reaction schemes from SMILES / PubChem names
as aligned ACS 1996 SVGs.

Type or load molecules (or reaction-scheme lines with arrows) as "SMILES  name" lines, see live ACS 1996 previews
aligned on a common core, click a tile to copy its SVG (paste straight into
Inkscape), or export everything to a folder.

Self-contained: needs only rdkit and PySide6.

Usage:
    python chemrd.py [molecules.smi]
    python chemrd.py --version | --selftest
"""
__version__ = "1.1.1"
import json
import math
import os
import sys
import urllib.error
import urllib.parse
import urllib.request

from rdkit import Chem, RDLogger
from rdkit.Chem import rdDepictor, rdFMCS, rdCIPLabeler
from rdkit.Geometry import Point2D, Point3D
from rdkit.Chem.Draw import rdMolDraw2D

import re
from PySide6.QtGui import (
    QShortcut, QKeySequence, QAction, QActionGroup, QColor, QIcon, QImage, QPainter,
    QPainterPath, QPainterPathStroker, QPen, QPixmap, QFont, QFontMetricsF, QTextCursor,
    QDesktopServices, QPalette,
)
from PySide6.QtCore import (
    Qt, QTimer, QByteArray, QMimeData, QPointF, QRectF, QSize, QThread, Signal, QUrl,
)
from PySide6.QtWidgets import (
    QApplication, QMainWindow, QWidget, QSplitter, QVBoxLayout, QHBoxLayout,
    QFormLayout, QPlainTextEdit, QLineEdit, QComboBox, QPushButton, QLabel,
    QScrollArea, QGridLayout, QFrame, QFileDialog, QDoubleSpinBox, QSpinBox,
    QMessageBox, QCheckBox, QGraphicsItem, QGraphicsScene, QGraphicsView, QStyle,
    QTabWidget, QGraphicsRectItem, QGraphicsLineItem, QToolButton, QTreeWidget, QTreeWidgetItem,
)
from PySide6.QtSvg import QSvgRenderer
from PySide6.QtSvgWidgets import QSvgWidget


def orient(mol, match, direction):
    """Rotate the 2D drawing so the core's heteroatom points straight
    down (or up) from the core centroid, i.e. the ring sits upright."""
    import math
    conf = mol.GetConformer()
    pts = [conf.GetAtomPosition(i) for i in match]
    cx = sum(p.x for p in pts) / len(pts)
    cy = sum(p.y for p in pts) / len(pts)
    het = [i for i in match if mol.GetAtomWithIdx(i).GetAtomicNum() != 6]
    if not het:
        return
    h = conf.GetAtomPosition(het[0])
    target = -math.pi / 2 if direction == "down" else math.pi / 2
    t = target - math.atan2(h.y - cy, h.x - cx)
    c, s = math.cos(t), math.sin(t)
    for i in range(mol.GetNumAtoms()):
        p = conf.GetAtomPosition(i)
        x, y = p.x - cx, p.y - cy
        conf.SetAtomPosition(i, Point3D(c * x - s * y + cx, s * x + c * y + cy, 0.0))

rdDepictor.SetPreferCoordGen(True)
RDLogger.DisableLog("rdApp.*")  # bad SMILES are reported in the tile instead

EXAMPLE = """# SMILES  name  [(degrees)]   e.g.  CCO ethanol (90)  rotates 90 deg counterclockwise
# lines starting with # are ignored
OCc1ccc(C=O)o1         HMF
OCc1ccc(CO)o1          BHMF
O=Cc1ccc(C=O)o1        DFF
OC(=O)c1ccc(C(=O)O)o1  FDCA
Cc1ccc(C)o1            DMF

# Reaction scheme = any line with an arrow:  species separated by " + ",
# arrows as  ->  or  -[above | below]->   ( ; = extra line,  _2 subscript,  ^+ superscript )
# a structure on the arrow: start the entry with @ and a SMILES, e.g.  -[@C=O ; cat. | 100 C]->
# a species needs only its SMILES; the name after it is optional and is shown under the structure
O=Cc1ccco1 furfural + N -[MeOH | 25 C]-> OC(N)c1ccco1 hemiaminal -[-H_2O]-> N=Cc1ccco1 imine -[H_2 ; cat. | 80 C]-> NCc1ccco1 furfurylamine

# Branches: a line starting with > continues the scheme above from one of its species
# (by name or SMILES), with a vertical arrow; >v forces down, >^ up
O=Cc1ccc(CO)o1 HMF -[H_2 | Pt]-> OCc1ccc(CO)o1 BHMF -[H_2]-> OCC1CCC(CO)O1 BHMTHF
> HMF -[O_2 | Au]-> O=Cc1ccc(C=O)o1 DFF -[O_2]-> OC(=O)c1ccc(C(=O)O)o1 FDCA
>^ HMF -[H_2O | H^+]-> CC(=O)CCC(=O)O levulinic acid
"""


# ---------------------------------------------------------------- chemistry
_ROT = re.compile(r"^(.*?)\s*\(\s*([-+]?\d+(?:\.\d+)?)\s*(?:deg)?\s*\)\s*$", re.I)
# "-[above | below]->", or a bare "->" with spaces around it (so that a dative
# bond inside a SMILES, [NH3]->[Fe], is not taken for an arrow)
_ARROW = re.compile(r"\s*-\[(.*?)\]->\s*|(?:^|\s+)->(?:\s+|$)")


def parse_entry(text, idx=0):
    """'SMILES  name  (degrees)' -> (name, smiles, angle). Name and the
    trailing (degrees), counterclockwise rotation, are optional."""
    parts = text.strip().split(None, 1)
    smi = parts[0]
    rest = parts[1].strip() if len(parts) > 1 else ""
    angle = 0.0
    mt = _ROT.match(rest)
    if mt:
        rest, angle = mt.group(1).strip(), float(mt.group(2))
    return (rest or "mol%d" % idx), smi, angle


def _clean_lines(text):
    return [ln.strip() for ln in text.splitlines()
            if ln.strip() and not ln.strip().startswith("#")]


def parse(text):
    """Molecule lines only: list of (name, smiles, angle)."""
    out = []
    for line in _clean_lines(text):
        if not _ARROW.search(line):
            out.append(parse_entry(line, len(out)))
    return out


def parse_scheme(line):
    """One reaction-scheme line -> list of nodes:
    {"type": "sp", "name", "smi", "angle"} | {"type": "plus"} |
    {"type": "arrow", "above": [lines], "below": [lines]}"""
    pieces = _ARROW.split(line.strip())  # seg, label, seg, label, ..., seg
    segs, labels = pieces[0::2], pieces[1::2]
    nodes = []
    for k, seg in enumerate(segs):
        first = True
        for sp in re.split(r"\s+\+\s+", seg.strip()):
            if not sp.strip():
                continue
            if not first:
                nodes.append({"type": "plus"})
            first = False
            name, smi, angle = parse_entry(sp, 0)
            nodes.append({"type": "sp", "name": "" if name == "mol0" else name,
                          "smi": smi, "angle": angle})
        if k < len(labels):
            nodes.append(_arrow_node(labels[k]))
    return nodes


def _arrow_node(lab):
    above, _, below = (lab or "").partition("|")
    return {"type": "arrow",
            "above": [t.strip() for t in above.split(";") if t.strip()],
            "below": [t.strip() for t in below.split(";") if t.strip()]}


def parse_branch(line):
    """'> ref -[...]-> product ...' -> {"dir", "ref", "arrow", "nodes"}.
    ref names (or gives the SMILES of) a species earlier in the scheme; the
    first arrow is drawn vertically from it. '>v' forces down, '>^' up."""
    body = line[1:]
    direction = "auto"
    if body[:1] in ("^", "v") and body[1:2].isspace():
        direction = "up" if body[0] == "^" else "down"
        body = body[1:]
    m = _ARROW.search(body)
    ref = body[:m.start()].strip() if m else ""
    if not m or not ref:
        raise ValueError("branch line must be  > species -[...]-> product ...\n" + line)
    nodes = parse_scheme(body[m.end():])
    if not nodes or nodes[0]["type"] != "sp":
        raise ValueError("branch from '%s' needs a product after its first arrow" % ref)
    return {"dir": direction, "ref": ref, "arrow": _arrow_node(m.group(1)), "nodes": nodes}


def parse_document(text):
    """Editor text -> ordered items: ("mol", name, smi, angle),
    ("scheme", nodes, branches) or ("error", message)."""
    items, n = [], 0
    for line in _clean_lines(text):
        if line.startswith(">"):  # a branch of the scheme just above
            if not items or items[-1][0] != "scheme":
                items.append(("error", "a branch line (>) must follow a scheme line:\n" + line))
                continue
            try:
                items[-1][2].append(parse_branch(line))
            except ValueError as e:
                items[-1][2].append({"error": str(e)})
        elif _ARROW.search(line):
            items.append(("scheme", parse_scheme(line), []))
        else:
            items.append(("mol",) + parse_entry(line, n))
            n += 1
    return items


def find_species(segs, ref):
    """(segment, node index) of the species a branch starts from: matched by
    name, then case-insensitively, then by SMILES; the latest one wins."""
    cands = [(s, i, n) for s, seg in enumerate(segs)
             for i, n in enumerate(seg) if n["type"] == "sp"][::-1]
    for same in (lambda a: a == ref, lambda a: a.lower() == ref.lower()):
        for s, i, n in cands:
            if n["name"] and same(n["name"]):
                return s, i
    m = Chem.MolFromSmiles(ref.split()[0])
    if m is not None:
        can = Chem.MolToSmiles(m)
        for s, i, n in cands:
            m2 = Chem.MolFromSmiles(n["smi"])
            if m2 is not None and Chem.MolToSmiles(m2) == can:
                return s, i
    return None


def line_keys(text):
    """{canvas key: (line number, name, smiles, angle)} of the molecule lines,
    keyed as the canvas keys them (a repeated name gets #2, #3 ...)."""
    out, seen, n, nscheme, last = {}, {}, 0, 0, None
    for k, raw in enumerate(text.splitlines()):
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        is_mol = False
        if line.startswith(">"):  # a branch: part of the scheme above, else an error
            if last == "scheme":
                continue
            name = "error"
        elif _ARROW.search(line):
            nscheme += 1
            name, last = "scheme_%d" % nscheme, "scheme"
        else:
            name, smi, angle = parse_entry(line, n)
            n, last, is_mol = n + 1, "mol", True
        seen[name] = seen.get(name, 0) + 1
        if is_mol:
            out[name if seen[name] == 1 else "%s#%d" % (name, seen[name])] = (k, name, smi, angle)
    return out


CANVAS_TAG = "#@canvas "


def split_canvas_state(text):
    """File text -> (editor text, canvas state or None). The canvas layout is
    kept in the .smi file as one '#@canvas {json}' comment line."""
    keep, state = [], None
    for ln in text.splitlines():
        if ln.startswith(CANVAS_TAG):
            try:
                state = json.loads(ln[len(CANVAS_TAG):])
            except ValueError:
                pass
        else:
            keep.append(ln)
    return "\n".join(keep).rstrip("\n") + "\n", state


STYLE_TAG = "#@style "


def split_style(text):
    """File text -> (text without it, the '#@style {json}' line's style or None)."""
    keep, style = [], None
    for ln in text.splitlines():
        if ln.startswith(STYLE_TAG):
            try:
                style = json.loads(ln[len(STYLE_TAG):])
            except ValueError:
                pass
        else:
            keep.append(ln)
    return "\n".join(keep) + "\n", style


def join_canvas_state(text, state, style=None):
    text = text.rstrip("\n") + "\n"
    if style and style.get("name") != "ACS 1996":
        text += STYLE_TAG + json.dumps(style, separators=(",", ":"), ensure_ascii=False) + "\n"
    if state and (state.get("pos") or state.get("arrows") or state.get("texts")):
        text += CANVAS_TAG + json.dumps(state, separators=(",", ":")) + "\n"
    return text


def make_template(core):
    core = core.strip()
    if not core or core.lower() == "auto":
        return None
    t = Chem.MolFromSmiles(core) or Chem.MolFromSmarts(core)
    if t is None:
        raise ValueError("Bad core: " + core)
    rdDepictor.Compute2DCoords(t)
    return t


def _is_linear(t):
    """True for an acyclic, unbranched, connected chain of >= 3 atoms."""
    nring = _num_rings(t)
    if nring or t.GetNumAtoms() < 3:
        return False
    if any(a.GetDegree() > 2 for a in t.GetAtoms()):
        return False
    return len(Chem.GetMolFrags(t)) == 1


def _num_rings(t):
    try:
        return t.GetRingInfo().NumRings()
    except RuntimeError:  # SMARTS-derived: ring info not computed yet
        Chem.FastFindRings(t)
        return t.GetRingInfo().NumRings()


def _has_ring(t):
    return _num_rings(t) > 0


def longest_chain(mol):
    """Atom indices of the longest heavy-atom chain of an acyclic molecule
    (ties: most carbons). None if not applicable (rings, <3 atoms, triple
    bonds or specified C=C stereo on the chain, where a plain zigzag could
    misdraw the geometry)."""
    import numpy as np
    if _has_ring(mol):
        return None
    dm = Chem.GetDistanceMatrix(mol)
    n = mol.GetNumAtoms()
    finite = np.where(dm < n, dm, 0)
    maxd = int(finite.max()) if n else 0
    if maxd < 2:
        return None
    best, best_c = None, -1
    for i, j in np.argwhere(np.triu(finite == maxd)):
        path = list(Chem.GetShortestPath(mol, int(i), int(j)))
        c = sum(1 for k in path if mol.GetAtomWithIdx(k).GetAtomicNum() == 6)
        if c > best_c:
            best, best_c = path, c
    prev_double = False
    for x, y in zip(best, best[1:]):
        bd = mol.GetBondBetweenAtoms(x, y)
        bt = bd.GetBondType()
        if bt == Chem.BondType.TRIPLE:
            return None
        is_d = bt == Chem.BondType.DOUBLE
        if is_d and (prev_double or bd.GetStereo() not in (
                Chem.BondStereo.STEREONONE, Chem.BondStereo.STEREOANY)):
            return None
        prev_double = is_d
    return best


def chain_template(mol):
    """(reference, pattern): a straight zigzag of this molecule's longest
    chain (including its terminal heteroatoms), or None."""
    path = longest_chain(mol)
    if path is None:
        return None
    rw = Chem.RWMol()
    for i in path:
        rw.AddAtom(Chem.Atom(mol.GetAtomWithIdx(i).GetAtomicNum()))
    for k in range(len(path) - 1):
        rw.AddBond(k, k + 1, Chem.BondType.SINGLE)
    ref = rw.GetMol()
    ref.UpdatePropertyCache(strict=False)
    Chem.FastFindRings(ref)
    rdDepictor.Compute2DCoords(ref)
    patt = Chem.MolFromSmarts(
        "~".join("[#%d]" % mol.GetAtomWithIdx(i).GetAtomicNum() for i in path))
    return ref, patt


def auto_template(smiles_list, hetero="up"):
    """Largest common skeleton (elements kept, bond orders ignored) of all
    valid molecules, drawn on the first molecule that contains it.
    Returns (reference_mol, pattern) or None."""
    mols = [m for m in (Chem.MolFromSmiles(x) for x in smiles_list) if m is not None]
    if len(mols) < 2:
        return None
    res = rdFMCS.FindMCS(
        mols, timeout=5,
        atomCompare=rdFMCS.AtomCompare.CompareElements,
        bondCompare=rdFMCS.BondCompare.CompareAny,
        ringMatchesRingOnly=True, completeRingsOnly=True)
    if res.numAtoms < 3:
        return None
    patt = Chem.MolFromSmarts(res.smartsString)
    ref = next((m for m in mols if m.HasSubstructMatch(patt)), None)
    if ref is None:
        return None
    ct = chain_template(ref)  # straighten the reference's own long chain
    if ct is not None:
        rdDepictor.GenerateDepictionMatching2DStructure(ref, ct[0], refPatt=ct[1])
    else:
        rdDepictor.Compute2DCoords(ref)
        if hetero != "free" and _has_ring(patt):
            orient(ref, ref.GetSubstructMatch(patt), hetero)
    return ref, patt


def drawing_ok(orig, m):
    """Does the 2D drawing still encode the SMILES' stereochemistry?
    (Catches a template forcing e.g. a Z double bond to be drawn trans.)"""
    try:
        mm = Chem.Mol(m)
        Chem.WedgeMolBonds(mm, mm.GetConformer())
        back = Chem.MolFromMolBlock(Chem.MolToMolBlock(mm))
        if back is None:
            return True
        for b in orig.GetBonds():  # unspecified C=C: ignore the geometry drawn
            if b.GetBondType() == Chem.BondType.DOUBLE and b.GetStereo() in (
                    Chem.BondStereo.STEREONONE, Chem.BondStereo.STEREOANY):
                back.GetBondWithIdx(b.GetIdx()).SetStereo(Chem.BondStereo.STEREONONE)
        return Chem.MolToSmiles(back) == Chem.MolToSmiles(orig)
    except Exception:  # noqa: BLE001
        return True


def level_ends(mol):
    """Rotate slightly so the first and last atom of the aligned chain sit at
    the same height (an even-length zigzag has its ends half a step apart)."""
    import math
    if not mol.HasProp("chain_idx") or mol.GetNumConformers() == 0:
        return
    idx = [int(x) for x in mol.GetProp("chain_idx").split(",")]
    conf = mol.GetConformer()
    p0, p1 = conf.GetAtomPosition(idx[0]), conf.GetAtomPosition(idx[-1])
    ang = math.atan2(p1.y - p0.y, p1.x - p0.x)
    if ang > math.pi / 2:
        ang -= math.pi
    elif ang < -math.pi / 2:
        ang += math.pi
    c, s = math.cos(-ang), math.sin(-ang)
    for i in range(mol.GetNumAtoms()):
        p = conf.GetAtomPosition(i)
        conf.SetAtomPosition(i, Point3D(c * p.x - s * p.y, s * p.x + c * p.y, 0.0))


def layout_fragments(mol, gap=3.0):
    """Draw a multi-component species (salts: [Na+].[Cl-]) with its parts side
    by side. RDKit's own layout puts single-atom ions almost on top of each other."""
    maps = []
    frags = Chem.GetMolFrags(mol, asMols=True, fragsMolAtomMapping=maps)
    conf = Chem.Conformer(mol.GetNumAtoms())
    conf.Set3D(False)
    x = 0.0
    for fm, idxs in zip(frags, maps):
        rdDepictor.Compute2DCoords(fm)
        fc = fm.GetConformer()
        pts = [fc.GetAtomPosition(i) for i in range(fm.GetNumAtoms())]
        x0 = min(p.x for p in pts)
        yc = (min(p.y for p in pts) + max(p.y for p in pts)) / 2.0
        for local, glob in enumerate(idxs):
            conf.SetAtomPosition(glob, Point3D(pts[local].x - x0 + x, pts[local].y - yc, 0.0))
        x += (max(p.x for p in pts) - x0) + gap
    mol.RemoveAllConformers()
    mol.AddConformer(conf, assignId=True)


def build(smi, template, hetero):
    """template: None | "chain" | (ref, patt) | core Mol (typed by the user)."""
    m = Chem.MolFromSmiles(smi)
    if m is None:
        raise ValueError("Invalid SMILES")
    if all(a.GetAtomicNum() == 1 for a in m.GetAtoms()):
        # RDKit's drawer hides hydrogens, so H2, H+ ... would come out blank
        raise ValueError("H2 / H+ cannot be drawn\n(add as text in Inkscape)")
    if len(Chem.GetMolFrags(m)) > 1:  # salts etc.: lay the parts out side by side
        layout_fragments(m)
        return m
    orig = Chem.Mol(m)
    aligned, chain = False, None
    if isinstance(template, str):  # "chain": this molecule's own longest chain
        ct = chain_template(m)
        if ct is not None and m.HasSubstructMatch(ct[1]):
            rdDepictor.GenerateDepictionMatching2DStructure(m, ct[0], refPatt=ct[1])
            aligned, chain = True, m.GetSubstructMatch(ct[1])
        else:
            rdDepictor.Compute2DCoords(m)
    elif isinstance(template, tuple):  # common skeleton of the whole set
        ref, patt = template
        if m.HasSubstructMatch(patt):
            rdDepictor.GenerateDepictionMatching2DStructure(m, ref, refPatt=patt)
            aligned = True
            if _is_linear(patt):
                chain = m.GetSubstructMatch(patt)
        else:
            rdDepictor.Compute2DCoords(m)
    elif template is not None and m.HasSubstructMatch(template):  # typed core
        rdDepictor.GenerateDepictionMatching2DStructure(m, template)
        aligned = True
        if _has_ring(template):
            if hetero != "free":  # up/down rule only makes sense for rings
                orient(m, m.GetSubstructMatch(template), hetero)
        elif _is_linear(template):
            chain = m.GetSubstructMatch(template)
    else:
        rdDepictor.Compute2DCoords(m)
    if chain:
        m.SetProp("chain_idx", ",".join(str(i) for i in chain))
    if aligned and not drawing_ok(orig, m):
        m = Chem.Mol(orig)  # alignment would misdraw E/Z: fall back, and say so
        rdDepictor.Compute2DCoords(m)
        m.SetBoolProp("unaligned", True)
    return m


def flip_coords(mol, horizontal=False, vertical=False):
    """Mirror the 2D drawing. Wedges are recomputed from the chiral tags at
    draw time, so the molecule itself (its stereochemistry) is unchanged."""
    if not (horizontal or vertical) or mol.GetNumConformers() == 0:
        return
    conf = mol.GetConformer()
    for i in range(mol.GetNumAtoms()):
        p = conf.GetAtomPosition(i)
        conf.SetAtomPosition(i, Point3D(-p.x if horizontal else p.x,
                                        -p.y if vertical else p.y, 0.0))


def rotate_coords(mol, degrees):
    """Rotate the 2D drawing counterclockwise. Atom labels stay upright
    because they are drawn at render time, not rotated with the structure."""
    import math
    if not degrees or mol.GetNumConformers() == 0:
        return
    t = math.radians(degrees)
    c, s = math.cos(t), math.sin(t)
    conf = mol.GetConformer()
    for i in range(mol.GetNumAtoms()):
        p = conf.GetAtomPosition(i)
        conf.SetAtomPosition(i, Point3D(c * p.x - s * p.y, s * p.x + c * p.y, 0.0))


def stereo_badge(mol):
    """None if the molecule has no possible stereo elements, else
    (text, is_warning, tooltip). Only a warning, never blocks drawing."""
    try:
        infos = Chem.FindPotentialStereo(mol)
    except Exception:  # noqa: BLE001
        return None
    kinds = {Chem.StereoType.Atom_Tetrahedral: "stereocentres",
             Chem.StereoType.Bond_Double: "double bonds"}
    tot, dfn = {}, {}
    for si in infos:
        k = kinds.get(si.type)
        if k is None:
            continue
        tot[k] = tot.get(k, 0) + 1
        if si.specified == Chem.StereoSpecified.Specified:
            dfn[k] = dfn.get(k, 0) + 1
    n, d = sum(tot.values()), sum(dfn.values())
    if n == 0:
        return None
    detail = "; ".join("%s: %d of %d defined" % (k, dfn.get(k, 0), v)
                       for k, v in tot.items())
    tip = detail
    if d < n:
        tip += ("\nUndefined stereo is drawn without wedges. That is fine for a "
                "racemate or an unspecified isomer; otherwise use an isomeric "
                "SMILES (e.g. from PubChem).")
    return "stereo: %d of %d defined" % (d, n), d < n, tip


def annotate_cip(mol):
    """Write R/S and E/Z labels into the drawing (as atom/bond notes)."""
    rdCIPLabeler.AssignCIPLabels(mol)
    for a in mol.GetAtoms():
        if a.HasProp("_CIPCode"):
            a.SetProp("atomNote", a.GetProp("_CIPCode"))
    for b in mol.GetBonds():
        if b.HasProp("_CIPCode"):
            b.SetProp("bondNote", b.GetProp("_CIPCode"))


PUBCHEM = ("https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/%s"
           "/property/IsomericSMILES/JSON")


def pubchem_smiles(name, timeout=10):
    """Isomeric SMILES for a compound name or CAS number via PubChem PUG REST."""
    url = PUBCHEM % urllib.parse.quote(name, safe="")
    req = urllib.request.Request(url, headers={"User-Agent": "ChemRD"})
    try:
        with urllib.request.urlopen(req, timeout=timeout) as r:
            data = json.load(r)
    except urllib.error.HTTPError as e:
        raise ValueError("not found on PubChem" if e.code == 404 else "HTTP %d" % e.code)
    except urllib.error.URLError as e:
        raise ValueError("no connection (%s)" % e.reason)
    props = data["PropertyTable"]["Properties"][0]
    # PubChem renamed the field (IsomericSMILES -> SMILES); accept either
    for key in ("SMILES", "IsomericSMILES"):
        if props.get(key):
            return props[key]
    for k, v in props.items():
        if k.endswith("SMILES") and not k.startswith(("Connectivity", "Canonical")):
            return v
    raise ValueError("no SMILES in the response")


class LookupThread(QThread):
    """Runs the PubChem requests off the GUI thread."""
    got = Signal(list, list)  # [(name, smiles)], [error strings]

    def __init__(self, names):
        super().__init__()
        self.names = names

    def run(self):
        ok, bad = [], []
        for n in self.names:
            try:
                ok.append((n, pubchem_smiles(n)))
            except Exception as e:  # noqa: BLE001
                bad.append("%s: %s" % (n, e))
        self.got.emit(ok, bad)


NAME_SOURCES = [("PubChem, then NIST", ("PubChem", "NIST")), ("PubChem", ("PubChem",)),
                ("NIST", ("NIST",))]


class NameThread(QThread):
    """Names -> SMILES off the GUI thread, from the sources in order."""
    got = Signal(list, list)  # [(name, smiles, source)], [(name, error)]

    def __init__(self, names, sources):
        super().__init__()
        self.names, self.sources = names, sources

    def run(self):
        ok, bad = [], []
        for n in self.names:
            errs = []
            for src in self.sources:
                try:
                    ok.append((n, (pubchem_smiles if src == "PubChem" else nist_smiles)(n), src))
                    break
                except Exception as e:  # noqa: BLE001
                    errs.append("%s: %s" % (src, e))
            else:
                bad.append((n, "; ".join(errs)))
        self.got.emit(ok, bad)


# ---------------------------------------------------------------- properties
E_MASS = 0.000548579909  # electron mass (Da)
PUG = "https://pubchem.ncbi.nlm.nih.gov/rest/pug"
PUG_VIEW = "https://pubchem.ncbi.nlm.nih.gov/rest/pug_view/data/compound/%d/JSON?heading=%s"


def _num(v, nd=4):
    """A float with up to nd decimals, trailing zeros dropped."""
    if isinstance(v, bool):
        return "yes" if v else "no"
    if isinstance(v, int):
        return str(v)
    if isinstance(v, float):
        if v != v:
            return "n/a"
        if v and (abs(v) < 10 ** -nd or abs(v) >= 1e7):
            return "%.3e" % v
        return ("%.*f" % (nd, v)).rstrip("0").rstrip(".") or "0"
    return str(v)


def chem_copy(mol):
    """A copy for computing properties, ring information included (a drawn
    molecule may not have it); same atom order."""
    m = Chem.Mol(mol)
    m.RemoveAllConformers()
    try:
        Chem.SanitizeMol(m)
    except Exception:  # noqa: BLE001
        m.UpdatePropertyCache(strict=False)
        Chem.FastFindRings(m)
    return m


def _atom_counts(mol, atoms=None):
    """{element: n} of some atoms (default all) with their hydrogens;
    isotope-labelled atoms as e.g. '13C', '2H'."""
    c = {}
    for i in (range(mol.GetNumAtoms()) if atoms is None else atoms):
        a = mol.GetAtomWithIdx(i)
        s = a.GetSymbol() if not a.GetIsotope() else "%d%s" % (a.GetIsotope(), a.GetSymbol())
        c[s] = c.get(s, 0) + 1
        h = a.GetTotalNumHs()
        if h:
            c["H"] = c.get("H", 0) + h
    return c


def _add(c, d, sign=1):
    """c + sign * d, or None if an element would go negative."""
    out = dict(c)
    for s, n in d.items():
        out[s] = out.get(s, 0) + sign * n
        if out[s] < 0:
            return None
        if out[s] == 0:
            del out[s]
    return out


def _bare(s):
    return re.sub(r"^\d+", "", s)


def hill(c):
    """[(element, n)] in Hill order: C, H, then alphabetical (no C: all alphabetical)."""
    keys = sorted(c, key=lambda s: (_bare(s), s))
    if any(_bare(s) == "C" for s in c):
        first = [s for s in keys if _bare(s) == "C"] + [s for s in keys if _bare(s) == "H"]
        keys = first + [s for s in keys if s not in first]
    return [(s, c[s]) for s in keys if c[s]]


def formula_text(c, charge=0, radical=False, rich=False):
    """'C9H9O4+' (rich=True: 'C_9H_9O_4^+', the canvas text markup)."""
    out = ""
    for s, n in hill(c):
        iso = re.match(r"(\d+)(\D+)$", s)
        if iso:  # 13C -> [13C] (rich: ^{13}C)
            s = ("^{%s}%s" % iso.groups()) if rich else "[%s]" % s
        out += s + (("_%d" % n if rich else str(n)) if n > 1 else "")
    ch = ""
    if charge:
        ch += ("%d" % abs(charge) if abs(charge) > 1 else "") + ("+" if charge > 0 else "−")
    if radical:
        ch += "•"
    if ch:
        out += ("^{%s}" % ch) if rich else ch
    return out


_ISO = {}


def isotopes(sym):
    """[(mass, fraction)] of the natural isotopes of an element; a labelled
    '13C' is the one isotope."""
    if sym not in _ISO:
        pt = Chem.GetPeriodicTable()
        lab = re.match(r"(\d+)(\D+)$", sym)
        if lab:
            out = [(pt.GetMassForIsotope(lab.group(2), int(lab.group(1))), 1.0)]
        else:
            base = int(round(pt.GetMostCommonIsotopeMass(sym)))
            out = [(pt.GetMassForIsotope(sym, n), pt.GetAbundanceForIsotope(sym, n) / 100.0)
                   for n in range(max(1, base - 12), base + 14)]
            out = [(m, a) for m, a in out if a > 0] or [(pt.GetMostCommonIsotopeMass(sym), 1.0)]
            tot = sum(a for _, a in out)
            out = [(m, a / tot) for m, a in out]
        _ISO[sym] = out
    return _ISO[sym]


def mono_mass(c):
    """Monoisotopic mass: the most abundant isotope of each element (as RDKit's ExactMolWt)."""
    return sum(n * max(isotopes(s), key=lambda t: t[1])[0] for s, n in c.items())


def ion_mz(c, charge):
    z = abs(charge) or 1
    return (mono_mass(c) - charge * E_MASS) / z


def isotope_pattern(c, charge=1, merge=0.01, cutoff=0.05):
    """[(m/z, % of the highest)] of the ion with formula c: every isotope
    combination, peaks closer than `merge` Da added up, above `cutoff` %."""
    peaks = {0.0: 1.0}
    for s, n in c.items():
        iso = isotopes(s)
        for _ in range(n):
            new = {}
            for m, p in peaks.items():
                for im, ip in iso:
                    k = round(m + im, 5)
                    new[k] = new.get(k, 0.0) + p * ip
            top = max(new.values())
            peaks = {m: p for m, p in new.items() if p > top * 1e-7}
    groups = []
    for m in sorted(peaks):
        if groups and m - groups[-1][-1][0] < merge:
            groups[-1].append((m, peaks[m]))
        else:
            groups.append([(m, peaks[m])])
    z = abs(charge) or 1
    out = []
    for g in groups:
        p = sum(q for _, q in g)
        out.append(((sum(m * q for m, q in g) / p - charge * E_MASS) / z, p))
    top = max(p for _, p in out)
    return [(m, 100.0 * p / top) for m, p in out if 100.0 * p / top >= cutoff]


# Ions for the mass panel: label (canvas markup), formula added to M, charge,
# radical, source written in the HRMS line
ION_TYPES = [
    ("M^{+•}", {}, 1, True, "EI"),
    ("[M + H]^+", {"H": 1}, 1, False, "ESI"),
    ("[M + Na]^+", {"Na": 1}, 1, False, "ESI"),
    ("[M + K]^+", {"K": 1}, 1, False, "ESI"),
    ("[M + NH_4]^+", {"N": 1, "H": 4}, 1, False, "ESI"),
    ("[M − H]^{−}", {"H": -1}, -1, False, "ESI"),
    ("[M + Cl]^{−}", {"Cl": 1}, -1, False, "ESI"),
    ("[M + HCOO]^{−}", {"C": 1, "H": 1, "O": 2}, -1, False, "ESI"),
]


def plain(markup):
    """Canvas markup -> plain text: 'C_9H_8O_4^+' -> 'C9H8O4+'."""
    return "".join(s for s, _ in rich_segments(markup))


def mol_ions(mol):
    """[(label, ion formula, charge, radical, source)] for a molecule; a
    charged molecule (a salt cation, a zwitterion counts as neutral) is its own ion."""
    q = Chem.GetFormalCharge(mol)
    c = _atom_counts(mol)
    if q:
        sign = "+" if q > 0 else "−"
        return [("M^{%s}" % ((str(abs(q)) if abs(q) > 1 else "") + sign), c, q, False, "ESI")]
    out = []
    for lab, d, z, rad, src in ION_TYPES:
        ion = _add(c, d)
        if ion is not None:
            out.append((lab, ion, z, rad, src))
    return out


def hrms_line(label, ion, charge, radical, source):
    """'HRMS (ESI) m/z: [M + H]^+ calcd for C_9H_9O_4^+ 181.0495' (canvas markup)."""
    return "HRMS (%s) m/z: %s calcd for %s %.4f" % (
        source, label, formula_text(ion, charge, radical, rich=True), ion_mz(ion, charge))


def elemental_line(c):
    """'Anal. calcd for C_9H_8O_4: C, 60.00; H, 4.48' (C, H, N, S, as journals ask)."""
    pt = Chem.GetPeriodicTable()
    tot = sum(n * pt.GetAtomicWeight(_bare(s)) for s, n in c.items())
    parts = ["%s, %.2f" % (s, 100.0 * c[s] * pt.GetAtomicWeight(s) / tot)
             for s in ("C", "H", "N", "S") if c.get(s)]
    return "Anal. calcd for %s: %s" % (formula_text(c, rich=True), "; ".join(parts))


def _stereo(mol):
    centres = Chem.FindMolChiralCenters(mol, includeUnassigned=True, useLegacyImplementation=False)
    dbl = sum(1 for b in mol.GetBonds() if b.GetStereo() != Chem.BondStereo.STEREONONE)
    return len(centres), sum(1 for _, t in centres if t == "?"), dbl


def rdkit_properties(mol):
    """[(group, name, value, paste text)] computed by RDKit. paste: the text
    put on the canvas (markup), None to use 'name: value'."""
    from rdkit.Chem import Crippen, Descriptors, Lipinski, QED, rdMolDescriptors as rd
    from rdkit.Chem.inchi import MolToInchi, MolToInchiKey
    mol = chem_copy(mol)
    c = _atom_counts(mol)
    q = Chem.GetFormalCharge(mol)
    out = []

    def add(group, name, value, paste=None):
        out.append((group, name, value if isinstance(value, str) else _num(value), paste))

    form = formula_text(c, q)
    add("Identity", "Formula", form, formula_text(c, q, rich=True))
    add("Identity", "SMILES", Chem.MolToSmiles(mol))
    add("Identity", "InChI", MolToInchi(mol) or "n/a")
    add("Identity", "InChIKey", MolToInchiKey(mol) or "n/a")
    mw = Descriptors.MolWt(mol)
    add("Mass", "Molecular weight (g/mol)", "%.2f" % mw, "MW %.2f" % mw)
    add("Mass", "Monoisotopic mass", "%.4f" % mono_mass(c), "exact mass %.4f" % mono_mass(c))
    add("Mass", "Nominal mass", str(int(round(sum(
        n * round(max(isotopes(s), key=lambda t: t[1])[0]) for s, n in c.items())))))
    add("Mass", "Elemental analysis", elemental_line(c).split(": ", 1)[1], elemental_line(c))
    pt = Chem.GetPeriodicTable()
    tot = sum(n * pt.GetAtomicWeight(_bare(s)) for s, n in c.items())
    for s, n in hill(c):
        add("Composition (mass %)", _bare(s) if s == _bare(s) else s,
            "%.2f" % (100.0 * n * pt.GetAtomicWeight(_bare(s)) / tot))
    logp, mr = Crippen.MolLogP(mol), Crippen.MolMR(mol)
    tpsa = rd.CalcTPSA(mol)
    hbd, hba = rd.CalcNumHBD(mol), rd.CalcNumHBA(mol)
    rot = rd.CalcNumRotatableBonds(mol)
    viol = sum((mw > 500, logp > 5, Lipinski.NHOHCount(mol) > 5, Lipinski.NOCount(mol) > 10))
    add("Drug-likeness", "cLogP (Crippen)", "%.2f" % logp, "cLogP %.2f" % logp)
    add("Drug-likeness", "Molar refractivity", "%.2f" % mr)
    add("Drug-likeness", "TPSA (Å²)", "%.2f" % tpsa, "TPSA %.1f Å^2" % tpsa)
    add("Drug-likeness", "H-bond donors", hbd)
    add("Drug-likeness", "H-bond acceptors", hba)
    add("Drug-likeness", "Rotatable bonds", rot)
    add("Drug-likeness", "Lipinski violations", viol)
    add("Drug-likeness", "Veber (rot. bonds ≤ 10, TPSA ≤ 140)", rot <= 10 and tpsa <= 140)
    add("Drug-likeness", "Fraction sp3 C", "%.2f" % rd.CalcFractionCSP3(mol))
    try:
        add("Drug-likeness", "QED", "%.3f" % QED.qed(mol))
    except Exception:  # noqa: BLE001
        pass
    nc, nu, nd = _stereo(mol)
    ring_info = mol.GetRingInfo()
    dbe = None
    if all(_bare(s) in ("C", "H", "N", "O", "S", "P", "F", "Cl", "Br", "I", "Si", "B") for s in c):
        x = sum(n for s, n in c.items() if _bare(s) in ("H", "F", "Cl", "Br", "I"))
        nn = sum(n for s, n in c.items() if _bare(s) in ("N", "P", "B"))
        cc = sum(n for s, n in c.items() if _bare(s) in ("C", "Si"))
        dbe = cc - x / 2.0 + nn / 2.0 + 1
    add("Structure", "Heavy atoms", mol.GetNumHeavyAtoms())
    add("Structure", "Atoms (with H)", sum(c.values()))
    add("Structure", "Heteroatoms", rd.CalcNumHeteroatoms(mol))
    add("Structure", "Rings", ring_info.NumRings())
    add("Structure", "Aromatic rings", rd.CalcNumAromaticRings(mol))
    if dbe is not None:
        add("Structure", "Double bond equivalents", dbe)
    add("Structure", "Stereocentres (undefined)", "%d (%d)" % (nc, nu))
    add("Structure", "Stereo double bonds", nd)
    add("Structure", "Formal charge", q)
    add("Structure", "Radical electrons", Descriptors.NumRadicalElectrons(mol))
    try:
        desc = Descriptors.CalcMolDescriptors(mol)
    except Exception:  # noqa: BLE001
        desc = {}
    for k in sorted(desc, key=str.lower):
        add("All RDKit descriptors (%d)" % len(desc), k, desc[k])
    return out


# ---- PubChem: properties, experimental data, safety, mass spectra
PUBCHEM_PROPS = [
    ("Title", "Name"), ("IUPACName", "IUPAC name"), ("MolecularFormula", "Formula"),
    ("MolecularWeight", "Molecular weight"), ("ExactMass", "Exact mass"),
    ("MonoisotopicMass", "Monoisotopic mass"), ("XLogP", "XLogP3"), ("TPSA", "TPSA (Å²)"),
    ("Complexity", "Complexity"), ("Charge", "Charge"), ("HBondDonorCount", "H-bond donors"),
    ("HBondAcceptorCount", "H-bond acceptors"), ("RotatableBondCount", "Rotatable bonds"),
    ("HeavyAtomCount", "Heavy atoms"), ("AtomStereoCount", "Stereocentres"),
    ("DefinedAtomStereoCount", "Defined stereocentres"),
    ("UndefinedAtomStereoCount", "Undefined stereocentres"),
    ("BondStereoCount", "Stereo bonds"), ("CovalentUnitCount", "Covalent units"),
    ("Volume3D", "Volume (3D conformer)"), ("InChIKey", "InChIKey"),
]
_PUBCHEM_CACHE = {}
# how an experimental value is written below a structure ({} = the value)
EXP_PASTE = {"Melting Point": "m.p. {}", "Boiling Point": "b.p. {}", "Density": "d {}",
             "Flash Point": "flash point {}", "Refractive Index": "n_D {}", "LogP": "log P {}",
             "Dissociation Constants": "pK_a {}", "Solubility": "solubility {}",
             "Optical Rotation": "[α]_D {}", "Vapor Pressure": "vapour pressure {}"}


def _get_json(url, data=None, timeout=20):
    req = urllib.request.Request(url, data=data, headers={"User-Agent": "ChemRD"})
    try:
        with urllib.request.urlopen(req, timeout=timeout) as r:
            return json.load(r)
    except urllib.error.HTTPError as e:
        if e.code == 404:
            return None
        raise ValueError("PubChem: HTTP %d" % e.code)
    except urllib.error.URLError as e:
        raise ValueError("no connection to PubChem (%s)" % e.reason)


def pubchem_cid(mol):
    """PubChem CID of a molecule (by InChIKey, then by SMILES), or None."""
    from rdkit.Chem.inchi import MolToInchiKey
    key = MolToInchiKey(mol)
    d = _get_json("%s/compound/inchikey/%s/cids/JSON" % (PUG, key)) if key else None
    if not d:
        d = _get_json("%s/compound/smiles/cids/JSON" % PUG,
                      urllib.parse.urlencode({"smiles": Chem.MolToSmiles(mol)}).encode())
    cids = ((d or {}).get("IdentifierList") or {}).get("CID") or []
    return cids[0] if cids and cids[0] else None


def _markup_string(v):
    """Text of a PUG View value."""
    if "StringWithMarkup" in v:
        return "; ".join(s.get("String", "").strip() for s in v["StringWithMarkup"]).strip()
    if "Number" in v:
        return " ".join(_num(x) for x in v["Number"]) + (" " + v["Unit"] if v.get("Unit") else "")
    return ""


def _sections(sec):
    yield sec
    for s in sec.get("Section", []):
        yield from _sections(s)


def _pug_view(cid, heading):
    d = _get_json(PUG_VIEW % (cid, urllib.parse.quote_plus(heading)))
    return {"Section": (d or {}).get("Record", {}).get("Section", [])}


def pubchem_record(mol):
    """Everything PubChem has for a molecule that fits the properties panel:
    {"cid", "rows": [(group, name, value, paste, all values)]}. Network."""
    smi = Chem.MolToSmiles(mol)
    if smi in _PUBCHEM_CACHE:
        return _PUBCHEM_CACHE[smi]
    cid = pubchem_cid(mol)
    if cid is None:
        raise ValueError("not in PubChem")
    rows = [("PubChem", "CID", str(cid), "PubChem CID %d" % cid, [])]
    d = _get_json("%s/compound/cid/%d/property/%s/JSON"
                  % (PUG, cid, ",".join(k for k, _ in PUBCHEM_PROPS)))
    props = ((d or {}).get("PropertyTable", {}).get("Properties") or [{}])[0]
    for k, name in PUBCHEM_PROPS:
        if props.get(k) not in (None, ""):
            v = str(props[k])
            paste = v if k in ("Title", "IUPACName") else None
            rows.append(("PubChem", name, v, paste, []))
    syn = _get_json("%s/compound/cid/%d/synonyms/JSON" % (PUG, cid))
    names = ((syn or {}).get("InformationList", {}).get("Information") or [{}])[0].get("Synonym", [])
    cas = [s for s in names if re.fullmatch(r"\d{2,7}-\d\d-\d", s)]
    if cas:
        rows.append(("PubChem", "CAS number", cas[0], "CAS %s" % cas[0], cas))
    if names:
        rows.append(("PubChem", "Synonyms", "; ".join(names[:6]), None, names[:40]))
    for heading, group in (("Experimental Properties", "Experimental (PubChem)"),
                           ("GHS Classification", "Safety (PubChem, GHS)")):
        for sec in _sections(_pug_view(cid, heading)):
            info = sec.get("Information", [])
            if not info or sec.get("TOCHeading") in ("Collision Cross Section",):
                continue
            if heading == "GHS Classification":  # one value per field, first report
                seen = {}
                for i in info:
                    n = i.get("Name") or "Note"
                    if n == "Pictogram(s)":
                        v = ", ".join(m.get("Extra", "") for s in i["Value"].get("StringWithMarkup", [])
                                      for m in s.get("Markup", []) if m.get("Extra"))
                    elif n == "GHS Hazard Statements":
                        v = "; ".join(s.get("String", "").split(":")[0].split(" (")[0]
                                      for s in i["Value"].get("StringWithMarkup", []))
                    else:
                        v = _markup_string(i["Value"])
                    if v and n not in seen and n not in ("Note", "ECHA C&L Notifications Summary"):
                        seen[n] = v
                for n, v in seen.items():
                    rows.append((group, n, v, None, []))
                continue
            vals = []
            for i in info:
                v = _markup_string(i.get("Value", {}))
                if v and v not in vals:
                    vals.append(v)
            if vals:
                head = sec.get("TOCHeading", "?")
                rows.append((group, head, vals[0], EXP_PASTE.get(head), vals))
    rec = {"cid": cid, "rows": rows}
    _PUBCHEM_CACHE[smi] = rec
    return rec


def _peaks(text_list):
    """['195.0 1', '120.0 0.81'] -> [(mz, % of highest)]."""
    pk = []
    for t in text_list:
        p = t.split()
        try:
            pk.append((float(p[0]), float(p[1]) if len(p) > 1 else None))
        except (ValueError, IndexError):
            continue
    if not pk:
        return []
    if any(i is None for _, i in pk):  # NIST style: top, 2nd, 3rd peak without heights
        return [(m, 100.0 - 25.0 * k) for k, (m, _) in enumerate(pk)]
    top = max(i for _, i in pk) or 1.0
    return [(m, 100.0 * i / top) for m, i in pk]


def pubchem_spectra(mol):
    """Experimental MS peak lists PubChem holds for a molecule (its five
    highest peaks each): [{"title", "kind", "precursor", "peaks", "info"}]. Network."""
    cid = (_PUBCHEM_CACHE.get(Chem.MolToSmiles(mol)) or {}).get("cid") or pubchem_cid(mol)
    if cid is None:
        raise ValueError("not in PubChem")
    out = []
    for sec in _sections(_pug_view(cid, "Mass Spectrometry")):
        info = sec.get("Information", [])
        if not info:
            continue
        recs, cur, ref = [], {}, None
        for i in info:
            n = i.get("Name") or ""
            if cur and (n in cur or i.get("ReferenceNumber") != ref):
                recs.append(cur)
                cur = {}
            ref = i.get("ReferenceNumber")
            v = i.get("Value", {})
            if "StringWithMarkup" in v and n in ("Top 5 Peaks", "m/z Top Peak", "m/z 2nd Highest",
                                                  "m/z 3rd Highest"):
                cur[n] = [s.get("String", "") for s in v["StringWithMarkup"]]
            else:
                cur[n] = _markup_string(v)
        if cur:
            recs.append(cur)
        for r in recs:
            peaks = _peaks(r.get("Top 5 Peaks") or (r.get("m/z Top Peak", []) + r.get(
                "m/z 2nd Highest", []) + r.get("m/z 3rd Highest", [])))
            if not peaks:
                continue
            itype = r.get("Instrument Type") or r.get("Ionization") or ""
            mode = (r.get("Ionization Mode") or "").lower()
            prec = r.get("Precursor Adduct") or r.get("Precursor Type") or ""
            up = itype.upper()
            ci = up.startswith(("CI", "GC-CI", "APCI", "ESI", "LC-"))
            ei = not ci and (sec.get("TOCHeading") == "GC-MS" or up.startswith(("EI", "GC-EI")))
            if not prec:
                prec = "M+•" if ei else ("[M-H]-" if mode.startswith("neg") else "[M+H]+")
            ce = r.get("Collision Energy", "")
            ident = r.get("Spectra ID") or r.get("Accession ID") or r.get("NIST Number") or ""
            title = "%s %s %s%s%s" % (sec.get("TOCHeading", "MS"), itype, prec,
                                      (", " + ce) if ce else "", (" #" + ident) if ident else "")
            out.append({"title": " ".join(title.split()),
                        "kind": "EI" if ei else ("CI" if up.startswith(("CI", "GC-CI")) else "ESI"),
                        "precursor": prec, "peaks": peaks,
                        "info": "; ".join("%s: %s" % (k, v) for k, v in r.items()
                                          if isinstance(v, str) and v and k not in ("SPLASH",)),
                        "id": ident})
    if not out:
        raise ValueError("PubChem has no mass spectra for this compound")
    return out


# ---- NIST Chemistry WebBook: thermochemistry, phase change, ion energetics, IR spectra
# The WebBook has no API: its pages and JCAMP-DX files are read as they are.
# Its data are (c) the U.S. Secretary of Commerce: fetched on request, never bundled.
NIST = "https://webbook.nist.gov/cgi/cbook.cgi"
NIST_SECTIONS = [  # (Mask, group in the properties panel), in this order
    ("1", "NIST: gas phase thermochemistry"),
    ("2", "NIST: condensed phase thermochemistry"),
    ("4", "NIST: phase change"),
    ("10", "NIST: Henry's law"),
    ("20", "NIST: ion energetics"),
]
NIST_GAP = 0.5  # s between requests: the WebBook limits how fast it may be asked
_NIST_CACHE, _NIST_IR = {}, {}
_nist_last = [0.0]


def _nist_get(params, timeout=25):
    """Text of a WebBook page or file (params: dict). Requests are spaced
    NIST_GAP apart; a rate-limit answer becomes an error."""
    import time
    wait = _nist_last[0] + NIST_GAP - time.time()
    if wait > 0:
        time.sleep(wait)
    url = NIST + "?" + urllib.parse.urlencode(params)
    req = urllib.request.Request(url, headers={"User-Agent": "ChemRD"})
    try:
        with urllib.request.urlopen(req, timeout=timeout) as r:
            t = r.read().decode("utf-8", "replace")
    except urllib.error.HTTPError as e:
        if e.code == 404:
            return ""
        if e.code in (429, 503):
            raise ValueError("the NIST WebBook asks to slow down: try again in a minute")
        raise ValueError("NIST: HTTP %d" % e.code)
    except urllib.error.URLError as e:
        raise ValueError("no connection to the NIST WebBook (%s)" % e.reason)
    finally:
        _nist_last[0] = time.time()
    if "rate limit exceeded" in t[:3000].lower():
        raise ValueError("the NIST WebBook asks to slow down: try again in a minute")
    return t


def _strip_tags(h):
    import html
    h = re.sub(r"\s*<su[bp]>(.*?)</su[bp]>", r"\1", h, flags=re.S)  # 'cm<sup>-1</sup>' -> 'cm-1'
    return " ".join(html.unescape(re.sub(r"<[^>]+>", " ", h)).split())


def _nist_tables(page):
    """The <table class="data"> of a WebBook page: [(label, rows)], each row
    [(cell text in canvas markup, is a header cell)]."""
    import html.parser

    class P(html.parser.HTMLParser):
        def __init__(self):
            super().__init__(convert_charrefs=True)
            self.tables, self.t, self.row, self.cell, self.depth = [], None, None, None, 0

        def handle_starttag(self, tag, attrs):
            a = dict(attrs)
            if tag == "table":
                if self.t is not None:
                    self.depth += 1
                elif "data" in (a.get("class") or "").split():
                    self.t = (a.get("aria-label") or "", [])
            elif self.t is None:
                return
            elif tag == "tr":
                self.row = []
            elif tag in ("td", "th") and self.row is not None:
                self.cell = [[], tag == "th"]
            elif self.cell is not None and tag in ("sub", "sup"):
                self.cell[0].append("_{" if tag == "sub" else "^{")
            elif self.cell is not None and tag == "br":
                self.cell[0].append(" ")

        def handle_endtag(self, tag):
            if self.t is None:
                return
            if tag == "table":
                if self.depth:
                    self.depth -= 1
                else:
                    self.tables.append(self.t)
                    self.t = None
            elif self.cell is not None and tag in ("sub", "sup"):
                self.cell[0].append("}")
            elif tag in ("td", "th") and self.cell is not None and self.row is not None:
                self.row.append((" ".join("".join(self.cell[0]).split()), self.cell[1]))
                self.cell = None
            elif tag == "tr" and self.row is not None:
                if self.row:
                    self.t[1].append(self.row)
                self.row = None

        def handle_data(self, d):
            if self.cell is not None:
                self.cell[0].append(escape_markup(d))

    p = P()
    p.feed(page)
    return p.tables


def _nist_num(v):
    """'-234. ± 2.' -> '-234 ± 2' (NIST marks significant zeros with a dot)."""
    return re.sub(r"(\d)\.(?!\d)", r"\1", v)


def _unit_split(h):
    """'C_{p,gas} (J/mol*K)' -> ('C_{p,gas}', 'J/mol*K')."""
    m = re.match(r"^(.*?)\s*\(([^()]*(?:\([^()]*\)[^()]*)*)\)$", h)
    return (m.group(1), m.group(2)) if m else (h, "")


def _celsius(value, units):
    """' (78.4 °C)' for a value in K, else ''."""
    m = re.match(r"^\s*(-?\d+(?:\.\d*)?)", value)
    if units != "K" or not m:
        return ""
    return " (%s °C)" % _num(round(float(m.group(1)) - 273.15, 1), 1)


def _nist_rows(group, tables):
    """Property rows [(group, name, value, paste, all values)] from the data
    tables of one WebBook section."""
    out, order = {}, []

    def add(name, shown, paste, detail, prefer=False):
        if name not in out:
            out[name] = [shown, paste, []]
            order.append(name)
        elif prefer:
            out[name][0], out[name][1] = shown, paste
        if detail and detail not in out[name][2]:
            out[name][2].append(detail)

    for label, rows in tables:
        rows = [r for r in rows if r]
        if not rows:
            continue
        if all(r[0][1] and not any(h for _, h in r[1:]) for r in rows):
            # transposed (Shomate equation): one column per temperature range
            d = {r[0][0]: [c for c, _ in r[1:]] for r in rows}
            ranges = d.pop("Temperature (K)", [])
            refs = d.pop("Reference", [])
            d.pop("Comment", None)
            for j, rng in enumerate(ranges):
                v = ", ".join("%s = %s" % (k, vals[j]) for k, vals in d.items() if j < len(vals))
                name = "%s, %s K" % (plain(label), _nist_num(plain(rng)))
                add(name, plain(v), None, plain(v) + (" (%s)" % plain(refs[j]) if j < len(refs) else ""))
            continue
        head = [c for c, _ in rows[0]] if all(h for _, h in rows[0]) else []
        body = [[c for c, _ in r] for r in rows if not all(h for _, h in r)]
        if head[:2] == ["Quantity", "Value"]:  # one value per row
            col = {h: k for k, h in enumerate(head)}
            for r in body:
                get = lambda h: r[col[h]] if h in col and col[h] < len(r) else ""
                q, v, u = get("Quantity"), _nist_num(get("Value")), get("Units")
                if not q or not v:
                    continue
                vu = ("%s %s" % (v, u)).strip()
                src = "; ".join(plain(x) for x in (get("Method"), get("Reference")) if x and x != "N/A")
                add(plain(q), plain(vu) + _celsius(plain(v), u), "%s = %s" % (q, vu),
                    plain(vu) + (" (%s)" % src if src else ""))
            continue
        if not head:
            continue
        name0, unit0 = _unit_split(head[0])
        others = [(k, _unit_split(h)) for k, h in enumerate(head) if k
                  and h not in ("Reference", "Comment", "Method")]
        kref = head.index("Reference") if "Reference" in head else None
        tcol = next((k for k, (n, _) in others if n.startswith("Temperature")), None)
        ref = ""
        for r in body:
            if not r or not r[0]:
                continue
            if kref is not None and kref < len(r) and len(r) == len(head):
                ref = plain(r[kref])
            main = ("%s %s" % (_nist_num(r[0]), unit0)).strip()
            parts = [main] + ["%s = %s %s" % ("T" if n.startswith("Temperature") else n,
                                              _nist_num(r[k]), u)
                              for k, (n, u) in others if k < len(r) and r[k] not in ("", "N/A")]
            shown = plain(", ".join(p.strip() for p in parts))
            at298 = tcol is not None and tcol < len(r) and re.match(r"^29[89](\.\d*)?$", r[tcol].strip())
            title = plain(label) if label and label != "One dimensional data" else plain(name0)
            add(title, shown, "%s = %s" % (name0, main)
                if unit0 and not name0.startswith("Temperature") else None,
                shown + (" (%s)" % ref if ref else ""), prefer=bool(at298))
    return [(group, n, out[n][0], out[n][1], out[n][2][:40]) for n in order]


def _nist_find(mol):
    """(WebBook ID, the compound's page, [other IDs the search found]) of a
    molecule, by InChI, then by the CAS number PubChem gave (if fetched);
    or (None, None, [])."""
    import html
    from rdkit.Chem.inchi import MolToInchi
    inchi = MolToInchi(mol)
    tries = [{"InChI": inchi, "Units": "SI"}]
    rec = _PUBCHEM_CACHE.get(Chem.MolToSmiles(mol))
    cas = next((v for g, n, v, _, _ in (rec or {}).get("rows", []) if n == "CAS number"), None)
    if cas:
        tries.append({"ID": "C" + cas.replace("-", ""), "Units": "SI"})
    for params in tries:
        page = _nist_get(params)
        if not page or "No Matching Species Found" in page or "Name Not Found" in page:
            continue
        m = (re.search(r"\?ID=([A-Z][0-9A-Z]+)&amp;Units=SI&amp;Mask=", page)
             or re.search(r"\?ID=([A-Z][0-9A-Z]+)", page))
        if "<title>Search Results" not in page:
            return (m.group(1), page, []) if m else (None, None, [])
        # several entries match (stereoisomers, racemate, labelled forms): the
        # one with exactly this InChI, else the first
        ids = re.findall(r'<li><a href="/cgi/cbook\.cgi\?ID=([A-Z][0-9A-Z]+)&amp;Units=SI">', page)
        first = None
        for cid in ids[:5]:
            p = _nist_get({"ID": cid, "Units": "SI"})
            first = first or (cid, p)
            if inchi and re.search(re.escape(inchi) + r"(?![\w/,()+-])", html.unescape(p)):
                return cid, p, [i for i in ids if i != cid]
        if first:
            return first + ([i for i in ids if i != first[0]],)
    return None, None, []


def nist_record(mol):
    """The WebBook's thermochemistry, phase change, Henry's law and ion
    energetics data and its list of IR spectra for a molecule:
    {"id", "name", "url", "rows", "ir": [{"index", "label", "source"}]}. Network."""
    smi = Chem.MolToSmiles(mol)
    if smi in _NIST_CACHE:
        return _NIST_CACHE[smi]
    nid, page, others = _nist_find(mol)
    if nid is None:
        raise ValueError("not in the NIST WebBook")
    m = (re.search(r'<h1 id="Top">(.*?)</h1>', page, re.S)
         or re.search(r"<title>(.*?)</title>", page, re.S))
    name = _strip_tags(m.group(1)) if m else nid
    url = "%s?ID=%s&Units=SI" % (NIST, nid)
    rows = [("NIST", "Name", name, escape_markup(name), []), ("NIST", "WebBook ID", nid, None, []),
            ("NIST", "WebBook page", url, None, [])]
    m = re.search(r"CAS Registry Number:</strong>\s*([\d-]+)", page)
    if m:
        rows.append(("NIST", "CAS number", m.group(1), "CAS %s" % m.group(1), []))
    have = set(re.findall(r"Mask=(\w+)#", page))
    for mask, group in NIST_SECTIONS:
        if mask in have:
            rows += _nist_rows(group, _nist_tables(_nist_get({"ID": nid, "Units": "SI", "Mask": mask})))
    ir = nist_ir_list(_nist_get({"ID": nid, "Units": "SI", "Mask": "80"}), nid) if "80" in have else []
    if not ir:  # the WebBook often files the spectra under another entry of the same
        # compound: one the search also found, or a stereoisomer (racemate, no stereo)
        m = re.search(r"<strong>Stereoisomers:</strong>(.*?)</ul>", page, re.S)
        stereo = re.findall(r'\?ID=([A-Z][0-9A-Z]+)&amp;Units=SI">(.*?)</a>', m.group(1) if m else "")
        seen = {nid}
        for sid in [i for i in others] + [i for i, _ in stereo]:
            if sid in seen or len(seen) > 6:
                continue
            seen.add(sid)
            p = _nist_get({"ID": sid, "Units": "SI"})
            if "Mask=80#" not in p:
                continue
            m = (re.search(r'<h1 id="Top">(.*?)</h1>', p, re.S) or re.search(r"<title>(.*?)</title>", p, re.S))
            for e in nist_ir_list(_nist_get({"ID": sid, "Units": "SI", "Mask": "80"}), sid):
                e["label"] = "%s: %s" % (_strip_tags(m.group(1)) if m else sid, e["label"])
                ir.append(e)
    rec = {"id": nid, "name": name, "url": url, "rows": rows, "ir": ir}
    _NIST_CACHE[smi] = rec
    return rec


def nist_ir_list(page, nid=""):
    """IR spectra listed on the WebBook IR page of compound nid:
    [{"id", "index", "label", "source", "set"}], full-range gas spectra first,
    high-resolution sets last."""
    out, source = [], ""
    for m in re.finditer(r"Data compiled by:</strong>(.*?)</p>|<li>(.*?)</li>", page, re.S):
        if m.group(1) is not None:
            source = _strip_tags(m.group(1))
            continue
        li = m.group(2)
        links = re.findall(r'href="[^"]*Type=IR-SPEC&amp;Index=(\d+)[^"]*"[^>]*>(.*?)</a>', li, re.S)
        if not links:
            continue
        if len(links) == 1 and not li.split("<a", 1)[0].strip():
            out.append({"id": nid, "index": int(links[0][0]), "label": _strip_tags(links[0][1]),
                        "source": source, "set": False})
        else:  # one setup, several resolutions
            desc = _strip_tags(li.split("<br", 1)[0].split("<a", 1)[0])
            for k, res in links:
                out.append({"id": nid, "index": int(k),
                            "label": "%s; %s cm-1 resolution" % (desc, _strip_tags(res)),
                            "source": source, "set": True})
    if not out:  # a single spectrum is shown on the page itself, not listed
        m = re.search(r"<h3>(.*?)</h3>", page.split('id="IR-Spec"', 1)[-1], re.S)
        for k in sorted(set(re.findall(r"JCAMP=[A-Z0-9]+&amp;Index=(\d+)&amp;Type=IR", page)), key=int):
            out.append({"id": nid, "index": int(k), "label": _strip_tags(m.group(1)) if m else "spectrum",
                        "source": source, "set": False})
    out.sort(key=lambda s: (s["set"], not s["label"].lower().startswith("gas"), s["index"]))
    return out


def parse_jcamp(text):
    """A JCAMP-DX IR spectrum (AFFN (X++(Y..Y)) or (XY..XY) data) ->
    {"x": cm-1, "y": % transmittance, "head": {labels}}."""
    head, xs, ys, form = {}, [], [], None
    for line in text.splitlines():
        if line.startswith("##"):
            k, _, v = line[2:].partition("=")
            k = k.strip().upper()
            if k == "END":
                break
            if k in ("XYDATA", "XYPOINTS", "PEAK TABLE"):
                form = v.strip().upper()
            else:
                form = None
                head[k] = v.strip()
            continue
        if form is None or line.startswith("$$"):
            continue
        if re.search(r"[@A-DF-Za-df-z%]", line):  # SQZ/DIF/DUP characters
            raise ValueError("this spectrum is stored compressed, which is not supported")
        nums = [float(t) for t in re.findall(r"[+-]?(?:\d+\.?\d*|\.\d+)(?:[Ee][+-]?\d+)?", line)]
        xs.append(nums)
    if not xs:
        raise ValueError(head.get("TITLE") or "no spectrum")
    f = lambda k, d: float(head[k]) if head.get(k, "").strip() else d
    xf, yf = f("XFACTOR", 1.0), f("YFACTOR", 1.0)
    x, y = [], []
    if "X++" in (form or ""):
        npts = f("NPOINTS", 0)
        dx = f("DELTAX", (f("LASTX", 0) - f("FIRSTX", 0)) / max(npts - 1, 1))
        for nums in xs:
            if len(nums) < 2:
                continue
            x0 = nums[0] * xf
            for j, v in enumerate(nums[1:]):
                x.append(x0 + j * dx)
                y.append(v * yf)
    else:
        for nums in xs:
            for j in range(0, len(nums) - 1, 2):
                x.append(nums[j] * xf)
                y.append(nums[j + 1] * yf)
    xu, yu = head.get("XUNITS", "").upper(), head.get("YUNITS", "").upper()
    if xu.startswith("MICRO"):
        x = [1e4 / v if v else 0.0 for v in x]
    if yu.startswith("ABSORB"):
        y = [100.0 * 10 ** -max(min(v, 6.0), -1.0) for v in y]
    elif max(y) <= 1.5:
        y = [100.0 * v for v in y]
    pts = sorted(zip(x, y))
    return {"x": [p[0] for p in pts], "y": [p[1] for p in pts], "head": head}


def nist_ir(nid, index):
    """IR spectrum number index of a WebBook compound (parse_jcamp). Network."""
    key = (nid, index)
    if key not in _NIST_IR:
        _NIST_IR[key] = parse_jcamp(_nist_get({"JCAMP": nid, "Index": index, "Type": "IR"}))
    return _NIST_IR[key]


def nist_smiles(name):
    """SMILES of a compound name (or CAS number), from the structure (InChI)
    the NIST WebBook gives for it. Network."""
    import html
    page = _nist_get({"Name": name, "Units": "SI"})
    if not page or "<title>Name Not Found" in page:
        raise ValueError("not in the NIST WebBook")
    if "<title>Search Results" in page:  # several: the first
        m = re.search(r'<li><a href="/cgi/cbook\.cgi\?ID=([A-Z][0-9A-Z]+)&amp;Units=SI">', page)
        if not m:
            raise ValueError("not in the NIST WebBook")
        page = _nist_get({"ID": m.group(1), "Units": "SI"})
    m = re.search(r'<span class="inchi-text">\s*(InChI=[^<\s]+)', page)
    mol = Chem.MolFromInchi(html.unescape(m.group(1))) if m else None
    if mol is None:
        raise ValueError("the NIST WebBook has no structure for it")
    return Chem.MolToSmiles(mol)


def nist_ms(mol):
    """The WebBook's EI mass spectra of a molecule (full peak lists), in the
    form of pubchem_spectra. Network."""
    rec = _NIST_CACHE.get(Chem.MolToSmiles(mol))
    if rec:
        nid, others = rec["id"], []
        page = _nist_get({"ID": nid, "Units": "SI"})
    else:
        nid, page, others = _nist_find(mol)
        if nid is None:
            raise ValueError("not in the NIST WebBook")
    m = re.search(r"<strong>Stereoisomers:</strong>(.*?)</ul>", page or "", re.S)
    cands = [(nid, page)] + [(i, None) for i in others + re.findall(
        r'\?ID=([A-Z][0-9A-Z]+)&amp;Units=SI">', m.group(1) if m else "")]
    out, seen = [], set()
    for cid, p in cands:  # the matching entry, else the first related one with a spectrum
        if cid in seen or len(seen) > 6 or out:
            continue
        seen.add(cid)
        p = p or _nist_get({"ID": cid, "Units": "SI"})
        if "Mask=200#" not in p:
            continue
        ms = _nist_get({"ID": cid, "Units": "SI", "Mask": "200"})
        for k in sorted(set(re.findall(r"JCAMP=[A-Z0-9]+&amp;Index=(\d+)&amp;Type=Mass", ms)), key=int)[:3]:
            sp = parse_jcamp(_nist_get({"JCAMP": cid, "Index": k, "Type": "Mass"}))
            top = max(sp["y"]) if sp["y"] else 0
            if not top:
                continue
            hd = sp["head"]
            no = hd.get("$NIST MASS SPEC NO", "")
            name = hd.get("TITLE", cid)
            out.append({"title": "NIST EI%s, %s" % ((" #" + no) if no else "", name),
                        "kind": "EI", "precursor": "M+•", "src": "NIST",
                        "peaks": [(x, 100.0 * y / top) for x, y in zip(sp["x"], sp["y"]) if y > 0],
                        "info": "; ".join("%s: %s" % (lab, hd[key]) for key, lab in (
                            ("ORIGIN", "Origin"), ("OWNER", "Owner"), ("$NIST MASS SPEC NO", "NIST MS number"),
                            ("CAS REGISTRY NO", "CAS")) if hd.get(key)) + "; data © U.S. Secretary of Commerce",
                        "id": no or cid})
    if not out:
        raise ValueError("the NIST WebBook has no mass spectrum of this compound")
    return out


def ir_peaks(x, y, n=12):
    """The strongest bands of a %T spectrum: [(cm-1, 's'|'m'|'w')], high to low."""
    if len(x) < 5:
        return []
    a = [-math.log10(max(v, 0.01) / 100.0) if v < 100 else 0.0 for v in y]
    step = max((x[-1] - x[0]) / (len(x) - 1), 1e-6)
    w, far = max(1, int(12 / step)), max(2, int(60 / step))
    top = max(a) or 1.0
    found = []
    for i in range(len(a)):
        lo, hi = max(0, i - w), min(len(a), i + w + 1)
        if a[i] <= 0 or a[i] < max(a[lo:hi]) or (found and i - found[-1] <= w):
            continue
        base = min(a[max(0, i - far):min(len(a), i + far + 1)])
        if a[i] - base >= 0.06 * top and a[i] >= 0.05 * top:
            found.append(i)
    best = sorted(found, key=lambda i: -a[i])[:n]
    tag = lambda v: "s" if v >= 0.6 * top else ("m" if v >= 0.3 * top else "w")
    return [(round(x[i]), tag(a[i])) for i in sorted(best, key=lambda i: -x[i])]


def ir_state(head):
    """'gas', 'liquid', 'solution', 'KBr' ... from a JCAMP header."""
    s = head.get("STATE", "").strip()
    w = re.split(r"[\s;(,]", s, 1)[0] if s else ""
    return w if w.isupper() and len(w) <= 4 and w not in ("GAS",) else w.lower()


# ---- fragments (in-silico, rule based; no intensities)
# neutral losses: name, formula, SMARTS of the group it comes from, radical
LOSSES = [
    ("H•", {"H": 1}, (), True),
    ("CH3•", {"C": 1, "H": 3}, ("[CH3]",), True),
    ("OH•", {"O": 1, "H": 1}, ("[OX2H]",), True),
    ("OCH3•", {"C": 1, "H": 3, "O": 1}, ("[CH3][OX2]",), True),
    ("C2H5•", {"C": 2, "H": 5}, ("[CH3][CH2]",), True),
    ("Cl•", {"Cl": 1}, ("[Cl]",), True),
    ("Br•", {"Br": 1}, ("[Br]",), True),
    ("I•", {"I": 1}, ("[I]",), True),
    ("NO2•", {"N": 1, "O": 2}, ("[N+](=O)[O-]", "N(=O)=O"), True),
    ("H2O", {"H": 2, "O": 1}, ("[OX2H]",), False),
    ("NH3", {"N": 1, "H": 3}, ("[NX3;!H0;!$(N-C=O);!$(N-S=O)]",), False),
    ("CO", {"C": 1, "O": 1}, ("c[CX3]=[OX1]", "[#6;R]=[OX1]", "[CX3H1]=[OX1]", "c[OX2H]",
                               "[CX3](=[OX1])[OX2]"), False),
    ("CO2", {"C": 1, "O": 2}, ("C(=O)[OX2]",), False),
    ("CH2O", {"C": 1, "H": 2, "O": 1}, ("[CH2][OX2H]", "[CH3][OX2]"), False),
    ("CH3OH", {"C": 1, "H": 4, "O": 1}, ("[CH3][OX2]",), False),
    ("C2H2O (ketene)", {"C": 2, "H": 2, "O": 1}, ("[CH3]C(=O)[O,N]",), False),
    ("C2H4", {"C": 2, "H": 4}, ("[CH3][CH2][O,N,C]",), False),
    ("HCN", {"H": 1, "C": 1, "N": 1}, ("[n]", "C#N"), False),
    ("HF", {"H": 1, "F": 1}, ("[F]",), False),
    ("HCl", {"H": 1, "Cl": 1}, ("[Cl]",), False),
    ("HBr", {"H": 1, "Br": 1}, ("[Br]",), False),
    ("HI", {"H": 1, "I": 1}, ("[I]",), False),
    ("SO2", {"S": 1, "O": 2}, ("S(=O)=O",), False),
    ("H2S", {"H": 2, "S": 1}, ("[SX2H]",), False),
]
_LOSS_PATS = {}


def _loss_atoms(mol, smarts):
    """Matches (atom tuples) of the first of the patterns that matches;
    [()] = no pattern needed; [] = no match."""
    if not smarts:
        return [()]
    for s in smarts:
        if s not in _LOSS_PATS:
            _LOSS_PATS[s] = Chem.MolFromSmarts(s)
        m = mol.GetSubstructMatches(_LOSS_PATS[s])
        if m:
            return list(m)
    return []


def _side(mol, start, cut):
    """Atoms reachable from start without crossing the bonds in cut (atom pairs)."""
    seen, todo = {start}, [start]
    while todo:
        a = todo.pop()
        for nb in mol.GetAtomWithIdx(a).GetNeighbors():
            j = nb.GetIdx()
            if j not in seen and (a, j) not in cut and (j, a) not in cut:
                seen.add(j)
                todo.append(j)
    return seen


def _lab(mol, i):
    return "%s%d" % (mol.GetAtomWithIdx(i).GetSymbol(), i + 1)


def _cleavage_kind(mol, centre, side):
    """What the cation at `centre` (atom keeping the charge) is called."""
    a = mol.GetAtomWithIdx(centre)
    nbs = [n for n in a.GetNeighbors() if n.GetIdx() in side]
    if a.GetSymbol() == "C" and any(
            mol.GetBondBetweenAtoms(centre, n.GetIdx()).GetBondTypeAsDouble() == 2
            and n.GetSymbol() == "O" for n in nbs):
        return "acylium"
    if a.GetSymbol() in ("N", "O", "S"):
        return "%s-centred" % a.GetSymbol()
    if any(n.GetSymbol() in ("N", "O", "S") and not n.GetIsAromatic() for n in nbs):
        return "α-cleavage (onium)"
    if a.GetIsAromatic():
        return "aryl"
    if any(n.GetIsAromatic() for n in nbs):
        return "benzylic"
    if any(mol.GetBondBetweenAtoms(centre, n.GetIdx()).GetBondTypeAsDouble() == 2 for n in nbs):
        return "vinyl"
    return "alkyl"


def _piece_smiles(mol, atoms, centre, charge):
    """SMILES of a cut-off piece with the charge on the atom that lost its bond."""
    rw = Chem.RWMol(mol)
    for b in list(mol.GetBonds()):
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        if (i in atoms) != (j in atoms):
            rw.RemoveBond(i, j)
    a = rw.GetAtomWithIdx(centre)
    h = mol.GetAtomWithIdx(centre).GetTotalNumHs()
    a.SetFormalCharge(a.GetFormalCharge() + charge)
    a.SetNoImplicit(True)
    a.SetNumExplicitHs(h)
    try:
        m = rw.GetMol()
        m.UpdatePropertyCache(strict=False)
        smi = Chem.MolFragmentToSmiles(m, sorted(atoms))
        return smi if Chem.MolFromSmiles(smi) is not None else None
    except Exception:  # noqa: BLE001
        return None


def fragment_ions(mol, ion):
    """Candidate fragment ions of one ion of the molecule (from mol_ions):
    simple bond cleavages, McLafferty, retro-Diels-Alder and common neutral
    losses (one or two in a row). [{"mz", "formula", "charge", "radical",
    "how", "atoms", "smiles"}], highest m/z first. Rule-based candidates for
    assigning peaks: this does not predict which peaks appear or how strong."""
    label, c_ion, z, rad, src = ion
    mol = chem_copy(mol)
    q = Chem.GetFormalCharge(mol)
    ei = rad
    out = []

    def add(c, charge, radical, how, atoms=(), smiles=None):
        if c is None or not c:
            return
        out.append({"mz": ion_mz(c, charge), "formula": c, "charge": charge, "radical": radical,
                    "how": how, "atoms": tuple(sorted(atoms)), "smiles": smiles})

    add(c_ion, z, rad, "%s (precursor)" % plain(label))
    heavy = [a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() > 1]
    if not q:  # bond cleavages: the charge on either piece
        for b in mol.GetBonds():
            if b.IsInRing() or b.GetBondType() != Chem.BondType.SINGLE:
                continue
            i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
            if mol.GetAtomWithIdx(i).GetAtomicNum() == 1 or mol.GetAtomWithIdx(j).GetAtomicNum() == 1:
                continue
            for keep, other in ((i, j), (j, i)):
                side = _side(mol, keep, {(i, j)})
                c = _atom_counts(mol, side)
                bond = "%s–%s" % (_lab(mol, keep), _lab(mol, other))
                kind = _cleavage_kind(mol, keep, side)
                if z > 0 and (ei or label.startswith("[M + H]")):
                    add(c, 1, False, "%s cleavage, %s cation" % (bond, kind), side,
                        _piece_smiles(mol, side, keep, 1))
                    if not ei:  # charge-directed: the piece takes the proton and an H
                        add(_add(c, {"H": 2}), 1, False, "%s cleavage, piece + 2H (H transfer)" % bond, side)
                    else:
                        add(_add(c, {"H": 1}), 1, True, "%s cleavage with H transfer" % bond, side)
                elif z < 0 and label.startswith("[M − H]"):
                    add(c, -1, False, "%s cleavage, anion" % bond, side,
                        _piece_smiles(mol, side, keep, -1))
                    add(_add(c, {"H": -2}), -1, False, "%s cleavage, piece − 2H (H transfer)" % bond, side)
        if ei:
            pat = Chem.MolFromSmarts("[OX1]=[#6]-[#6;X4]-!@[#6;X4]-[#6;!H0]")
            for o, c1, ca, cb, cg in mol.GetSubstructMatches(pat):
                side = _side(mol, ca, {(ca, cb)})
                if cb in side:
                    continue
                add(_add(_atom_counts(mol, side), {"H": 1}), 1, True,
                    "McLafferty (γ-H to O, %s–%s cleavage)" % (_lab(mol, ca), _lab(mol, cb)), side)
            pat = Chem.MolFromSmarts("[#6]1=,:[#6]-[#6]-[#6]-[#6]-[#6]-1")
            for a1, a2, a3, a4, a5, a6 in mol.GetSubstructMatches(pat):
                cut = {(a3, a4), (a5, a6)}
                diene = _side(mol, a1, cut)
                if a4 in diene:
                    continue
                ene = _side(mol, a4, cut)
                add(_atom_counts(mol, diene), 1, True, "retro-Diels–Alder, diene part", diene)
                add(_atom_counts(mol, ene), 1, True, "retro-Diels–Alder, alkene part", ene)
    losses = []
    for name, f, smarts, lrad in LOSSES:
        if lrad and not ei:
            continue  # even-electron ions lose molecules, not radicals
        found = _loss_atoms(mol, smarts)
        if found:
            losses.append((name, f, lrad, found))
    seen = {formula_text(c_ion)}
    gen = [(c_ion, rad, "", set(), {})]
    for depth in range(3):  # up to three losses in a row, each new formula once
        nxt = []
        for c0, r0, how0, at0, used in gen:
            for name, f, lrad, found in losses:
                n = used.get(name, 0)
                if (lrad and (depth or not r0)) or n >= len(found):
                    continue  # one radical loss (from M+•); a group lost at most once
                c = _add(c0, f, -1)
                if not c or formula_text(c) in seen:
                    continue
                seen.add(formula_text(c))
                how, atoms = how0 + " − " + name, at0 | set(found[n])
                add(c, z, r0 != lrad, plain(label) + how, atoms)
                if ei and not depth and found[n]:  # EI: the charge may stay on the lost piece
                    add(f, 1, not lrad, "%s ion (the charge on the lost group)" % name.split()[0].rstrip("•"),
                        found[n])
                nxt.append((c, r0 != lrad, how, atoms, dict(used, **{name: n + 1})))
        gen = nxt
    best = {}
    for f in out:  # one row per ion formula (the first way found)
        k = (formula_text(f["formula"]), f["charge"], f["radical"])
        if k not in best:
            best[k] = f
        elif len(best[k]["how"]) < 120 and f["how"] not in best[k]["how"]:
            best[k] = dict(best[k], how=best[k]["how"] + "; or " + f["how"])
    return sorted(best.values(), key=lambda f: -f["mz"])


def sub_formulas(mz, c, charge, tol, limit=3):
    """Elemental formulas within the ion formula c (H up to two more) whose
    m/z is within tol of mz, best first: [(formula, error)]."""
    z = abs(charge) or 1
    target = mz * z + charge * E_MASS
    els = [(s, n, max(isotopes(s), key=lambda t: t[1])[0]) for s, n in c.items() if s != "H"]
    mh = max(isotopes("H"), key=lambda t: t[1])[0]
    nh = c.get("H", 0) + 2
    found, count = [], [0]

    def rec(k, mass, cur):
        count[0] += 1
        if count[0] > 300000 or mass > target + tol:
            return
        if k == len(els):
            h = int(round((target - mass) / mh))
            if 0 <= h <= nh and abs(mass + h * mh - target) <= tol:
                f = dict(cur)
                if h:
                    f["H"] = h
                if not f:
                    return
                cc = sum(n for s, n in f.items() if _bare(s) in ("C", "Si"))
                hal = sum(n for s, n in f.items() if _bare(s) in ("H", "F", "Cl", "Br", "I"))
                nn = sum(n for s, n in f.items() if _bare(s) in ("N", "P"))
                if cc - hal / 2.0 + nn / 2.0 + 1 >= -0.5:  # rings + double bonds
                    found.append((f, (mass + h * mh - target) / z))
            return
        s, n, m = els[k]
        for i in range(n + 1):
            if i:
                cur[s] = i
            rec(k + 1, mass + i * m, cur)
        cur.pop(s, None)

    rec(0, 0.0, {})
    found.sort(key=lambda t: abs(t[1]))
    return found[:limit]


def assign_peaks(peaks, frags, ion, nominal):
    """Each experimental peak -> its candidate fragments (and, for accurate
    masses, elemental formulas): [(mz, int, [fragment], [(formula, err)])]."""
    out = []
    for mz, inten in peaks:
        tol = 0.5 if nominal else max(0.005, mz * 10e-6)
        fr = sorted((f for f in frags if abs(f["mz"] - mz) <= tol), key=lambda f: abs(f["mz"] - mz))
        sf = [] if nominal else sub_formulas(mz, ion[1], ion[2], tol)
        out.append((mz, inten, fr, sf))
    return out


def ion_for(mol, precursor):
    """The ion (from mol_ions) an experimental spectrum's precursor text means."""
    ions = mol_ions(mol)
    p = precursor.replace(" ", "").replace("−", "-")
    table = {"M+•": "M^{+•}", "M+": "M^{+•}", "[M]+": "M^{+•}", "[M+H]+": "[M + H]^+",
             "[M+Na]+": "[M + Na]^+", "[M+K]+": "[M + K]^+", "[M+NH4]+": "[M + NH_4]^+",
             "[M-H]-": "[M − H]^{−}", "[M+Cl]-": "[M + Cl]^{−}", "[M+HCOO]-": "[M + HCOO]^{−}",
             "[M+FA-H]-": "[M + HCOO]^{−}"}
    want = table.get(p)
    if want is None:  # e.g. [M+H-H2O]+: the ion it comes from
        m = re.match(r"\[?M([+-](?:H|Na|K|NH4|Cl|HCOO))?", p)
        if m and m.group(1):
            want = table.get("[M%s]%s" % (m.group(1), "-" if p.endswith("-") else "+"))
    for i in ions:
        if i[0] == want:
            return i
    neg = p.endswith("-")
    return next((i for i in ions if (i[2] < 0) == neg and not i[3]),
                next((i for i in ions if (i[2] < 0) == neg), ions[0]))


_ORGANIC = {1, 5, 6, 7, 8, 9, 14, 15, 16, 17, 34, 35, 53}


# ---------------------------------------------------------------- journal styles
PT_PER_CM = 72.0 / 2.54
# bond: fixed bond length (pt), line: line width (pt), font: atom label size
# (pt, whole points: RDKit's fixed font size is an integer), spacing: double
# bond spacing as a fraction of the bond length. 1 pt = 1 px in the SVG.
STYLES = {
    "ACS 1996": {"bond": 14.4, "line": 0.6, "font": 10, "spacing": 0.18,
                 "source": "ACS 1996 document settings: 14.4 pt (0.508 cm) bonds, 0.6 pt lines, "
                           "10 pt labels, 18% bond spacing (RDKit's ACS 1996 preset)"},
    "Nature": {"bond": round(0.381 * PT_PER_CM, 2), "line": round(0.021 * PT_PER_CM, 2),
               "font": 6, "spacing": 0.18,
               "source": "Nature Portfolio style guide for chemical structures: fixed length "
                         "0.381 cm, line width 0.021 cm, bond spacing 18%, Arial/Helvetica 6 pt"},
    "RSC": {"bond": round(0.43 * PT_PER_CM, 2), "line": round(0.016 * PT_PER_CM, 2),
            "font": 7, "spacing": 0.20,
            "source": "RSC journal guidelines as published: bond length 0.43 cm (12.2 pt), line "
                      "0.016 cm, Arial/Helvetica 7 pt; 20% bond spacing as in ChemDraw's RSC "
                      "style sheet. Check against the journal's current template."},
    "Wiley 17 pt": {"bond": 17.0, "line": 0.75, "font": 12, "spacing": 0.18,
                    "source": "Settings given by some Wiley journals (e.g. Chinese Journal of "
                              "Chemistry, Magnetic Resonance in Chemistry): 17 pt bonds, 0.75 pt "
                              "lines, Arial 12 pt, 18% bond spacing. Other Wiley journals differ."},
}
_STYLE = dict(STYLES["ACS 1996"], name="ACS 1996")


def set_style(name, values=None):
    """Make a journal style (or 'Custom' with values) the drawing style."""
    st = dict(STYLES.get(name, STYLES["ACS 1996"]))
    st.update(values or {})
    st["name"] = name
    _STYLE.clear()
    _STYLE.update(st)
    _CROP.clear()


def style_font():
    return float(_STYLE["font"])


def style_k():
    """Size of the current style relative to ACS 1996 (bond length ratio):
    gaps, arrow lengths and arrowheads of schemes and arrows scale with it."""
    return _STYLE["bond"] / 14.4


def arrow_width():
    """Arrow line width: 1.5 x the bond line width (0.9 pt for ACS)."""
    return round(1.5 * _STYLE["line"], 3)


def _svg_once(mol):
    """Draw with the ACS 1996 preset of RDKit, re-scaled to the current
    journal style (bond length, line width, label size, bond spacing)."""
    d = rdMolDraw2D.MolDraw2DSVG(-1, -1)
    if mol.GetNumBonds() == 0:  # NH3, H2O, ions...: size as for RDKit's 1.5 bonds
        mbl = 1.5
    else:  # the median bond length (RDKit uses the mean; one long bond, e.g.
        conf = mol.GetConformer()  # a ring closed on the canvas, would shrink all)
        ls = sorted((conf.GetAtomPosition(b.GetBeginAtomIdx())
                     - conf.GetAtomPosition(b.GetEndAtomIdx())).Length() for b in mol.GetBonds())
        mbl = ls[len(ls) // 2] if len(ls) % 2 else (ls[len(ls) // 2 - 1] + ls[len(ls) // 2]) / 2
        mbl = mbl or 1.5
    o = d.drawOptions()
    rdMolDraw2D.SetACS1996Mode(o, mbl)
    f = _STYLE["bond"] / mbl
    o.fixedBondLength = f
    o.scalingFactor = f
    o.bondLineWidth = _STYLE["line"]
    o.fixedFontSize = int(round(_STYLE["font"]))
    o.multipleBondOffset = _STYLE["spacing"]
    d.DrawMolecule(mol)
    d.FinishDrawing()
    pts = []
    for i in range(mol.GetNumAtoms()):
        q = d.GetDrawCoords(i)
        pts.append((q.x, q.y))
    return d.GetDrawingText(), pts


def _bad(svg):
    return "nan" in svg or "-2147483648" in svg


def svg_text(mol, with_coords=False):
    """ACS 1996 SVG of a molecule with 2D coordinates; with_coords: also the
    atom positions in the SVG, [(x, y)] by atom index."""
    # RDKit gives bare metal ions (Fe3+, Cu2+) a radical electron: no dot for those
    for a in mol.GetAtoms():
        if a.GetNumRadicalElectrons() and a.GetAtomicNum() not in _ORGANIC:
            a.SetNumRadicalElectrons(0)
    txt, pts = _svg_once(mol)
    if _bad(txt):
        # RDKit bug: a radical on a terminal atom of a perfectly horizontal
        # bond (e.g. C[CH2]) yields NaN coordinates. A small tilt avoids it.
        for ang in (4, 8, 15, 25, 40, 60, 90):
            m2 = Chem.Mol(mol)
            rotate_coords(m2, ang)
            t2, p2 = _svg_once(m2)
            if not _bad(t2):
                txt, pts = t2, p2
                break
        else:
            raise ValueError("RDKit cannot draw this species")
    # drop RDKit's white background rectangle so SVGs are transparent
    txt = re.sub(r"<rect[^>]*fill:#FFFFFF[^>]*>\s*</rect>", "", txt, count=1)
    return (txt, pts) if with_coords else txt


_LP_ELEMENTS = {5, 6, 7, 8, 9, 15, 16, 17, 33, 34, 35, 52, 53}


def lone_pair_count(atom):
    """Non-bonding electron pairs of a main-group atom from its valence shell."""
    if atom.GetAtomicNum() not in _LP_ELEMENTS:
        return 0
    n = (Chem.GetPeriodicTable().GetNOuterElecs(atom.GetAtomicNum()) - atom.GetFormalCharge()
         - atom.GetTotalValence() - atom.GetNumRadicalElectrons())
    return max(0, n // 2)


def _angdist(a, b):
    d = abs(a - b) % (2 * math.pi)
    return min(d, 2 * math.pi - d)


def label_boxes(svg):
    """{atom index: (x0, y0, x1, y1)} of the atom labels RDKit drew (its
    label glyphs are paths of class 'atom-N')."""
    boxes = {}
    for i, d in re.findall(r"<path class='atom-(\d+)' d='([^']*)'", svg):
        v = [float(x) for x in re.findall(r"-?\d+(?:\.\d+)?", d)]
        xs, ys = v[0::2], v[1::2]
        if xs and ys:
            b = boxes.get(int(i), (1e9, 1e9, -1e9, -1e9))
            boxes[int(i)] = (min(b[0], *xs), min(b[1], *ys), max(b[2], *xs), max(b[3], *ys))
    return boxes


def lone_pair_dots(mol, pts, atoms, boxes=None):
    """Dots (x, y) for the lone pairs of the given atoms of a drawn molecule
    (pts: atom positions in the SVG, y down; boxes: label_boxes). Pairs go
    where nothing else is: away from the bonds, the H of the label (OH, NH2)
    and the charge, just outside the label."""
    out, boxes = [], boxes or {}
    for i in atoms:
        a = mol.GetAtomWithIdx(i)
        n = lone_pair_count(a)
        if not n:
            continue
        cx, cy = pts[i]
        occ = [math.atan2(pts[b.GetIdx()][1] - cy, pts[b.GetIdx()][0] - cx)
               for b in a.GetNeighbors()]
        if a.GetTotalNumHs():  # RDKit writes the H on the side away from the bonds
            vx, vy = sum(math.cos(t) for t in occ), sum(math.sin(t) for t in occ)
            if not occ:  # as RDKit: H2O, HO-, HCl but NH3, CH4
                occ.append(math.pi if a.GetAtomicNum() in (8, 9, 16, 17, 34, 35, 52, 53) else 0.0)
            elif abs(vx) >= 0.3 * math.hypot(vx, vy):
                occ.append(math.pi if vx > 1e-6 else 0.0)
            else:
                occ.append(-math.pi / 2 if vy > 0 else math.pi / 2)
        if a.GetFormalCharge():
            occ.append(-math.pi / 4)  # the charge sits top right
        box = boxes.get(i)
        chosen = []
        for _ in range(n):
            def score(t):
                taken = occ + chosen
                d = min(_angdist(t, o) for o in taken) if taken else math.pi
                return d + (0.45 if abs(math.sin(2 * t)) < 1e-6 else 0.0)  # prefer N/E/S/W
            chosen.append(max((k * math.pi / 4 for k in range(8) if k * math.pi / 4 not in chosen),
                              key=score))
        k = style_font() / 10.0
        for t in chosen:
            ux, uy = math.cos(t), math.sin(t)
            if box is None:  # a bare vertex (carbanion)
                r = 4.5 * k
            else:  # where the ray from the atom leaves the label, plus a gap
                ts = []
                if abs(ux) > 1e-6:
                    ts.append(((box[2] if ux > 0 else box[0]) - cx) / ux)
                if abs(uy) > 1e-6:
                    ts.append(((box[3] if uy > 0 else box[1]) - cy) / uy)
                r = max(0.0, min(ts)) + (2.4 if abs(ux) > 0.9 else 2.6) * k
            px, py = cx + r * ux, cy + r * uy
            for sgn in (1, -1):
                out.append((px - sgn * 1.75 * k * uy, py + sgn * 1.75 * k * ux))
    return out


def _pad_svg(svg, left, top, right, bottom):
    """Enlarge an RDKit SVG by the given margins, moving its content."""
    w, h, body = _svg_size_body(svg)
    head = re.search(r"<svg[^>]*>", svg, re.S).group(0)
    W, H = w + left + right, h + top + bottom
    new = re.sub(r"width=.[0-9.]+(px)?.", "width='%.1fpx'" % W, head, count=1)
    new = re.sub(r"height=.[0-9.]+(px)?.", "height='%.1fpx'" % H, new, count=1)
    new = re.sub(r"viewBox=.[^'\"]*.", "viewBox='0 0 %.1f %.1f'" % (W, H), new, count=1)
    return (svg[:svg.index(head)] + new
            + '<g transform="translate(%.2f,%.2f)">%s</g>\n</svg>\n' % (left, top, body))


def _carbon_label(a, conf):
    h = a.GetTotalNumHs()
    hs = ("H" + ("<sub>%d</sub>" % h if h > 1 else "")) if h else ""
    if hs and a.GetDegree() == 1:  # a terminal CH3 pointing left reads H3C
        nb = a.GetNeighbors()[0]
        if conf.GetAtomPosition(nb.GetIdx()).x > conf.GetAtomPosition(a.GetIdx()).x + 0.1:
            return hs + "C"
    return "C" + hs


def render_mol(mol, edit=None, cip=False, hpos=None):
    """A molecule with 2D coordinates -> (svg, [(x, y)] atom positions in it),
    with the canvas edits applied: "coords" (replacement 2D coordinates),
    "hs" (atoms whose H are drawn), "cl" (carbons drawn with their label),
    "lp" (atoms drawn with their lone pairs)."""
    m = Chem.Mol(mol)
    e = edit or {}
    n = m.GetNumAtoms()
    xy = e.get("coords")
    if xy and len(xy) == n and m.GetNumConformers():
        conf = m.GetConformer()
        for i, (x, y) in enumerate(xy):
            conf.SetAtomPosition(i, Point3D(x, y, 0.0))
    if cip:
        try:
            annotate_cip(m)
        except Exception:  # noqa: BLE001  an edited structure with a valence error
            pass
    hs = tuple(i for i in e.get("hs", []) if i < n)
    if hs and m.GetNumConformers():
        m.UpdatePropertyCache(strict=False)
        m = Chem.AddHs(m, onlyOnAtoms=hs, addCoords=True)
    for i in e.get("cl", []):
        if i < n and m.GetAtomWithIdx(i).GetAtomicNum() == 6 and m.GetNumConformers():
            m.GetAtomWithIdx(i).SetProp("atomLabel", _carbon_label(m.GetAtomWithIdx(i),
                                                                   m.GetConformer()))
    svg, pts = svg_text(m, True)
    lp = [i for i in e.get("lp", []) if i < n]
    dots = lone_pair_dots(m, pts, lp, label_boxes(svg)) if lp else []
    if dots:
        svg = svg.replace("</svg>", "\n".join(
            '<circle cx="%.2f" cy="%.2f" r="%.2f" fill="#000000"/>'
            % (d[0], d[1], max(0.5, 0.8 * style_font() / 10.0)) for d in dots) + "\n</svg>")
        w, h, _ = _svg_size_body(svg)
        pad = [max(0.0, 2.0 - min(d[0] for d in dots)), max(0.0, 2.0 - min(d[1] for d in dots)),
               max(0.0, max(d[0] for d in dots) + 2.0 - w), max(0.0, max(d[1] for d in dots) + 2.0 - h)]
        if any(pad):
            svg = _pad_svg(svg, *pad)
            pts = [(x + pad[0], y + pad[1]) for x, y in pts]
    if hpos is not None:  # the drawn H: (x, y, the atom it is on)
        hpos.extend((pts[k][0], pts[k][1], m.GetAtomWithIdx(k).GetNeighbors()[0].GetIdx())
                    for k in range(n, min(len(pts), m.GetNumAtoms()))
                    if m.GetAtomWithIdx(k).GetDegree())
    return svg, pts[:n]



# ---------------------------------------------------------------- structure edits
# A molecule edited on the canvas (bond orders, atoms or H removed, charges,
# bonds joined) is stored as its own small structure: kekulized, with every
# atom's H count fixed, so nothing changes behind the user's back.
STRUCT_TOOLS = ("bond", "erase", "plus", "minus", "proton")
_BONDS = {1: Chem.BondType.SINGLE, 2: Chem.BondType.DOUBLE, 3: Chem.BondType.TRIPLE}
_EN = {1: 2.20, 5: 2.04, 6: 2.55, 7: 3.04, 8: 3.44, 9: 3.98, 14: 1.90, 15: 2.19, 16: 2.58,
       17: 3.16, 34: 2.55, 35: 2.96, 53: 2.66}  # Pauling electronegativity
_MAIN = {5, 6, 7, 8, 9, 14, 15, 16, 17, 33, 34, 35, 52, 53}  # valence rules apply


def struct_of(mol):
    """Molecule -> {"atoms": [[Z, charge, H, chiral tag, radicals, isotope]],
    "bonds": [[i, j, order]]} (kekulized: orders 1, 2, 3)."""
    m = Chem.Mol(mol)
    try:
        Chem.Kekulize(m, clearAromaticFlags=True)
    except Exception:  # noqa: BLE001  already kekulized, or not kekulizable
        pass
    m.UpdatePropertyCache(strict=False)
    atoms = [[a.GetAtomicNum(), a.GetFormalCharge(), a.GetTotalNumHs(), int(a.GetChiralTag()),
              a.GetNumRadicalElectrons(), a.GetIsotope()] for a in m.GetAtoms()]
    bonds = [[b.GetBeginAtomIdx(), b.GetEndAtomIdx(),
              {Chem.BondType.DOUBLE: 2, Chem.BondType.TRIPLE: 3}.get(b.GetBondType(), 1)]
             for b in m.GetBonds()]
    return {"atoms": atoms, "bonds": bonds}


def struct_mol(st, xy=None):
    """The structure back as a molecule (with 2D coordinates xy if given),
    sanitized as far as its valences allow."""
    rw = Chem.RWMol()
    for z, q, h, chi, rad, iso in st["atoms"]:
        a = Chem.Atom(int(z))
        a.SetFormalCharge(int(q))
        a.SetNumExplicitHs(int(h))
        a.SetNoImplicit(True)
        a.SetChiralTag(Chem.ChiralType.values.get(int(chi), Chem.ChiralType.CHI_UNSPECIFIED))
        a.SetNumRadicalElectrons(int(rad))
        a.SetIsotope(int(iso))
        rw.AddAtom(a)
    for i, j, o in st["bonds"]:
        rw.AddBond(int(i), int(j), _BONDS.get(int(o), Chem.BondType.SINGLE))
    m = rw.GetMol()
    if xy is not None and len(xy) == m.GetNumAtoms():
        conf = Chem.Conformer(m.GetNumAtoms())
        for i, (x, y) in enumerate(xy):
            conf.SetAtomPosition(i, Point3D(float(x), float(y), 0.0))
        m.AddConformer(conf, assignId=True)
    m.UpdatePropertyCache(strict=False)
    try:
        Chem.SanitizeMol(m)
    except Exception:  # noqa: BLE001  a valence error: rings and aromaticity only
        try:
            Chem.SanitizeMol(m, Chem.SanitizeFlags.SANITIZE_SYMMRINGS
                             | Chem.SanitizeFlags.SANITIZE_SETCONJUGATION
                             | Chem.SanitizeFlags.SANITIZE_SETHYBRIDIZATION, catchErrors=True)
        except Exception:  # noqa: BLE001
            Chem.FastFindRings(m)
    return m


def valence_ok(atom):
    """Bonds + H + radicals match an allowed valence of the atom with its
    charge (C 4; C+ and C- 3; O 2, O- 1, O+ 3; N+ 4 ...). Other elements: yes."""
    z, q = atom.GetAtomicNum(), atom.GetFormalCharge()
    if z not in _MAIN:
        return True
    v = (atom.GetNumExplicitHs() + atom.GetNumRadicalElectrons()
         + sum(b.GetBondTypeAsDouble() for b in atom.GetBonds()))
    ze = z - q  # the isoelectronic neutral element
    if not 1 < ze < 87:
        return False
    allowed = list(Chem.GetPeriodicTable().GetValenceList(ze))
    return -1 in allowed or int(round(v)) in allowed


def bad_atoms(mol):
    return [a.GetIdx() for a in mol.GetAtoms() if not valence_ok(a)]


def _shift(m, opt, sign=1):
    for i, dq, dh in opt:
        a = m.GetAtomWithIdx(i)
        a.SetFormalCharge(a.GetFormalCharge() + sign * dq)
        a.SetNumExplicitHs(a.GetNumExplicitHs() + sign * dh)


def _choose(m, atoms, options):
    """Apply the first of the options [(atom, charge change, H change)] that
    leaves most of the given atoms with a right valence."""
    best = None
    for opt in options:
        if any(m.GetAtomWithIdx(i).GetNumExplicitHs() + dh < 0 for i, _, dh in opt):
            continue
        _shift(m, opt)
        score = sum(valence_ok(m.GetAtomWithIdx(i)) for i in atoms)
        _shift(m, opt, -1)
        if best is None or score > best[0]:
            best = (score, opt)
    if best is not None:
        _shift(m, best[1])
    m.UpdatePropertyCache(strict=False)


def _en(a):
    return _EN.get(a.GetAtomicNum(), 2.0)


def form_bond(m, i, j):
    """Add a bond i-j, or raise its order (to at most triple). The electron
    pair comes from an anion or a lone pair (donor +1, acceptor -1:
    HO- + C=O, ROH + H+ ...); if no atom can give one (a ring closure, C-C to
    C=C), each atom drops an H instead. False if it is already triple."""
    b = m.GetBondBetweenAtoms(i, j)
    if b is None:
        m.AddBond(i, j, Chem.BondType.SINGLE)
    elif b.GetBondTypeAsDouble() >= 3:
        return False
    else:
        b.SetBondType(_BONDS[int(b.GetBondTypeAsDouble()) + 1])
    m.UpdatePropertyCache(strict=False)
    ai, aj = m.GetAtomWithIdx(i), m.GetAtomWithIdx(j)

    def rank(a):  # better donors first
        return (a.GetFormalCharge() >= 0, a.GetAtomicNum() == 6 or not lone_pair_count(a), _en(a))
    donors = sorted((ai, aj), key=rank)
    opts = [[(d.GetIdx(), 1, 0), ((aj if d is ai else ai).GetIdx(), -1, 0)] for d in donors]
    opts.append([(a.GetIdx(), 0, -1) for a in (ai, aj) if a.GetNumExplicitHs()])
    _choose(m, (i, j), opts)
    return True


def break_bond(m, i, j):
    """Lower the order of bond i-j by one (a single bond goes). The pair stays
    on one atom (it -1, the other +1), the more electronegative one if that
    gives right valences (C=O -> C+ O-, C-Br -> C+ Br-); between two atoms of
    the same element each takes an H back (C=C -> CH-CH) when that fits."""
    b = m.GetBondBetweenAtoms(i, j)
    if b is None:
        return False
    if b.GetBondTypeAsDouble() <= 1.5:
        m.RemoveBond(i, j)
    else:
        b.SetBondType(_BONDS[int(b.GetBondTypeAsDouble()) - 1])
    m.UpdatePropertyCache(strict=False)
    ai, aj = m.GetAtomWithIdx(i), m.GetAtomWithIdx(j)
    keep = sorted((ai, aj), key=lambda a: -_en(a))
    opts = [[(r.GetIdx(), -1, 0), ((aj if r is ai else ai).GetIdx(), 1, 0)] for r in keep]
    neutral = [[(i, 0, 1), (j, 0, 1)]]
    same = ai.GetAtomicNum() == aj.GetAtomicNum()
    _choose(m, (i, j), neutral + opts if same else opts + neutral)
    return True


def lose_neighbour(m, i, partner, order=1):
    """Atom i loses its bond(s) to a deleted atom of element `partner`: the
    pairs go to the more electronegative side (deleting Br from C-Br leaves
    C+); between equal elements the atom takes H instead (deleting a CH3
    leaves a C-H). Call after the atom is removed."""
    a = m.GetAtomWithIdx(i)
    m.UpdatePropertyCache(strict=False)
    for _ in range(int(order)):
        en, pen = _en(a), _EN.get(partner, 2.0)
        opts = [[(i, -1, 0)], [(i, 1, 0)]] if en > pen else [[(i, 1, 0)], [(i, -1, 0)]]
        neutral = [[(i, 0, 1)]]
        _choose(m, (i,), neutral + opts if (a.GetAtomicNum() == partner or en == pen) else opts + neutral)


def combine_svgs(svgs, gap=30.0):
    """Place several RDKit SVGs side by side in one SVG (plain <g> groups)."""
    parts, x, height = [], 0.0, 0.0
    for svg in svgs:
        head = re.search(r"<svg[^>]*>", svg, re.S).group(0)
        w = float(re.search(r'width=.([0-9.]+)', head).group(1))
        h = float(re.search(r'height=.([0-9.]+)', head).group(1))
        body = svg[svg.index(">", svg.index("<svg")) + 1: svg.rindex("</svg>")]
        parts.append('<g transform="translate(%.1f,0)">%s</g>' % (x, body))
        x += w + gap
        height = max(height, h)
    width = max(x - gap, 1.0)
    return ('<?xml version="1.0" encoding="UTF-8"?>\n'
            '<svg xmlns="http://www.w3.org/2000/svg" width="%.1fpx" height="%.1fpx" '
            'viewBox="0 0 %.1f %.1f">\n%s\n</svg>\n'
            % (width, height, width, height, "\n".join(parts)))


# ---------------------------------------------------------------- schemes
def _arial_widths():
    w = {" ": 278}
    for chars, v in (("0123456789", 556), ("ABEKPSVXY", 667), ("CDHNRU", 722),
                     ("GOQ", 778), ("FTZ", 611), ("L", 556), ("I", 278), ("J", 500),
                     ("M", 833), ("W", 944), ("abdeghnopqu", 556), ("cksvxyz", 500),
                     ("ft", 278), ("ijl", 222), ("m", 833), ("r", 333), ("w", 722),
                     ("()[]-", 333), (",.;:/", 278), ("+=<>", 584), ("*", 389),
                     ("%", 889), ("&", 667)):
        for ch in chars:
            w[ch] = v
    return w


_ARIAL = _arial_widths()
_MARK = re.compile(r"_\{(.*?)\}|_(\d+|[A-Za-z])|\^\{(.*?)\}|\^(\d*[+-]|\d+|[A-Za-z])|\\([_^|\\])")


def rich_segments(text):
    """Split 'H_2O', 'NH_4^+' ... into [(text, 0 normal | 1 sub | -1 sup)].
    A backslash keeps the next _ ^ | or \\ as it is."""
    segs, pos = [], 0
    for m in _MARK.finditer(text):
        if m.start() > pos:
            segs.append((text[pos:m.start()], 0))
        if m.group(5) is not None:
            if segs and segs[-1][1] == 0:
                segs[-1] = (segs[-1][0] + m.group(5), 0)
            else:
                segs.append((m.group(5), 0))
            pos = m.end()
            continue
        if m.group(1) is not None or m.group(2) is not None:
            segs.append((m.group(1) if m.group(1) is not None else m.group(2), 1))
        else:
            segs.append((m.group(3) if m.group(3) is not None else m.group(4), -1))
        pos = m.end()
    if pos < len(text):
        segs.append((text[pos:], 0))
    return segs


# l"..." in any text is LaTeX math, typeset with matplotlib's mathtext (no TeX
# installation needed) and drawn as outlines: l"\Delta H^\circ_{298}".
_LATEX = re.compile(r'(?<![A-Za-z\\])l"((?:[^"\\]|\\.)*)"')
_TEX = {}


def latex_pieces(text):
    """[(False, markup) | (True, latex)] for one line of text."""
    out, pos = [], 0
    for m in _LATEX.finditer(text):
        if m.start() > pos:
            out.append((False, text[pos:m.start()]))
        out.append((True, m.group(1).replace('\\"', '"')))
        pos = m.end()
    if pos < len(text):
        out.append((False, text[pos:]))
    return out


def _tex_props():
    """Math font: Arial (as the rest of the text) if matplotlib can find it."""
    from matplotlib import font_manager as fm
    try:
        fm.findfont("Arial", fallback_to_default=False)
    except ValueError:
        import shutil
        import subprocess
        if shutil.which("fc-match"):
            for pat in ("Arial", "Arial:italic", "Arial:bold"):
                try:
                    path = subprocess.run(["fc-match", "-f", "%{file}", pat], capture_output=True,
                                          text=True, timeout=5).stdout.strip()
                    if path and "arial" in os.path.basename(path).lower():
                        fm.fontManager.addfont(path)
                except (OSError, subprocess.SubprocessError, RuntimeError):
                    pass
    try:
        fm.findfont("Arial", fallback_to_default=False)
        return {"mathtext.fontset": "custom", "mathtext.rm": "Arial", "mathtext.sf": "Arial",
                "mathtext.it": "Arial:italic", "mathtext.bf": "Arial:bold"}
    except ValueError:
        return {"mathtext.fontset": "dejavusans"}


def latex_path(src, size):
    """LaTeX math -> (svg path d with the baseline at y=0, width, ascent,
    descent), or None if matplotlib is missing or the LaTeX is invalid."""
    key = (src, round(size, 3))
    if key in _TEX:
        return _TEX[key]
    res = None
    try:
        import logging
        import matplotlib
        from matplotlib.textpath import TextPath
        from matplotlib.font_manager import FontProperties
        logging.getLogger("matplotlib").setLevel(logging.ERROR)
        if "rc" not in _TEX:
            _TEX["rc"] = _tex_props()
        body = src if "$" in src else "$%s$" % src
        with matplotlib.rc_context(_TEX["rc"]):
            tp = TextPath((0, 0), body, size=size, prop=FontProperties(family=["sans-serif"]))
        d, i, v, codes = [], 0, tp.vertices, tp.codes
        while i < len(v):
            c = codes[i] if codes is not None else (1 if i == 0 else 2)
            if c == 1:
                d.append("M%.2f %.2f" % (v[i][0], -v[i][1])); i += 1
            elif c == 2:
                d.append("L%.2f %.2f" % (v[i][0], -v[i][1])); i += 1
            elif c == 3:
                d.append("Q%.2f %.2f %.2f %.2f" % (v[i][0], -v[i][1], v[i + 1][0], -v[i + 1][1])); i += 2
            elif c == 4:
                d.append("C%.2f %.2f %.2f %.2f %.2f %.2f" % (
                    v[i][0], -v[i][1], v[i + 1][0], -v[i + 1][1], v[i + 2][0], -v[i + 2][1])); i += 3
            elif c == 79:
                d.append("Z"); i += 1
            else:
                i += 1
        from matplotlib.textpath import text_to_path
        with matplotlib.rc_context(_TEX["rc"]):
            w, h, dsc = text_to_path.get_text_width_height_descent(
                body, FontProperties(family=["sans-serif"], size=size), ismath=True)
        ys = [-y for y in v[:, 1]] if len(v) else [0.0]
        res = ("".join(d), float(w), float(max(-min(ys), h - dsc, 0.0)), float(max(max(ys), dsc, 0.0)))
    except Exception:  # no matplotlib, or LaTeX mathtext cannot parse
        res = None
    _TEX[key] = res
    return res


def _pieces(text, size):
    """[(is_latex, content, width)]; LaTeX that cannot be typeset stays text."""
    out = []
    for tex, t in latex_pieces(text):
        lp = latex_path(t, size) if tex else None
        if lp is None:
            t = 'l"%s"' % t if tex else t
            out.append((False, t, sum(_ARIAL.get(ch, 556) * size / 1000.0 * (1.0 if k == 0 else 0.7)
                                      for seg, k in rich_segments(t) for ch in seg)))
        else:
            out.append((True, t, lp[1]))
    return out


def text_width(text, size):
    """Approximate Arial width (no font engine needed); LaTeX at its real width."""
    return sum(w for _, _, w in _pieces(text, size))


def text_vext(text, size):
    """(ascent, descent) of one line, at least those of plain text."""
    a, d = size * 0.75, size * 0.25
    for tex, t, _ in _pieces(text, size):
        if tex:
            lp = latex_path(t, size)
            a, d = max(a, lp[2]), max(d, lp[3])
    return a, d


def _rich_text(text, x, y, size, anchor):
    from xml.sax.saxutils import escape
    parts, cur = [], 0.0
    for seg, kind in rich_segments(text):
        target = {0: 0.0, 1: size * 0.25, -1: -size * 0.55}[kind]
        attrs = ""
        if abs(target - cur) > 1e-6:
            attrs += ' dy="%.2f"' % (target - cur)
        if kind != 0:
            attrs += ' font-size="%.1f"' % (size * 0.7)
        cur = target
        parts.append("<tspan%s>%s</tspan>" % (attrs, escape(seg)))
    return ('<text x="%.1f" y="%.1f" text-anchor="%s" xml:space="preserve" '
            'font-family="Arial, Helvetica, sans-serif" font-size="%g" fill="#000000">%s</text>'
            % (x, y, anchor, size, "".join(parts)))


def text_svg(text, x, y, size=10.0):
    """Centered <text> element with sub/superscripts as shifted tspans;
    l"..." LaTeX pieces become paths placed in line with the text."""
    pieces = _pieces(text, size)
    if not any(tex for tex, _, _ in pieces):
        return _rich_text(text, x, y, size, "middle")
    cx, out = x - sum(w for _, _, w in pieces) / 2.0, []
    for tex, t, w in pieces:
        if tex:
            out.append('<path transform="translate(%.2f,%.2f)" d="%s" fill="#000000"/>'
                       % (cx, y, latex_path(t, size)[0]))
        elif t:
            out.append(_rich_text(t, cx, y, size, "start"))
        cx += w
    return '<g class="latex-line">%s</g>' % "".join(out)


# Qt's SVG renderer (SVG Tiny) ignores dy on <tspan>, so sub- and superscripts
# would sit on the baseline on screen. For the screen only, each run becomes
# its own <text> at an explicit position; exported SVG keeps the tspans.
_TEXT_EL = re.compile(r"<text ([^>]*)>((?:<tspan[^>]*>.*?</tspan>)+)</text>", re.S)
_TSPAN = re.compile(r"<tspan([^>]*)>(.*?)</tspan>", re.S)
_FM = []


def _qt_width(text, size):
    if not _FM:
        f = QFont("Arial")
        f.setPixelSize(100)
        _FM.append(QFontMetricsF(f))
    return _FM[0].horizontalAdvance(text) * size / 100.0


def _qt_text(m):
    from xml.sax.saxutils import unescape
    attrs = m.group(1)

    def num(name, a, default):
        v = re.search(r'\b%s="([-0-9.]+)"' % name, a)
        return float(v.group(1)) if v else default
    x, y, size = num("x", attrs, 0.0), num("y", attrs, 0.0), num("font-size", attrs, 10.0)
    anchor = re.search(r'text-anchor="(\w+)"', attrs)
    anchor = anchor.group(1) if anchor else "start"
    rest = re.sub(r'\s*\b(x|y|text-anchor|font-size|xml:space)="[^"]*"', "", attrs).strip()
    runs, dy = [], 0.0
    for t in _TSPAN.finditer(m.group(2)):
        dy += num("dy", t.group(1), 0.0)
        fs = num("font-size", t.group(1), size)
        runs.append((t.group(2), dy, fs, _qt_width(unescape(t.group(2)), fs)))
    total = sum(r[3] for r in runs)
    cx = x - {"middle": total / 2.0, "end": total}.get(anchor, 0.0)
    out = []
    for seg, d, fs, w in runs:
        if seg.strip():
            out.append('<text x="%.2f" y="%.2f" font-size="%.2f" xml:space="preserve" %s>%s</text>'
                       % (cx, y + d, fs, rest, seg))
        cx += w
    return "".join(out)


def qt_svg(svg):
    """SVG text -> QByteArray for QSvgRenderer/QSvgWidget, with tspans laid out.
    Qt reads a font-family list as one name, so the screen gets plain Arial."""
    svg = svg.replace('font-family="Arial, Helvetica, sans-serif"', 'font-family="Arial"')
    return QByteArray(_TEXT_EL.sub(_qt_text, svg).encode())


def _svg_size_body(svg):
    head = re.search(r"<svg[^>]*>", svg, re.S).group(0)
    w = float(re.search(r"width=.([0-9.]+)", head).group(1))
    h = float(re.search(r"height=.([0-9.]+)", head).group(1))
    body = svg[svg.index(">", svg.index("<svg")) + 1: svg.rindex("</svg>")]
    return w, h, body


def _ent_h(e, lh):  # height of one arrow-label entry: text line or structure
    return lh if isinstance(e, str) else _svg_size_body(e["svg"])[1] + 6.0


def _ent_w(e, size):
    return text_width(e, size) if isinstance(e, str) else _svg_size_body(e["svg"])[0]


def _hrow(nodes, has_names, size):
    """One horizontal row of a scheme, laid out with its arrow line at y = 0.
    Returns {"out": svg elements, "width", "top", "bottom", "boxes"}, boxes
    mapping node index -> (centre x, structure top, bottom incl. name, x0, x1)."""
    ks = style_k()  # (k counts the species below)
    gap, lh = 12.0 * ks, size * 1.25
    sp = [n for n in nodes if n["type"] == "sp"]
    sizes = [_svg_size_body(n["svg"]) for n in sp]
    arrows = [n for n in nodes if n["type"] == "arrow"]
    h_sp = max([z[1] for z in sizes] or [30.0])
    need_up = max([sum(_ent_h(e, lh) for e in n["above"]) + 5 for n in arrows] or [0.0])
    need_dn = max([sum(_ent_h(e, lh) for e in n["below"]) + 5 for n in arrows] or [0.0])
    named = has_names and any(n["name"] for n in sp)
    y_label = h_sp / 2.0 + 4 + size
    top, bottom = -max(h_sp / 2.0, need_up), max(h_sp / 2.0, need_dn)
    if named:
        bottom = max(bottom, y_label + 4)

    out, boxes, x, k = [], {}, 0.0, 0
    for i, n in enumerate(nodes):
        if n["type"] == "sp":
            w, h, body = sizes[k]
            k += 1
            lw = text_width(n["name"], size) if (named and n["name"]) else 0.0
            slot = max(w, lw)
            out.append('<g transform="translate(%.1f,%.1f)">%s</g>'
                       % (x + (slot - w) / 2.0, -h / 2.0, body))
            if lw:
                out.append(text_svg(n["name"], x + slot / 2.0, y_label, size))
            boxes[i] = (x + slot / 2.0, -h / 2.0, (y_label + 3.0) if lw else h / 2.0,
                        x, x + slot)
            x += slot
        elif n["type"] == "plus":
            x += gap
            out.append(text_svg("+", x + 3.5 * ks, size * 0.42, size * 1.2))
            x += 7.0 * ks + gap
        else:
            lines = n["above"] + n["below"]
            length = max(60.0 * ks, max([_ent_w(t, size) for t in lines] or [0.0]) + 16.0 * ks)
            x += gap
            xa, xb = x, x + length
            out.append('<line x1="%.1f" y1="0.0" x2="%.1f" y2="0.0" stroke="#000000" '
                       'stroke-width="%g"/>' % (xa, xb - 5.0 * ks, arrow_width()))
            out.append('<polygon points="%.1f,0.0 %.1f,%.1f %.1f,%.1f" fill="#000000"/>'
                       % (xb, xb - 7.0 * ks, -2.8 * ks, xb - 7.0 * ks, 2.8 * ks))
            out.extend(_labels_h((xa + xb) / 2.0, 0.0, n["above"], n["below"], size,
                                 4.0 * ks)[0])
            x = xb + gap
    return {"out": out, "width": x, "top": top, "bottom": bottom, "boxes": boxes}


def _labels_h(xm, y, above, below, size, gap=4.0):
    """Label entries (text or {"svg"} structures) stacked above and below a
    horizontal arrow at height y, centred on xm. The entry nearest the arrow
    is the last of 'above' and the first of 'below'.
    Returns (svg elements, [(x0, y0, x1, y1)] boxes)."""
    lh, out, boxes = size * 1.25, [], []
    cur = y - gap
    for e in reversed(above):
        w = _ent_w(e, size)
        if isinstance(e, str):
            out.append(text_svg(e, xm, cur, size))
            boxes.append((xm - w / 2.0, cur - size, xm + w / 2.0, cur + size * 0.3))
            cur -= lh
        else:
            _, h, body = _svg_size_body(e["svg"])
            out.append('<g transform="translate(%.1f,%.1f)">%s</g>'
                       % (xm - w / 2.0, cur + 3.0 - h, body))
            boxes.append((xm - w / 2.0, cur + 3.0 - h, xm + w / 2.0, cur + 3.0))
            cur -= h + 6.0
    cur = y + gap
    for e in below:
        w = _ent_w(e, size)
        if isinstance(e, str):
            out.append(text_svg(e, xm, cur + size * 0.85, size))
            boxes.append((xm - w / 2.0, cur, xm + w / 2.0, cur + lh))
            cur += lh
        else:
            _, h, body = _svg_size_body(e["svg"])
            out.append('<g transform="translate(%.1f,%.1f)">%s</g>'
                       % (xm - w / 2.0, cur + 3.0, body))
            boxes.append((xm - w / 2.0, cur + 3.0, xm + w / 2.0, cur + 3.0 + h))
            cur += h + 6.0
    return out, boxes


def _labels_v(x, ym, right, left, size, gap=6.0):
    """Label entries beside a vertical arrow at x, centred on height ym:
    'right' entries to its right, 'left' entries to its left."""
    lh, out, boxes = size * 1.25, [], []
    for ents, side in ((right, 1), (left, -1)):
        cur = ym - sum(_ent_h(e, lh) for e in ents) / 2.0
        for e in ents:
            w = _ent_w(e, size)
            xc = x + side * (gap + w / 2.0)
            if isinstance(e, str):
                out.append(text_svg(e, xc, cur + size * 0.85, size))
                boxes.append((xc - w / 2.0, cur, xc + w / 2.0, cur + lh))
                cur += lh
            else:
                _, h, body = _svg_size_body(e["svg"])
                out.append('<g transform="translate(%.1f,%.1f)">%s</g>'
                           % (xc - w / 2.0, cur + 3.0, body))
                boxes.append((xc - w / 2.0, cur + 3.0, xc + w / 2.0, cur + 3.0 + h))
                cur += h + 6.0
    return out, boxes


def _lead_box(nodes, row):
    """Box around the species before a row's first arrow (the branch product)."""
    bx = []
    for i, n in enumerate(nodes):
        if n["type"] == "arrow":
            break
        if n["type"] == "sp":
            bx.append(row["boxes"][i])
    x0, x1 = min(b[3] for b in bx), max(b[4] for b in bx)
    return ((x0 + x1) / 2.0, min(b[1] for b in bx), max(b[2] for b in bx), x0, x1)


def _varrow(x, y1, y2, right, left, size):
    """Vertical arrow from y1 to y2; label entries stacked beside its middle,
    the 'above' part on the right and the 'below' part on the left."""
    sgn, k = (1 if y2 > y1 else -1), style_k()
    out = ['<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" stroke="#000000" '
           'stroke-width="%g"/>' % (x, y1, x, y2 - 5.0 * k * sgn, arrow_width()),
           '<polygon points="%.1f,%.1f %.1f,%.1f %.1f,%.1f" fill="#000000"/>'
           % (x, y2, x - 2.8 * k, y2 - 7.0 * k * sgn, x + 2.8 * k, y2 - 7.0 * k * sgn)]
    return out + _labels_v(x, (y1 + y2) / 2.0, right, left, size, 6.0 * k)[0]


def _overlap(a, b, margin=14.0):
    return a[0] < b[1] + margin and b[0] < a[1] + margin


def compose_scheme(nodes, show_names=True, size=10.0, branches=()):
    """nodes (species with an "svg" key, plus signs, arrows) -> one SVG.
    Structures are centred on the arrow line; conditions are real <text>.

    branches: [{"parent": (segment, node index), "dir": auto|down|up,
    "arrow": arrow node, "nodes": row nodes}], segment 0 being the main row
    and segment i the i-th branch. Each branch is a row of its own, joined to
    its parent species by a vertical arrow; rows are packed below (or above)
    the main row wherever the branch and its arrow fit."""
    segs = [nodes] + [b["nodes"] for b in branches]
    has_names = show_names and any(n["name"] for s in segs for n in s if n["type"] == "sp")
    rows = [_hrow(s, has_names, size) for s in segs]
    lh = size * 1.25
    row_of, xoff = [0], [0.0]
    occ = {0: [(0.0, rows[0]["width"])]}  # row -> occupied x intervals
    gocc = {}  # gap g (between rows g and g+1) -> x intervals taken by vertical arrows
    links = []
    for i, b in enumerate(branches, 1):
        ps, pi = b["parent"]
        if ps >= i:
            raise ValueError("a branch can only start from an earlier species")
        rp, pbox = row_of[ps], rows[ps]["boxes"][pi]
        xp = xoff[ps] + pbox[0]
        lead = _lead_box(segs[i], rows[i])
        x0 = xp - lead[0]
        span = (x0, x0 + rows[i]["width"])
        rw = max([_ent_w(e, size) for e in b["arrow"]["above"]] or [-6.0]) + 10.0
        lw = max([_ent_w(e, size) for e in b["arrow"]["below"]] or [-6.0]) + 10.0
        col = (xp - lw, xp + rw)
        placed = None
        for d in ({"auto": ("down", "up")}.get(b["dir"], (b["dir"],))):
            step = 1 if d == "down" else -1
            r = rp + step
            while True:  # walk away from the parent until the branch fits
                g = min(r, r - step)
                if any(_overlap(col, iv) for iv in occ.get(r, []) + gocc.get(g, [])):
                    break  # the arrow itself would run into something
                if not any(_overlap(span, iv) for iv in occ.get(r, [])):
                    placed = r
                    break
                r += step
            if placed is not None:
                break
        if placed is None:
            pn = segs[ps][pi]
            raise ValueError("no room for a branch from '%s' (one goes down and one up "
                             "at most; use >v or >^ to choose)" % (pn["name"] or pn["smi"]))
        row_of.append(placed)
        xoff.append(x0)
        occ.setdefault(placed, []).append(span)
        lo, hi = min(rp, placed), max(rp, placed)
        for rr in range(lo + 1, hi):
            occ.setdefault(rr, []).append(col)
        for g in range(lo, hi):
            gocc.setdefault(g, []).append(col)
        hh = max(sum(_ent_h(e, lh) for e in b["arrow"][k]) for k in ("above", "below"))
        links.append((i, ps, pi, rp, placed, xp, lead, col,
                      max(30.0 * style_k(), hh + 12.0 * style_k()), b["arrow"]))

    # vertical positions: each row's arrow line, rows stacked with gaps that
    # are tall enough for the vertical arrows (and their labels) crossing them
    rmin, rmax = min(row_of), max(row_of)
    top = {r: min(rows[i]["top"] for i in range(len(segs)) if row_of[i] == r)
           for r in range(rmin, rmax + 1)}
    bot = {r: max(rows[i]["bottom"] for i in range(len(segs)) if row_of[i] == r)
           for r in range(rmin, rmax + 1)}
    gap = {g: 20.0 * style_k() for g in range(rmin, rmax)}
    for ln in links:
        for g in range(min(ln[3], ln[4]), max(ln[3], ln[4])):
            gap[g] = max(gap[g], ln[8])
    y0 = {rmin: -top[rmin]}
    for r in range(rmin + 1, rmax + 1):
        y0[r] = y0[r - 1] + bot[r - 1] + gap[r - 1] - top[r]

    out = []
    for i, row in enumerate(rows):
        out.append('<g transform="translate(%.1f,%.1f)">\n%s\n</g>'
                   % (xoff[i], y0[row_of[i]], "\n".join(row["out"])))
    for i, ps, pi, rp, rc, xp, lead, col, _, arrow in links:
        pbox = rows[ps]["boxes"][pi]
        if rc > rp:  # down: from below the parent's name to the product's top
            y1, y2 = y0[rp] + pbox[2] + 3.0, y0[rc] + lead[1] - 3.0
        else:
            y1, y2 = y0[rp] + pbox[1] - 3.0, y0[rc] + lead[2] + 3.0
        out.extend(_varrow(xp, y1, y2, arrow["above"], arrow["below"], size))

    xmin = min(xoff + [ln[7][0] for ln in links])
    xmax = max([xoff[i] + rows[i]["width"] for i in range(len(rows))]
               + [ln[7][1] for ln in links])
    width, height = xmax - xmin + 8.0, y0[rmax] + bot[rmax] + 8.0
    return ('<?xml version="1.0" encoding="UTF-8"?>\n'
            '<svg xmlns="http://www.w3.org/2000/svg" width="%.1fpx" height="%.1fpx" '
            'viewBox="0 0 %.1f %.1f">\n<g transform="translate(%.1f,4)">\n%s\n</g>\n</svg>\n'
            % (width, height, width, height, 4.0 - xmin, "\n".join(out)))


# ---------------------------------------------------------------- canvas arrows
ARROW_KINDS = [
    ("plain", "Reaction arrow"),
    ("dashed", "Dashed arrow"),
    ("equilibrium", "Equilibrium arrow"),
    ("resonance", "Resonance (double-headed) arrow"),
    ("retro", "Retrosynthetic arrow"),
    ("curved", "Curved arrow, electron pair"),
    ("fishhook", "Curved arrow, single electron (fishhook)"),
]
CURVED = ("curved", "fishhook")
_STROKE = 'stroke="#000000" stroke-width="0.9" fill="none"'


def _at(p, s, v):
    return (p[0] + s * v[0], p[1] + s * v[1])


def _stroke():
    return 'stroke="#000000" stroke-width="%g" fill="none"' % arrow_width()


def _line(a, b, extra=""):
    return ('<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" %s%s/>'
            % (a[0], a[1], b[0], b[1], _stroke(), extra))


def _head(tip, u, side=None, length=None, width=None):
    """Filled arrowhead with its tip at tip, pointing along the unit vector u.
    side: None for a full head, or a unit vector giving the one barb of a half head."""
    length = 7.0 * style_k() if length is None else length
    width = 2.8 * style_k() if width is None else width
    base = _at(tip, -length, u)
    if side is None:
        n = (-u[1], u[0])
        pts = (tip, _at(base, width, n), _at(base, -width, n))
    else:
        pts = (tip, _at(base, width * 1.3, side), _at(tip, -length * 0.6, u))
    return '<polygon points="%s" fill="#000000"/>' % " ".join("%.1f,%.1f" % p for p in pts)


def curve_ctrl(p0, p1, ctrl):
    """Control point of a curved arrow: ctrl = (along, across) as fractions of
    the chord p0->p1, so the bend follows when the ends move."""
    dx, dy = p1[0] - p0[0], p1[1] - p0[1]
    return (p0[0] + ctrl[0] * dx - ctrl[1] * dy, p0[1] + ctrl[0] * dy + ctrl[1] * dx)


def ctrl_from_point(p0, p1, c):
    """Inverse of curve_ctrl."""
    dx, dy = p1[0] - p0[0], p1[1] - p0[1]
    l2 = dx * dx + dy * dy or 1.0
    vx, vy = c[0] - p0[0], c[1] - p0[1]
    return [round((vx * dx + vy * dy) / l2, 3), round((-vx * dy + vy * dx) / l2, 3)]


def arrow_elements(kind, p0, p1, ctrl=(0.5, -0.4)):
    """SVG elements of an arrow of the given kind from p0 to p1."""
    dx, dy = p1[0] - p0[0], p1[1] - p0[1]
    length = math.hypot(dx, dy)
    if length < 1.0:
        return []
    u = (dx / length, dy / length)
    n = (-u[1], u[0])  # with y pointing down, -n is "above" a left-to-right arrow
    back = (-u[0], -u[1])
    k = style_k()
    if kind in CURVED:
        c = curve_ctrl(p0, p1, ctrl)
        tx, ty = p1[0] - c[0], p1[1] - c[1]
        tl = math.hypot(tx, ty) or 1.0
        t = (tx / tl, ty / tl)
        end = _at(p1, (-5.0 if kind == "curved" else -3.0) * k, t)
        out = ['<path d="M %.1f,%.1f Q %.1f,%.1f %.1f,%.1f" %s/>' % (p0 + c + end + (_stroke(),))]
        if kind == "curved":
            out.append(_head(p1, t))
        else:  # the barb of a fishhook sits on the outside of the curve
            tn = (-t[1], t[0])
            outside = (c[0] - p1[0]) * tn[0] + (c[1] - p1[1]) * tn[1] > 0
            out.append(_head(p1, t, tn if outside else (-tn[0], -tn[1])))
        return out
    if kind == "equilibrium":
        up, lo = (-n[0], -n[1]), n
        a0, a1 = _at(p0, 2.2 * k, up), _at(p1, 2.2 * k, up)
        b0, b1 = _at(p0, 2.2 * k, lo), _at(p1, 2.2 * k, lo)
        return [_line(a0, _at(a1, -3.0 * k, u)), _head(a1, u, up),
                _line(b1, _at(b0, 3.0 * k, u)), _head(b0, back, lo)]
    if kind == "retro":
        off, depth, spread = 2.2 * k, 7.0 * k, 6.0 * k
        cut = depth * off / spread  # where the shafts meet the open head
        hb = _at(p1, -depth, u)
        return [_line(_at(p0, off, n), _at(_at(p1, off, n), -cut, u)),
                _line(_at(p0, -off, n), _at(_at(p1, -off, n), -cut, u)),
                '<polyline points="%s" %s/>' % (" ".join(
                    "%.1f,%.1f" % q for q in (_at(hb, spread, n), p1, _at(hb, -spread, n))), _stroke())]
    if kind == "resonance":
        return [_line(_at(p0, 5.0 * k, u), _at(p1, -5.0 * k, u)), _head(p1, u), _head(p0, back)]
    dash = ' stroke-dasharray="4,2.5"' if kind == "dashed" else ""
    return [_line(p0, _at(p1, -5.0 * k, u), dash), _head(p1, u)]


def arrow_labels(kind, p0, p1, above, below, size=10.0):
    """Conditions of a straight arrow: above/below it when it is more
    horizontal than vertical, otherwise right/left of it, never rotated."""
    if kind in CURVED or not (above or below):
        return [], []
    dbl = kind in ("equilibrium", "retro")
    xm, ym = (p0[0] + p1[0]) / 2.0, (p0[1] + p1[1]) / 2.0
    k = style_k()
    if abs(p1[0] - p0[0]) >= abs(p1[1] - p0[1]):
        return _labels_h(xm, ym, above, below, size, (6.5 if dbl else 4.0) * k)
    return _labels_v(xm, ym, above, below, size, (8.5 if dbl else 6.0) * k)


def snap_angle(origin, q, step=15.0):
    """q moved so the direction origin->q is a multiple of step degrees."""
    dx, dy = q[0] - origin[0], q[1] - origin[1]
    r = math.hypot(dx, dy)
    a = math.radians(round(math.degrees(math.atan2(dy, dx)) / step) * step)
    return (origin[0] + r * math.cos(a), origin[1] + r * math.sin(a))


def snap_mods(origin, q, mods):
    """Ctrl: horizontal or vertical only; Shift: 15 degree steps."""
    if mods & Qt.ControlModifier:
        return snap_angle(origin, q, 90.0)
    if mods & Qt.ShiftModifier:
        return snap_angle(origin, q, 15.0)
    return q


def axis_lock(origin, value):
    """value moved from origin along the larger of its two offsets only."""
    dx, dy = value.x() - origin.x(), value.y() - origin.y()
    return QPointF(value.x(), origin.y()) if abs(dx) >= abs(dy) else QPointF(origin.x(), value.y())


def fit_2d(moving, target, allow_mirror=True):
    """Turn (and if that fits better, mirror) the 2D points `moving` and move
    them onto `target` as closely as possible (least squares)."""
    n = len(moving)
    ct = (sum(p[0] for p in target) / n, sum(p[1] for p in target) / n)
    best = None
    for mirror in ((False, True) if allow_mirror else (False,)):
        pts = [(-x, y) if mirror else (x, y) for x, y in moving]
        cm = (sum(p[0] for p in pts) / n, sum(p[1] for p in pts) / n)
        a = [(x - cm[0], y - cm[1]) for x, y in pts]
        b = [(x - ct[0], y - ct[1]) for x, y in target]
        t = math.atan2(sum(p[0] * q[1] - p[1] * q[0] for p, q in zip(a, b)),
                       sum(p[0] * q[0] + p[1] * q[1] for p, q in zip(a, b)))
        c, s_ = math.cos(t), math.sin(t)
        out = [(ct[0] + c * x - s_ * y, ct[1] + s_ * x + c * y) for x, y in a]
        err = sum((p[0] - q[0]) ** 2 + (p[1] - q[1]) ** 2 for p, q in zip(out, target))
        if best is None or err < best[0] - 1e-9:
            best = (err, out)
    return best[1]


def exit_point(p, q, r):
    """Where the segment from p (inside rect r) towards q leaves r."""
    dx, dy = q[0] - p[0], q[1] - p[1]
    ts = []
    if abs(dx) > 1e-9:
        ts.append(((r.right() if dx > 0 else r.left()) - p[0]) / dx)
    if abs(dy) > 1e-9:
        ts.append(((r.bottom() if dy > 0 else r.top()) - p[1]) / dy)
    t = min(ts) if ts else 0.0
    return (p[0] + dx * t, p[1] + dy * t) if 0.0 <= t < 1.0 else p


def wrap_svg(elements, box, standalone=False):
    """Elements in scene coordinates -> an SVG whose viewBox is box (x, y, w, h)."""
    x, y, w, h = box
    head = '<?xml version="1.0" encoding="UTF-8"?>\n' if standalone else ""
    return ('%s<svg xmlns="http://www.w3.org/2000/svg" width="%.1fpx" height="%.1fpx" '
            'viewBox="%.1f %.1f %.1f %.1f">\n%s\n</svg>\n'
            % (head, w, h, x, y, w, h, "\n".join(elements)))


# ---------------------------------------------------------------- widgets
class Tile(QFrame):
    """One molecule preview. Click copies its SVG to the clipboard."""

    def __init__(self, name, svg=None, error=None, zoom=1.0, on_select=None,
                 on_copy=None, badge=None):
        super().__init__()
        self.name, self.svg = name, svg
        self.on_select, self.on_copy = on_select, on_copy
        self.setFrameShape(QFrame.StyledPanel)
        self.setStyleSheet("Tile { background: white; border: 1px solid #ccc; }"
                           "QLabel { color: #222; background: transparent; }")
        lay = QVBoxLayout(self)
        lay.setContentsMargins(8, 8, 8, 6)

        if svg is not None:
            w = QSvgWidget()
            w.load(qt_svg(svg))
            size = w.renderer().defaultSize()
            w.setFixedSize(QSize(int(size.width() * zoom), int(size.height() * zoom)))
            lay.addWidget(w, alignment=Qt.AlignCenter)
            self.setCursor(Qt.PointingHandCursor)
            self.setToolTip("Click to select, double-click to copy SVG")
        else:
            err = QLabel(error or "error")
            err.setStyleSheet("color: #b00020;")
            err.setWordWrap(True)
            lay.addWidget(err, alignment=Qt.AlignCenter)

        lbl = QLabel(name)
        lbl.setAlignment(Qt.AlignCenter)
        lay.addWidget(lbl)
        if badge:
            text, warn, tip = badge
            b = QLabel(text)
            b.setAlignment(Qt.AlignCenter)
            b.setToolTip(tip)
            b.setStyleSheet("color: %s; font-size: 11px;" % ("#b26a00" if warn else "#777"))
            lay.addWidget(b)

    def set_selected(self, on):
        border = "#2a7de1" if on else "#ccc"
        width = 2 if on else 1
        self.setStyleSheet("Tile { background: white; border: %dpx solid %s; }"
                           "QLabel { color: #222; background: transparent; }" % (width, border))

    def mousePressEvent(self, ev):
        if self.svg is not None and ev.button() == Qt.LeftButton and self.on_select:
            self.on_select(self)

    def mouseDoubleClickEvent(self, ev):
        if self.svg is not None and ev.button() == Qt.LeftButton and self.on_copy:
            self.on_copy(self)


# ---------------------------------------------------------------- canvas
_CROP = {}
_BLUE = QColor("#2a7de1")


def svg_crop(svg, scale=3):
    """Tight (x, y, w, h) of what an SVG actually draws, in its own units:
    RDKit leaves a margin around each structure, the canvas does not."""
    if svg in _CROP:
        return _CROP[svg]
    import numpy as np
    r = QSvgRenderer(qt_svg(svg))
    vb = r.viewBoxF()
    w, h = max(1, math.ceil(vb.width() * scale)), max(1, math.ceil(vb.height() * scale))
    img = QImage(w, h, QImage.Format_ARGB32)
    img.fill(0)
    p = QPainter(img)
    r.render(p, QRectF(0, 0, vb.width() * scale, vb.height() * scale))
    p.end()
    a = np.frombuffer(img.constBits(), np.uint8, count=img.sizeInBytes())
    a = a.reshape(h, img.bytesPerLine())[:, 3:w * 4:4]  # alpha (BGRA in memory)
    ys, xs = np.nonzero(a > 8)
    if len(xs):
        x0, y0 = xs.min() / scale - 1.0, ys.min() / scale - 1.0
        box = (x0, y0, (xs.max() + 1) / scale + 1.0 - x0, (ys.max() + 1) / scale + 1.0 - y0)
    else:
        box = (0.0, 0.0, vb.width(), vb.height())
    _CROP[svg] = box
    return box


def _r1(v):
    return round(v, 1)


class MolItem(QGraphicsItem):
    """A molecule or scheme from the editor, cropped to its ink; movable.
    A molecule (mol given) is drawn here, with the canvas edits of its key
    applied, and knows where its atoms are; a scheme is a fixed picture."""

    def __init__(self, canvas, key, svg, mol=None):
        super().__init__()
        self.canvas, self.key, self.base_svg = canvas, key, svg
        self.base = self.mol = self.clean = mol  # editor molecule; as drawn; sanitized
        self.can = Chem.MolToSmiles(mol) if mol is not None else None
        self.hpos, self.bad = [], []
        self.setFlags(QGraphicsItem.ItemIsMovable | QGraphicsItem.ItemIsSelectable
                      | QGraphicsItem.ItemSendsGeometryChanges)
        self.setToolTip(key)
        self.crop = (0.0, 0.0, 1.0, 1.0)
        self.redraw()

    def redraw(self):
        """Draw again (after an edit). The item keeps its position; see
        CanvasView.redraw_anchored to keep a point of the molecule in place."""
        pts, xy = [], []
        self.hpos, self.bad = [], []
        if self.base is not None:
            edit = self.canvas.edit_for(self)
            self.mol = self.clean = self.base
            if edit and edit.get("struct"):  # its structure was edited on the canvas
                try:
                    self.mol = struct_mol(edit["struct"], edit.get("coords"))
                    self.bad = bad_atoms(self.mol)
                    self.clean = None if self.bad else self.mol
                except Exception as e:  # noqa: BLE001
                    self.canvas.message("Could not rebuild the edited %s: %s" % (self.key, e))
                    self.mol, edit = self.base, None
            try:
                svg, pts = render_mol(self.mol, edit, self.canvas.cip, self.hpos)
            except Exception as e:  # noqa: BLE001  a bad edit must not lose the molecule
                self.canvas.message("Could not apply the edits of %s: %s" % (self.key, e))
                self.mol, self.clean, self.bad, self.hpos = self.base, self.base, [], []
                svg, pts = render_mol(self.mol, None, self.canvas.cip)
            xy = self.canvas.coords(self)
        else:
            svg = self.base_svg
        crop = svg_crop(svg)
        self.prepareGeometryChange()
        self.svg, self.crop = svg, crop
        self.renderer = QSvgRenderer(qt_svg(svg))
        vb = self.renderer.viewBoxF()
        self.full = QRectF(-crop[0], -crop[1], vb.width(), vb.height())
        self.atoms = [(x - crop[0], y - crop[1]) for x, y in pts]
        self.hpos = [(x - crop[0], y - crop[1], i) for x, y, i in self.hpos]
        # drawing = a + s * x, b - s * y: from any bond (ACS: fixed scale)
        self.map = None
        if self.atoms:
            s = 0.0
            for bd in self.mol.GetBonds():
                i, j = bd.GetBeginAtomIdx(), bd.GetEndAtomIdx()
                dxy = math.hypot(xy[i][0] - xy[j][0], xy[i][1] - xy[j][1])
                if dxy > 1e-3:
                    s = math.hypot(self.atoms[i][0] - self.atoms[j][0],
                                   self.atoms[i][1] - self.atoms[j][1]) / dxy
                    break
            s = s or 9.6
            self.map = (self.atoms[0][0] - s * xy[0][0], self.atoms[0][1] + s * xy[0][1], s)
        self.update()
        if self.canvas.mols.get(self.key) is self:
            self.canvas.follow(self)

    def to_local(self, x, y):
        """A point in molecule (RDKit) coordinates -> item coordinates."""
        a, b, s = self.map
        return QPointF(a + s * x, b - s * y)

    def boundingRect(self):
        return QRectF(0, 0, self.crop[2], self.crop[3])

    def paint(self, painter, option, widget=None):
        self.renderer.render(painter, self.full)
        if self.isSelected():
            painter.setPen(QPen(_BLUE, 0, Qt.DashLine))
            painter.setBrush(Qt.NoBrush)
            painter.drawRect(self.boundingRect())
        key, sel = self.canvas.atom_sel
        if key == self.key and sel:
            painter.setPen(Qt.NoPen)
            painter.setBrush(QColor(42, 125, 225, 80))
            for i in sel:
                if i < len(self.atoms):
                    painter.drawEllipse(QPointF(*self.atoms[i]), 5.0, 5.0)
        if self.bad:  # a step half done: wrong valence (screen only, never exported)
            painter.setPen(QPen(QColor("#d32f2f"), 0))
            painter.setBrush(Qt.NoBrush)
            for i in self.bad:
                if i < len(self.atoms):
                    painter.drawEllipse(QPointF(*self.atoms[i]), 6.0, 6.0)

    def itemChange(self, change, value):
        if change == QGraphicsItem.ItemPositionChange:
            value = self.canvas.locked(self, value)
        elif change == QGraphicsItem.ItemPositionHasChanged:
            self.canvas.mol_moved(self)
        return super().itemChange(change, value)

    def svg_elements(self):
        body = _svg_size_body(self.svg)[2]
        return ['<g transform="translate(%.1f,%.1f)">%s</g>'
                % (self.x() - self.crop[0], self.y() - self.crop[1], body)]


class TextItem(QGraphicsItem):
    """Free text (with _ subscripts and ^ superscripts), one or more lines;
    pos = centre of the first baseline. Its size is the label size of the
    journal style. A text with "mol" (a molecule key) and "off" stays at that
    offset from the molecule's bottom centre when the molecule moves."""

    @property
    def SIZE(self):
        return style_font()

    def __init__(self, canvas, model):
        super().__init__()
        self.canvas, self.m = canvas, model
        self.setFlags(QGraphicsItem.ItemIsMovable | QGraphicsItem.ItemIsSelectable
                      | QGraphicsItem.ItemSendsGeometryChanges)
        self.setZValue(2)
        self.setPos(*model["pos"])
        self.refresh()

    def baselines(self):
        """[(line, baseline y)]: 1.25 x size apart, more around tall LaTeX."""
        s, out, y, prev = self.SIZE, [], 0.0, None
        for t in self.m["text"].split("\n"):
            a, d = text_vext(t, s)
            if prev is not None:
                y += max(s * 1.25, prev + a + s * 0.2)
            out.append((t, y, a, d))
            prev = d
        return out

    def lines(self, x=0.0, y=0.0):
        return [text_svg(t, x, y + b, self.SIZE) for t, b, _, _ in self.baselines()]

    def refresh(self):
        rows = self.baselines()
        w = max(text_width(t, self.SIZE) for t, _, _, _ in rows)
        top = -max(self.SIZE * 1.05, rows[0][2] + 2.0)
        bottom = rows[-1][1] + max(self.SIZE * 0.5, rows[-1][3] + 2.0)
        self.prepareGeometryChange()
        self.box = QRectF(-w / 2.0 - 2.0, top, w + 4.0, bottom - top)
        b = self.box
        self.renderer = QSvgRenderer(qt_svg(wrap_svg(
            self.lines(), (b.x(), b.y(), b.width(), b.height()))))
        self.update()

    def boundingRect(self):
        return self.box

    def paint(self, painter, option, widget=None):
        self.renderer.render(painter, self.box)
        if self.isSelected():
            painter.setPen(QPen(_BLUE, 0, Qt.DashLine))
            painter.setBrush(Qt.NoBrush)
            painter.drawRect(self.box)

    def itemChange(self, change, value):
        if change == QGraphicsItem.ItemPositionChange:
            value = self.canvas.locked(self, value)
        elif change == QGraphicsItem.ItemPositionHasChanged:
            self.m["pos"] = [_r1(self.x()), _r1(self.y())]
            self.canvas.text_moved(self)
        return super().itemChange(change, value)

    def svg_elements(self):
        return self.lines(self.x(), self.y())


class ArrowItem(QGraphicsItem):
    """An arrow drawn on the canvas. Each end is either a free point or
    attached to a molecule ({"key", "off"}) and then follows it; straight
    arrows stop at the edge of the molecules they connect. Lives in scene
    coordinates (the item itself stays at 0,0)."""

    def __init__(self, canvas, model):
        super().__init__()
        self.canvas, self.m = canvas, model
        self.setFlags(QGraphicsItem.ItemIsSelectable)
        self.setZValue(1)
        self.p0 = self.p1 = self.c = (0.0, 0.0)
        self.els, self.box, self._shape, self._drag = [], QRectF(), QPainterPath(), None
        self.renderer = None
        self.refresh()

    def refresh(self):
        m, cv = self.m, self.canvas
        pa, ra = cv.endpoint(m["a"])
        pb, rb = cv.endpoint(m["b"])
        curved = m["kind"] in CURVED
        if not curved:  # stop at the edges of the connected molecules
            qa, qb = pa, pb
            if ra is not None and not ra.contains(QPointF(*qb)):
                pa = exit_point(qa, qb, ra)
            if rb is not None and not rb.contains(QPointF(*qa)):
                pb = exit_point(qb, qa, rb)
        self.p0, self.p1 = pa, pb
        ctrl = m.get("ctrl", (0.5, -0.4))
        self.c = curve_ctrl(pa, pb, ctrl) if curved else None
        labs, lboxes = arrow_labels(m["kind"], pa, pb, cv.entries(m.get("above", [])),
                                    cv.entries(m.get("below", [])), style_font())
        self.els = arrow_elements(m["kind"], pa, pb, ctrl) + labs
        path = QPainterPath(QPointF(*pa))
        if curved:
            path.quadTo(QPointF(*self.c), QPointF(*pb))
        else:
            path.lineTo(QPointF(*pb))
        stroker = QPainterPathStroker()
        stroker.setWidth(10.0)
        shape = stroker.createStroke(path)
        box = path.boundingRect().adjusted(-8, -8, 8, 8)
        for b in lboxes:
            r = QRectF(b[0], b[1], b[2] - b[0], b[3] - b[1])
            shape.addRect(r)
            box = box.united(r)
        self.prepareGeometryChange()
        self._shape, self.box = shape, box
        self.renderer = QSvgRenderer(qt_svg(wrap_svg(
            self.els, (box.x(), box.y(), box.width(), box.height()))))
        self.update()

    def handles(self):
        h = {"a": self.p0, "b": self.p1}
        if self.c is not None:
            h["c"] = self.c
        return h

    def handle_at(self, pos):
        for k, q in self.handles().items():
            if abs(pos.x() - q[0]) <= 5 and abs(pos.y() - q[1]) <= 5:
                return k
        return None

    def boundingRect(self):
        return self.box.adjusted(-6, -6, 6, 6).united(
            QRectF(*(self.c or self.p0), 0, 0).adjusted(-6, -6, 6, 6))

    def shape(self):
        if not self.isSelected():
            return self._shape
        s = QPainterPath(self._shape)
        for q in self.handles().values():
            s.addRect(QRectF(q[0] - 5, q[1] - 5, 10, 10))
        return s

    def paint(self, painter, option, widget=None):
        if self.renderer is not None:
            self.renderer.render(painter, self.box)
        if self.isSelected():
            painter.setPen(QPen(_BLUE, 0, Qt.DashLine))
            if self.c is not None:
                painter.drawLine(QPointF(*self.p0), QPointF(*self.c))
                painter.drawLine(QPointF(*self.c), QPointF(*self.p1))
            painter.setPen(QPen(_BLUE, 0))
            painter.setBrush(QColor(255, 255, 255))
            for q in self.handles().values():
                painter.drawRect(QRectF(q[0] - 3, q[1] - 3, 6, 6))

    def svg_elements(self):
        return self.els

    # drag an end, the bend, or the whole arrow (its free ends)
    def mousePressEvent(self, ev):
        h = self.handle_at(ev.pos()) if self.isSelected() else None
        super().mousePressEvent(ev)
        ev.accept()
        self._drag, self._press = (h or "move"), ev.scenePos()
        self._orig = json.loads(json.dumps({"a": self.m["a"], "b": self.m["b"]}))

    def mouseMoveEvent(self, ev):
        p = ev.scenePos()
        if self._drag in ("a", "b"):
            other = self.p1 if self._drag == "a" else self.p0
            q = snap_mods(other, (p.x(), p.y()), ev.modifiers())
            self.m[self._drag] = {"pos": [_r1(q[0]), _r1(q[1])]}
        elif self._drag == "c":
            self.m["ctrl"] = ctrl_from_point(self.p0, self.p1, (p.x(), p.y()))
        elif self._drag == "move":  # free ends follow the mouse; Ctrl: along one axis
            if ev.modifiers() & Qt.ControlModifier:
                p = axis_lock(self._press, p)
            for k in ("a", "b"):
                self.m[k] = json.loads(json.dumps(self._orig[k]))
            self.canvas.shift_arrow(self.m, p.x() - self._press.x(), p.y() - self._press.y())
        self.refresh()

    def mouseReleaseEvent(self, ev):
        if self._drag in ("a", "b"):
            other = self.m["b" if self._drag == "a" else "a"]
            self.m[self._drag] = self.canvas.attach(
                QPointF(*self.m[self._drag]["pos"]), other, self.m["kind"])
            self.refresh()
        self._drag = None
        super().mouseReleaseEvent(ev)


class CanvasView(QGraphicsView):
    """The drawing canvas: molecules and schemes from the editor as movable
    items, plus arrows and text drawn with the toolbar tools. Everything the
    user adds or moves lives in self.state (saved in the .smi file)."""
    GAP = 6.0  # between molecules placed automatically

    def __init__(self, entry_fn=None, message=None):
        super().__init__()
        self.setScene(QGraphicsScene(self))
        self.setRenderHints(QPainter.Antialiasing | QPainter.TextAntialiasing
                            | QPainter.SmoothPixmapTransform)
        self.setBackgroundBrush(QColor("white"))
        self.setDragMode(QGraphicsView.RubberBandDrag)
        self.setTransformationAnchor(QGraphicsView.AnchorUnderMouse)
        self.entry_fn, self.message = entry_fn, (message or (lambda t: None))
        self.on_tool = None  # callback when the tool changes from here (Esc)
        self.on_edit = None  # callback: put the cursor in the property bar ("arrow", ...)
        self.on_type = None  # callback(key event): True if the property bar took the key
        self.on_atoms = None  # callback: the atom selection changed
        self.on_struct = None  # callback(item): a molecule's structure was edited
        self.on_duplicate = None  # callback: duplicate the selection (needs the editor)
        self.pending_before = None  # undo state from before a text was added
        self.state = {"pos": {}, "arrows": [], "texts": [], "edits": {}}
        self.svgs, self.mols, self.arrows, self.texts = {}, {}, [], []
        self.molobjs, self.cip = {}, False
        self.atom_sel = (None, set())  # (molecule key, atom indices) of the atom tool
        self._rot = self._band = self._bondline = None
        self._origins, self._mods = {}, Qt.NoModifier
        self.tool, self.undo_stack, self.redo_stack = "select", [], []
        self._entries, self._new, self._before, self._building = {}, None, None, False
        self._home = True  # next rebuild scrolls to the top-left of the drawing
        self._following = False  # moving texts along with their molecule

    # ---- state
    def snapshot(self):
        return json.dumps(self.state, sort_keys=True)

    def push_undo(self, before):
        if before is not None and before != self.snapshot():
            self.undo_stack = (self.undo_stack + [before])[-100:]
            self.redo_stack = []

    def _restore(self, src, dst):
        if src:
            dst.append(self.snapshot())
            self.state = json.loads(src.pop())
            self.state.setdefault("edits", {})
            self.rebuild()

    def undo(self):
        self._restore(self.undo_stack, self.redo_stack)

    def redo(self):
        self._restore(self.redo_stack, self.undo_stack)

    def load_state(self, state):
        self.state = {"pos": {}, "arrows": [], "texts": [], "edits": {}}
        self.state.update(state or {})
        self.undo_stack, self.redo_stack, self._home = [], [], True

    def entries(self, texts):
        """Arrow-label strings -> entries, '@SMILES' drawn as a structure."""
        out = []
        for t in texts:
            if t.startswith("@") and self.entry_fn is not None:
                if t not in self._entries:
                    try:
                        self._entries[t] = self.entry_fn(t)
                    except Exception:  # noqa: BLE001
                        self._entries[t] = t
                out.append(self._entries[t])
            else:
                out.append(t)
        return out

    # ---- building the scene
    def set_items(self, items):
        """[(key, svg, mol or None)] of the current render; keeps positions
        and edits by key. mol: the molecule with its 2D layout (None: a scheme)."""
        self.svgs = {k: svg for k, svg, _ in items}
        self.molobjs = {k: mol for k, _, mol in items}
        self._entries = {}
        self.rebuild()

    def rebuild(self):
        keep = None if self._home else self.mapToScene(self.viewport().rect().center())
        self._building = True
        self.scene().clear()
        self.mols, self.arrows, self.texts = {}, [], []
        new = []
        if self.atom_sel[0] not in self.svgs:
            self.atom_sel = (None, set())
        for key, svg in self.svgs.items():
            if self.hidden(key):  # joined into another molecule on the canvas
                continue
            it = MolItem(self, key, svg, self.molobjs.get(key))
            self.scene().addItem(it)
            self.mols[key] = it
            if key in self.state["pos"]:
                it.setPos(*self.state["pos"][key])
            else:
                new.append(it)
        self._place(new)
        for m in self.state["arrows"]:
            for k in ("a", "b"):  # molecule gone (renamed, deleted): keep the end where it was
                if "key" in m[k] and m[k]["key"] not in self.mols:
                    m[k] = {"pos": m[k].get("last", [0.0, 0.0])}
            it = ArrowItem(self, m)
            self.scene().addItem(it)
            self.arrows.append(it)
        for m in self.state["texts"]:
            if m.get("mol") is not None and m["mol"] not in self.mols:
                m.pop("mol")  # its molecule is gone: the text stays where it was
                m.pop("off", None)
            it = TextItem(self, m)
            self.scene().addItem(it)
            self.texts.append(it)
        self._building = False
        for it in self.mols.values():
            self.follow(it)
        r = self.scene().itemsBoundingRect()
        self.scene().setSceneRect(r.adjusted(-400, -300, 1200, 900))
        if keep is not None:  # re-render: the view stays where it was
            self.centerOn(keep)
        else:
            self._go_home()

    def _go_home(self):
        """Scroll to the top-left corner of the drawing (new document)."""
        r = self.scene().itemsBoundingRect()
        z = max(self.transform().m11(), 0.1)
        self.centerOn(r.x() - 20 + self.viewport().width() / z / 2.0,
                      r.y() - 20 + self.viewport().height() / z / 2.0)
        self._home = not self.isVisible()  # sizes are only real once shown

    def showEvent(self, ev):
        super().showEvent(ev)
        if self._home:
            QTimer.singleShot(0, self._go_home)

    def _place(self, items, width=None):
        """Flow newly added molecules left to right below everything else,
        rows centred vertically, GAP apart."""
        if not items:
            return
        placed = [it.sceneBoundingRect().bottom() for it in self.mols.values() if it not in items]
        keys = {it.key for it in items}
        placed += [m["pos"][1] + style_font() * (0.5 + 1.25 * m["text"].count("\n"))
                   for m in self.state["texts"]  # the texts below molecules already there
                   if m.get("mol") in self.state["pos"] and m.get("mol") not in keys]
        y = max(placed) + 20.0 if placed else 0.0
        width = width or max(500.0, self.viewport().width() / max(self.transform().m11(), 0.1) - 40)
        row, x = [], 0.0

        def flush(y):
            hmax = max(it.crop[3] for it, _ in row)
            for it, xx in row:
                it.setPos(xx, y + (hmax - it.crop[3]) / 2.0)
                self.state["pos"][it.key] = [_r1(it.x()), _r1(it.y())]
            return y + hmax + 20.0

        for it in items:
            w = it.crop[2]
            if row and x + w > width:
                y, row, x = flush(y), [], 0.0
            row.append((it, x))
            x += w + self.GAP
        flush(y)

    def rearrange(self):
        before = self.snapshot()
        self.state["pos"] = {}
        self.rebuild()
        self.push_undo(before)

    # ---- geometry used by the items
    def endpoint(self, ep):
        """Scene point of an arrow end, and the rect of its molecule (or None)."""
        it = self.mols.get(ep.get("key"))
        if it is not None:
            p = (it.x() + ep["off"][0], it.y() + ep["off"][1])
            ep["last"] = [_r1(p[0]), _r1(p[1])]
            return p, it.sceneBoundingRect().adjusted(-3, -3, 3, 3)
        return tuple(ep.get("pos") or ep.get("last") or (0.0, 0.0)), None

    def mol_at(self, pos):
        return next((it for it in self.scene().items(pos) if isinstance(it, MolItem)), None)

    def attach(self, pos, other, kind):
        """End of an arrow released at pos: attached to the molecule there
        (a straight arrow not to the molecule its other end is on)."""
        it = self.mol_at(pos)
        if it is not None and (kind in CURVED or (other or {}).get("key") != it.key):
            return {"key": it.key, "off": [_r1(pos.x() - it.x()), _r1(pos.y() - it.y())]}
        return {"pos": [_r1(pos.x()), _r1(pos.y())]}

    def mol_moved(self, item):
        if self._building:
            return
        self.state["pos"][item.key] = [_r1(item.x()), _r1(item.y())]
        for a in self.arrows:
            if item.key in (a.m["a"].get("key"), a.m["b"].get("key")):
                a.refresh()
        self.follow(item)

    @staticmethod
    def _anchor(item):
        r = item.sceneBoundingRect()
        return r.center().x(), r.bottom()

    def follow(self, item):
        """Put the texts attached to a molecule at their place below it."""
        if self._building:
            return
        ax, ay = self._anchor(item)
        self._following = True
        try:
            for t in self.texts:
                if t.m.get("mol") == item.key and t.m.get("off"):
                    t.setPos(ax + t.m["off"][0], ay + t.m["off"][1])
        finally:
            self._following = False

    def text_moved(self, t):
        """A text moved by the user: a text attached to a molecule keeps its new offset."""
        it = self.mols.get(t.m.get("mol"))
        if it is not None and not self._following and not self._building:
            ax, ay = self._anchor(it)
            t.m["off"] = [_r1(t.x() - ax), _r1(t.y() - ay)]

    def attached(self, t):
        """True if t follows a molecule that is selected too (moved with it)."""
        it = self.mols.get(t.m.get("mol")) if isinstance(t, TextItem) else None
        return it is not None and it.isSelected()

    def text_below(self, key, text, tag):
        """Put text (lines, canvas markup) below a molecule, attached to it.
        Replaces the earlier text with the same tag; empty text removes it."""
        item = self.mols.get(key)
        if item is None:
            return False
        before = self.snapshot()
        old = next((t for t in self.texts if t.m.get("mol") == key and t.m.get("tag") == tag), None)
        if old is not None:
            if text:
                old.m["text"] = text
                old.refresh()
            else:
                self.remove_text(old)
        elif text:
            ax, ay = self._anchor(item)
            low = ay
            for t in self.texts:
                if t.m.get("mol") == key:
                    low = max(low, t.sceneBoundingRect().bottom())
            off = [0.0, _r1(low - ay + style_font() * 1.4)]
            m = {"text": text, "pos": [_r1(ax), _r1(ay + off[1])], "mol": key, "off": off, "tag": tag}
            self.state["texts"].append(m)
            t = TextItem(self, m)
            self.scene().addItem(t)
            self.texts.append(t)
        self.push_undo(before)
        return True

    def make_room(self, a, length=50.0):
        """An arrow between two molecules that (almost) touch has no room:
        move its target, and everything beyond it in that row or column,
        away from the source until the arrow is `length` long."""
        dx, dy = a.p1[0] - a.p0[0], a.p1[1] - a.p0[1]
        have = math.hypot(dx, dy)
        src, dst = self.mols[a.m["a"]["key"]], self.mols[a.m["b"]["key"]]
        sr, dr = src.sceneBoundingRect(), dst.sceneBoundingRect()
        horiz = abs(dr.center().x() - sr.center().x()) >= abs(dr.center().y() - sr.center().y())
        sign = 1.0 if (dr.center().x() > sr.center().x() if horiz
                       else dr.center().y() > sr.center().y()) else -1.0
        need = length - have if (dx * sign >= 0 if horiz else dy * sign >= 0) else length + have
        if have >= length * 0.6 and need <= length:
            return
        if horiz:  # everything at least as far out as the target, in its band
            lo, hi = dr.top(), dr.bottom()
            far = (lambda r: r.left() >= dr.left() - 1) if sign > 0 else (lambda r: r.right() <= dr.right() + 1)
            band = lambda r: r.bottom() > lo and r.top() < hi
        else:
            lo, hi = dr.left(), dr.right()
            far = (lambda r: r.top() >= dr.top() - 1) if sign > 0 else (lambda r: r.bottom() <= dr.bottom() + 1)
            band = lambda r: r.right() > lo and r.left() < hi
        for it in list(self.mols.values()) + [t for t in self.texts if t.m.get("mol") is None]:
            r = it.sceneBoundingRect()
            if it is dst or (it is not src and far(r) and band(r)):
                it.moveBy(need * sign if horiz else 0.0, 0.0 if horiz else need * sign)
        a.refresh()

    # ---- structure edits (molecules only; kept in state["edits"][key])
    def edit_for(self, item):
        """The edits of a molecule item, or None. Edits made for another
        SMILES (the line was changed in the editor) are dropped."""
        e = self.state["edits"].get(item.key)
        if e is not None and e.get("smi") != item.can:
            del self.state["edits"][item.key]
            self._unmerge(item.key)
            return None
        return e

    def edit(self, item):
        e = self.edit_for(item)
        if e is None:
            e = self.state["edits"][item.key] = {"smi": item.can}
        return e

    def coords(self, item):
        """Current 2D (RDKit) coordinates of a molecule item's atoms."""
        e = self.edit_for(item)
        n = item.mol.GetNumAtoms()
        if e and e.get("coords") and len(e["coords"]) == n:
            return [tuple(p) for p in e["coords"]]
        if not item.mol.GetNumConformers():
            return [(0.0, 0.0)] * n
        conf = item.mol.GetConformer()
        return [(conf.GetAtomPosition(i).x, conf.GetAtomPosition(i).y) for i in range(n)]

    def redraw_anchored(self, item, point=None):
        """Redraw a molecule item so that `point` (molecule coordinates; by
        default the centre of its atoms) stays where it is on the canvas, and
        the arrows attached to it keep their place relative to it."""
        if point is None:
            xy = self.coords(item)
            point = (sum(p[0] for p in xy) / len(xy), sum(p[1] for p in xy) / len(xy))
        before = item.mapToScene(item.to_local(*point)) if item.map else item.pos()
        old = item.sceneBoundingRect()
        item.redraw()
        if item.map:
            item.setPos(before - item.to_local(*point))
        new = item.sceneBoundingRect()
        for a in self.arrows:  # keep attached ends at the same place relative to the box
            for k in ("a", "b"):
                ep = a.m[k]
                if ep.get("key") == item.key:
                    fx = ep["off"][0] / max(old.width(), 1.0)
                    fy = ep["off"][1] / max(old.height(), 1.0)
                    ep["off"] = [_r1(min(max(fx, 0.0), 1.0) * new.width()),
                                 _r1(min(max(fy, 0.0), 1.0) * new.height())]
        self.mol_moved(item)

    def _targets(self, need_mol=True):
        """What a structure command acts on: [(item, atom set)], the atom
        selection if there is one, else the selected molecules (all atoms)."""
        key, sel = self.atom_sel
        if key in self.mols and sel:
            return [(self.mols[key], set(sel), True)]
        out = []
        for it in self.scene().selectedItems():
            if isinstance(it, MolItem):
                if it.mol is None:
                    self.message("Schemes are fixed pictures: rotate their species with "
                                 "(degrees) in the editor, or draw them as molecules here")
                    continue
                out.append((it, set(range(it.mol.GetNumAtoms())), False))
        if not out:
            self.message("Select molecules (Select tool) or atoms (Atom tool) first")
        return out

    def _pivot(self, item, sel):
        """(pivot atom, its neighbour in sel or None) when the selected atoms
        hang on one atom of the rest of the molecule (one bond, or several
        bonds to the same atom, as the two O of a COOH): the selection turns
        about that atom. Otherwise (None, None)."""
        cross = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in item.mol.GetBonds()
                 if (b.GetBeginAtomIdx() in sel) != (b.GetEndAtomIdx() in sel)]
        outside = {j if i in sel else i for i, j in cross}
        if len(outside) != 1:
            return None, None
        if len(cross) == 1:
            i, j = cross[0]
            return (j, i) if i in sel else (i, j)
        return outside.pop(), None

    def _centre(self, item, sel):
        xy = self.coords(item)
        p, _ = self._pivot(item, sel)
        if p is not None:
            return xy[p], p
        return (sum(xy[i][0] for i in sel) / len(sel), sum(xy[i][1] for i in sel) / len(sel)), None

    def set_coords(self, item, xy, point, check=True):
        """Store new coordinates for a molecule and redraw it. check: refuse
        (False) if the new drawing would show a double bond as the wrong E/Z."""
        if check:
            m = Chem.Mol(item.mol)
            conf = m.GetConformer()
            for i, (x, y) in enumerate(xy):
                conf.SetAtomPosition(i, Point3D(x, y, 0.0))
            if not drawing_ok(item.mol, m):
                self.message("Not done: that would draw a double bond with the wrong E/Z geometry")
                return False
        self.edit(item)["coords"] = [[round(x, 4), round(y, 4)] for x, y in xy]
        self.redraw_anchored(item, point)
        return True

    @staticmethod
    def _rotated(xy, sel, centre, deg):
        t = math.radians(deg)
        c, s_ = math.cos(t), math.sin(t)
        out = list(xy)
        for i in sel:
            x, y = xy[i][0] - centre[0], xy[i][1] - centre[1]
            out[i] = (centre[0] + c * x - s_ * y, centre[1] + s_ * x + c * y)
        return out

    def rotate_by(self, deg):
        """Rotate the target atoms (a substituent about the atom it hangs on)
        or molecules counterclockwise by deg."""
        before = self.snapshot()
        for item, sel, _ in self._targets():
            centre, _ = self._centre(item, sel)
            self.set_coords(item, self._rotated(self.coords(item), sel, centre, deg), centre)
        self.push_undo(before)

    def rotate_prompt(self):
        """Put the cursor in the angle field of the property bar."""
        if self._targets() and self.on_edit:
            self.on_edit("angle")

    def flip(self, axis):
        """Mirror the target. A substituent (one bond to the rest) is mirrored
        across that bond; otherwise across a vertical (axis 'h': left-right)
        or horizontal (axis 'v': up-down) line through its centre."""
        before = self.snapshot()
        for item, sel, _ in self._targets():
            xy = list(self.coords(item))
            p, q = self._pivot(item, sel)
            if p is not None:  # mirror across the line from the pivot to the group
                (px, py) = xy[p]
                qx, qy = xy[q] if q is not None else (sum(xy[i][0] for i in sel) / len(sel),
                                                      sum(xy[i][1] for i in sel) / len(sel))
                L = math.hypot(qx - px, qy - py) or 1.0
                ux, uy = (qx - px) / L, (qy - py) / L
                for i in sel:
                    vx, vy = xy[i][0] - px, xy[i][1] - py
                    d = vx * ux + vy * uy
                    xy[i] = (px + 2 * d * ux - vx, py + 2 * d * uy - vy)
                point = xy[p]
            else:
                cx = sum(xy[i][0] for i in sel) / len(sel)
                cy = sum(xy[i][1] for i in sel) / len(sel)
                for i in sel:
                    xy[i] = (2 * cx - xy[i][0], xy[i][1]) if axis == "h" else (xy[i][0], 2 * cy - xy[i][1])
                point = (cx, cy)
            self.set_coords(item, xy, point)
        self.push_undo(before)

    def toggle_atoms(self, kind):
        """Switch lone pairs ('lp'), drawn H ('hs') or carbon labels ('cl') on
        or off for the target atoms. With whole molecules as the target:
        all atoms with lone pairs / with H / all carbons."""
        before = self.snapshot()
        for item, sel, explicit in self._targets():
            atoms = [item.mol.GetAtomWithIdx(i) for i in sel]
            if kind == "lp":
                want = {a.GetIdx() for a in atoms if lone_pair_count(a)
                        and (explicit or a.GetAtomicNum() != 6)}
            elif kind == "hs":
                want = {a.GetIdx() for a in atoms if a.GetTotalNumHs()}
            else:
                want = {a.GetIdx() for a in atoms if a.GetAtomicNum() == 6}
            if not want:
                continue
            e = self.edit(item)
            have = set(e.get(kind, []))
            e[kind] = sorted(have - want if want <= have else have | want)
            self.redraw_anchored(item)
        self.push_undo(before)

    def cleanup(self):
        """Tidy a structure that rotations made ugly. Selected atoms: lay out
        just those again, the rest stays where it is. Whole molecules: a fresh
        layout, turned (or mirrored) to sit as the old drawing did."""
        before = self.snapshot()
        for item, sel, explicit in self._targets():
            xy = self.coords(item)
            n = len(xy)
            lens = sorted(math.dist(xy[b.GetBeginAtomIdx()], xy[b.GetEndAtomIdx()])
                          for b in item.mol.GetBonds())
            L = lens[len(lens) // 2] if lens and lens[len(lens) // 2] > 1e-6 else 1.0
            m = Chem.Mol(item.mol)
            m.RemoveAllConformers()
            new = None
            if explicit and 0 < len(sel) < n:  # unit bond length, as CoordGen
                fixed = {i: Point2D(x / L, y / L) for i, (x, y) in enumerate(xy) if i not in sel}
                try:
                    rdDepictor.Compute2DCoords(m, coordMap=fixed)
                    conf = m.GetConformer()
                    new = [(conf.GetAtomPosition(i).x * L, conf.GetAtomPosition(i).y * L)
                           for i in range(n)]
                    for i in fixed:  # exactly where they were
                        new[i] = xy[i]
                except Exception:  # noqa: BLE001
                    self.message("Could not clean up only the selected atoms; "
                                 "cleaning up the whole molecule")
            if new is None:
                if len(Chem.GetMolFrags(m)) > 1:
                    layout_fragments(m)
                else:
                    rdDepictor.Compute2DCoords(m)
                conf = m.GetConformer()
                fresh = [(conf.GetAtomPosition(i).x, conf.GetAtomPosition(i).y) for i in range(n)]
                fl = sorted(math.dist(fresh[b.GetBeginAtomIdx()], fresh[b.GetEndAtomIdx()])
                            for b in m.GetBonds())
                k = L / fl[len(fl) // 2] if fl and fl[len(fl) // 2] > 1e-6 else 1.0
                new = fit_2d([(x * k, y * k) for x, y in fresh], xy) if n > 1 else xy
            centre = (sum(p[0] for p in xy) / n, sum(p[1] for p in xy) / n)
            if not self.set_coords(item, new, centre):
                continue
        self.push_undo(before)

    def reset_structure(self):
        before, merged = self.snapshot(), False
        for item, _, _ in self._targets():
            if item.key in self.state["edits"]:
                del self.state["edits"][item.key]
                merged = self._unmerge(item.key) or merged
                self.redraw_anchored(item)
                if self.on_struct:
                    self.on_struct(item)
        if merged:
            self.rebuild()
        self.push_undo(before)

    # ---- editing the structure itself (bonds, atoms, H, charges)
    def _unmerge(self, host):
        """Molecules joined into `host` come back as themselves."""
        gone = [k for k, e in self.state["edits"].items() if e.get("merged") == host]
        for k in gone:
            del self.state["edits"][k]
        return bool(gone)

    def hidden(self, key):
        """A molecule joined into another one (its own item is not drawn)."""
        e = self.state["edits"].get(key)
        if not e or "merged" not in e or key not in self.molobjs:
            return False
        host = self.state["edits"].get(e["merged"])
        hm = self.molobjs.get(e["merged"])
        return (host is not None and "struct" in host and hm is not None
                and host.get("smi") == Chem.MolToSmiles(hm)
                and e.get("smi") == Chem.MolToSmiles(self.molobjs[key]))

    def _begin(self, item):
        """(editable molecule, coordinates, edit) of a molecule as drawn now."""
        rw = Chem.RWMol(struct_mol(struct_of(item.mol)))
        try:
            Chem.Kekulize(rw, clearAromaticFlags=True)
        except Exception:  # noqa: BLE001
            pass
        for a in rw.GetAtoms():
            a.SetNoImplicit(True)
        rw.UpdatePropertyCache(strict=False)
        return rw, [list(p) for p in self.coords(item)], self.edit(item)

    def mol_for(self, key):
        """The molecule as drawn on the canvas (edited structure included,
        None while it has a valence error), else as in the editor."""
        it = self.mols.get(key)
        return it.clean if it is not None and it.base is not None else self.molobjs.get(key)

    def _commit(self, item, rw, xy, e, what):
        e["struct"] = struct_of(rw)
        e["coords"] = [[round(x, 4), round(y, 4)] for x, y in xy]
        self.set_atom_sel(None, set())
        self.redraw_anchored(item)
        if self.on_struct:
            self.on_struct(item)
        if item.bad:
            self.message("%s. Not finished: the atom%s ringed in red (%s) %s the wrong number of "
                         "bonds and H for %s charge - complete the step, e.g. change the next bond"
                         % (what, "s" if len(item.bad) > 1 else "",
                            ", ".join(item.mol.GetAtomWithIdx(i).GetSymbol() for i in item.bad),
                            "have" if len(item.bad) > 1 else "has",
                            "their" if len(item.bad) > 1 else "its"))
        else:
            self.message(what)

    @staticmethod
    def _drop_atom(rw, xy, e, i):
        """Remove atom i, keeping coordinates and per-atom marks in step."""
        rw.RemoveAtom(i)
        xy.pop(i)
        for k in ("hs", "lp", "cl"):
            if k in e:
                e[k] = [j - (j > i) for j in e[k] if j != i]

    def cycle_bond(self, item, i, j, lower=False):
        """Single -> double -> triple -> single; lower: one order less
        (a single bond stays: use the Erase tool to break it)."""
        before = self.snapshot()
        rw, xy, e = self._begin(item)
        b = rw.GetBondBetweenAtoms(i, j)
        if b is None:
            return
        memo = e.setdefault("memo", {})  # bond -> [atoms before raising it, after]
        pair = sorted((i, j))

        def state():
            return [[rw.GetAtomWithIdx(k).GetFormalCharge(), rw.GetAtomWithIdx(k).GetNumExplicitHs()]
                    for k in pair]

        def key():
            return "%d-%d-%d" % (pair[0], pair[1], int(round(b.GetBondTypeAsDouble())))

        def up():
            start = state()
            form_bond(rw, i, j)
            memo[key()] = [start, state()]

        def down():
            old, now = memo.pop(key(), None), state()
            break_bond(rw, i, j)
            if old is not None and old[1] == now:  # untouched since it was raised: exactly back
                for k, (q, h) in zip(pair, old[0]):
                    rw.GetAtomWithIdx(k).SetFormalCharge(q)
                    rw.GetAtomWithIdx(k).SetNumExplicitHs(h)
                rw.UpdatePropertyCache(strict=False)

        if lower:
            if b.GetBondTypeAsDouble() <= 1.5:
                self.message("Already a single bond: the Erase tool breaks it")
                return
            down()
            what = "Bond made %s" % ("single" if b.GetBondTypeAsDouble() < 1.5 else "double")
        elif b.GetBondTypeAsDouble() >= 3:
            down()
            down()
            what = "Bond made single"
        else:
            up()
            what = "Bond made %s" % ("double" if b.GetBondTypeAsDouble() < 2.5 else "triple")
        self._commit(item, rw, xy, e, what)
        self.push_undo(before)

    def erase(self, hit):
        """Delete what was clicked: a drawn H (it leaves as H+, its atom keeps
        the pair: O-H -> O-), an atom with its bonds, or a bond."""
        before = self.snapshot()
        kind, item, x = hit
        rw, xy, e = self._begin(item)
        if kind == "h":
            a = rw.GetAtomWithIdx(x)
            if not a.GetNumExplicitHs():
                return
            a.SetNumExplicitHs(a.GetNumExplicitHs() - 1)
            a.SetFormalCharge(a.GetFormalCharge() - 1)
            what = "H+ removed from %s" % a.GetSymbol()
        elif kind == "bond":
            i, j = x
            if rw.GetBondBetweenAtoms(i, j) is None:
                return
            while rw.GetBondBetweenAtoms(i, j) is not None:
                break_bond(rw, i, j)
            what = "Bond broken"
        else:
            if rw.GetNumAtoms() == 1:
                self.message("Delete the line in the editor to remove the whole molecule")
                return
            a = rw.GetAtomWithIdx(x)
            nbs = [(n.GetIdx(), rw.GetBondBetweenAtoms(x, n.GetIdx()).GetBondTypeAsDouble())
                   for n in a.GetNeighbors()]
            z, sym = a.GetAtomicNum(), a.GetSymbol()
            e.pop("memo", None)
            self._drop_atom(rw, xy, e, x)
            for n, order in nbs:
                lose_neighbour(rw, n - (n > x), z, order)
            what = "%s deleted" % sym
        self._commit(item, rw, xy, e, what)
        self.push_undo(before)

    def charge(self, item, i, dq, dh=0):
        """Change an atom's charge (and H: dh 1 with dq 1 adds H+)."""
        before = self.snapshot()
        rw, xy, e = self._begin(item)
        a = rw.GetAtomWithIdx(i)
        if a.GetNumExplicitHs() + dh < 0:
            return
        a.SetFormalCharge(a.GetFormalCharge() + dq)
        a.SetNumExplicitHs(a.GetNumExplicitHs() + dh)
        what = ("H+ added to %s" if dh else "Charge of %s changed") % a.GetSymbol()
        self._commit(item, rw, xy, e, what)
        self.push_undo(before)

    def join(self, a, i, b, j):
        """A bond from atom i of molecule a to atom j of molecule b (the same
        molecule, or another one, which then becomes part of a), or one order
        more if they are bonded already."""
        before = self.snapshot()
        rw, xy, e = self._begin(a)
        if b is not a:
            if b.mol is None:
                return
            rb, xyb, eb = self._begin(b)
            n = rw.GetNumAtoms()
            rw = Chem.RWMol(Chem.CombineMols(rw, rb))
            for k in range(n, rw.GetNumAtoms()):
                rw.GetAtomWithIdx(k).SetNoImplicit(True)
            ax, ay, sc = a.map
            moved = []
            for k in range(len(xyb)):  # where b's atoms are now, in a's coordinates
                p = a.mapFromScene(b.mapToScene(QPointF(*b.atoms[k])))
                moved.append([(p.x() - ax) / sc, (ay - p.y()) / sc])
            # slide b so that the new bond has the usual length, pointing the way it was drawn
            ls = sorted(math.dist(xy[bd.GetBeginAtomIdx()], xy[bd.GetEndAtomIdx()])
                        for bd in a.mol.GetBonds()) or [1.5]
            L = ls[len(ls) // 2]
            dx, dy = moved[j][0] - xy[i][0], moved[j][1] - xy[i][1]
            d = math.hypot(dx, dy) or 1.0
            tx, ty = xy[i][0] + dx / d * L - moved[j][0], xy[i][1] + dy / d * L - moved[j][1]
            xy.extend([x + tx, y + ty] for x, y in moved)
            for k in ("hs", "lp", "cl"):
                if eb.get(k):
                    e[k] = sorted(set(e.get(k, [])) | {x + n for x in eb[k]})
            self.state["edits"][b.key] = {"smi": b.can, "merged": a.key}
            j += n
        rw.UpdatePropertyCache(strict=False)
        if not form_bond(rw, i, j):
            self.message("Already a triple bond")
            return
        self._commit(a, rw, xy, e, "Bond made" if b is a else "%s joined to %s" % (b.key, a.key))
        if b is not a:
            self.rebuild()
        self.push_undo(before)

    def struct_hit(self, sp):
        """What a structure tool clicked: ("h", item, atom it is on),
        ("atom", item, index), ("bond", item, (i, j)) or None."""
        best = None
        area = QRectF(sp.x() - 8, sp.y() - 8, 16, 16)
        for it in self.scene().items(area):
            if not isinstance(it, MolItem) or it.mol is None:
                continue
            lp = it.mapFromScene(sp)
            for x, y, i in it.hpos:
                d = math.hypot(x - lp.x(), y - lp.y())
                if d <= 5.0 and (best is None or d < best[0]):
                    best = (d, "h", it, i)
            for i, (x, y) in enumerate(it.atoms):
                d = math.hypot(x - lp.x(), y - lp.y())
                if d <= 6.0 and (best is None or d < best[0]):
                    best = (d, "atom", it, i)
            if best is not None:
                continue
            for bd in it.mol.GetBonds():
                i, j = bd.GetBeginAtomIdx(), bd.GetEndAtomIdx()
                if max(i, j) >= len(it.atoms):
                    continue
                (x1, y1), (x2, y2) = it.atoms[i], it.atoms[j]
                L2 = (x2 - x1) ** 2 + (y2 - y1) ** 2 or 1e-9
                t = max(0.0, min(1.0, ((lp.x() - x1) * (x2 - x1) + (lp.y() - y1) * (y2 - y1)) / L2))
                d = math.hypot(x1 + t * (x2 - x1) - lp.x(), y1 + t * (y2 - y1) - lp.y())
                if d <= 4.0 and (best is None or d + 6.0 < best[0]):
                    best = (d + 6.0, "bond", it, (i, j))  # atoms and H win when close
        return best[1:] if best else None

    def shift_arrow(self, m, dx, dy):
        for k in ("a", "b"):
            if "pos" in m[k]:
                m[k]["pos"] = [_r1(m[k]["pos"][0] + dx), _r1(m[k]["pos"][1] + dy)]

    # ---- tools
    def set_tool(self, tool):
        if tool != "atoms" and self.atom_sel[1]:
            self.set_atom_sel(None, set())
        self.tool = tool
        self.setDragMode(QGraphicsView.RubberBandDrag if tool == "select"
                         else QGraphicsView.NoDrag)
        self.viewport().setCursor(Qt.ArrowCursor if tool == "select"
                                  else Qt.IBeamCursor if tool == "text" else Qt.CrossCursor)

    # ---- atom tool
    def atom_at(self, sp, radius=7.0):
        """(molecule item, atom index) nearest to scene point sp, or None."""
        best = None
        area = QRectF(sp.x() - radius, sp.y() - radius, 2 * radius, 2 * radius)
        for it in self.scene().items(area):
            if isinstance(it, MolItem) and it.mol is not None:
                lp = it.mapFromScene(sp)
                for i, (x, y) in enumerate(it.atoms):
                    d = math.hypot(x - lp.x(), y - lp.y())
                    if d <= radius and (best is None or d < best[2]):
                        best = (it, i, d)
        return best[:2] if best else None

    def set_atom_sel(self, key, sel):
        old = self.atom_sel[0]
        self.atom_sel = (key if sel else None, set(sel))
        for k in {old, key}:
            if k in self.mols:
                self.mols[k].update()
        if self.on_atoms:
            self.on_atoms()

    def _atoms_press(self, ev, sp):
        shift = bool(ev.modifiers() & Qt.ShiftModifier)
        hit = self.atom_at(sp)
        key, sel = self.atom_sel
        if hit and hit[0].key == key and hit[1] in sel and not shift:  # turn the selection
            it = hit[0]
            centre, _ = self._centre(it, sel)
            cs = it.mapToScene(it.to_local(*centre))
            self._rot = {"item": it, "sel": set(sel), "xy": self.coords(it), "centre": centre,
                         "grab": hit[1],
                         "cs": cs, "a0": math.atan2(sp.y() - cs.y(), sp.x() - cs.x()),
                         "before": self.snapshot(), "deg": 0.0}
            return
        rect = QGraphicsRectItem(QRectF(sp, sp))
        rect.setPen(QPen(_BLUE, 0, Qt.DashLine))
        rect.setZValue(10)
        self.scene().addItem(rect)
        self._band = {"start": sp, "shift": shift, "hit": hit, "rect": rect}

    def _atoms_move(self, ev, sp):
        if self._rot is not None:
            r = self._rot
            a = math.atan2(sp.y() - r["cs"].y(), sp.x() - r["cs"].x())
            deg = -math.degrees(a - r["a0"])  # the scene's y points down
            deg = (deg + 180.0) % 360.0 - 180.0
            g, c = r["xy"][r["grab"]], r["centre"]
            if ev.modifiers() & Qt.ControlModifier and math.dist(g, c) > 1e-6:
                # the dragged atom straight right, up, left or below the pivot
                t0 = math.degrees(math.atan2(g[1] - c[1], g[0] - c[0]))
                deg = round((t0 + deg) / 90.0) * 90.0 - t0
            elif ev.modifiers() & Qt.ShiftModifier:
                deg = round(deg / 15.0) * 15.0
            if abs(deg - r["deg"]) > 0.2:
                r["deg"] = deg
                self.set_coords(r["item"], self._rotated(r["xy"], r["sel"], r["centre"], deg),
                                r["centre"], check=False)
                self.message("Rotating by %.0f degrees (Shift: 15 degree steps, "
                             "Ctrl: horizontal/vertical)" % deg)
        elif self._band is not None:
            self._band["rect"].setRect(QRectF(self._band["start"], sp).normalized())

    def _atoms_release(self, ev, sp):
        if self._rot is not None:
            r, self._rot = self._rot, None
            if r["deg"]:
                xy = self._rotated(r["xy"], r["sel"], r["centre"], r["deg"])
                if self.set_coords(r["item"], xy, r["centre"], check=True):
                    self.push_undo(r["before"])
                else:  # would misdraw E/Z: put it back as it was
                    self.state = json.loads(r["before"])
                    self.rebuild()
            return
        if self._band is None:
            return
        b, self._band = self._band, None
        self.scene().removeItem(b["rect"])
        rect = QRectF(b["start"], sp).normalized()
        key, sel = self.atom_sel
        if rect.width() < 4 and rect.height() < 4:  # a click
            if b["hit"]:
                it, i = b["hit"]
                self.set_atom_sel(it.key, (set(sel) ^ {i}) if b["shift"] and key == it.key else {i})
            elif not b["shift"]:
                self.set_atom_sel(None, set())
            return
        found = {}
        for it in self.mols.values():
            if it.mol is not None:
                inside = {i for i, (x, y) in enumerate(it.atoms)
                          if rect.contains(it.mapToScene(QPointF(x, y)))}
                if inside:
                    found[it.key] = inside
        if not found:
            if not b["shift"]:
                self.set_atom_sel(None, set())
            return
        k = max(found, key=lambda kk: len(found[kk]))  # atoms of one molecule only
        self.set_atom_sel(k, found[k] | (set(sel) if b["shift"] and key == k else set()))

    def _top(self, pos, cls):
        return next((it for it in self.scene().items(pos) if isinstance(it, cls)), None)

    def mousePressEvent(self, ev):
        sp = self.mapToScene(ev.position().toPoint())
        if ev.button() == Qt.LeftButton and self.tool == "atoms":
            self._atoms_press(ev, sp)
            return
        if ev.button() in (Qt.LeftButton, Qt.RightButton) and self.tool in STRUCT_TOOLS:
            self._struct_press(sp, ev.button() == Qt.RightButton
                               or bool(ev.modifiers() & Qt.ShiftModifier))
            return
        if ev.button() == Qt.LeftButton and self.tool not in ("select", "text"):
            self._before = self.snapshot()
            m = {"kind": self.tool, "a": self.attach(sp, None, self.tool),
                 "b": {"pos": [_r1(sp.x()), _r1(sp.y())]}, "above": [], "below": []}
            if self.tool in CURVED:
                m["ctrl"] = [0.5, -0.4]
            self._new = ArrowItem(self, m)
            self._start = (sp.x(), sp.y())
            self.scene().addItem(self._new)
            return
        if ev.button() == Qt.LeftButton and self.tool == "text":
            it = self._top(sp, TextItem)
            self.edit_text(it) if it else self.add_text(sp)
            return
        self._before = self.snapshot()
        super().mousePressEvent(ev)
        under = self.itemAt(ev.position().toPoint())  # Ctrl+press selects only on release
        self._origins = {it: it.pos() for it in self.scene().selectedItems() + [under]
                         if it is not None and it.flags() & QGraphicsItem.ItemIsMovable}

    def locked(self, item, value):
        """Position of an item being dragged: on one axis while Ctrl is held."""
        o = self._origins.get(item)
        if o is None or not ((self._mods | QApplication.keyboardModifiers()) & Qt.ControlModifier):
            return value
        return axis_lock(o, value)

    def mouseMoveEvent(self, ev):
        self._mods = ev.modifiers()  # for locked(), during Qt's own item dragging
        if self.tool == "atoms" and (self._rot is not None or self._band is not None):
            self._atoms_move(ev, self.mapToScene(ev.position().toPoint()))
            return
        if self._bondline is not None:
            sp = self.mapToScene(ev.position().toPoint())
            ln = self._bondline["line"]
            ln.setLine(ln.line().x1(), ln.line().y1(), sp.x(), sp.y())
            return
        if self._new is not None:
            sp = self.mapToScene(ev.position().toPoint())
            q = snap_mods(self._start, (sp.x(), sp.y()), ev.modifiers())
            self._new.m["b"] = {"pos": [_r1(q[0]), _r1(q[1])]}
            self._new.refresh()
            return
        super().mouseMoveEvent(ev)

    def mouseReleaseEvent(self, ev):
        if self.tool == "atoms" and (self._rot is not None or self._band is not None):
            self._atoms_release(ev, self.mapToScene(ev.position().toPoint()))
            return
        if self._bondline is not None:
            self._struct_release(self.mapToScene(ev.position().toPoint()))
            return
        if self._new is not None:
            a, self._new = self._new, None
            end = a.m["b"]["pos"]
            if math.hypot(end[0] - self._start[0], end[1] - self._start[1]) < 6:
                self.scene().removeItem(a)  # a click, not a drag
                return
            a.m["b"] = self.attach(QPointF(*end), a.m["a"], a.m["kind"])
            a.refresh()
            if a.m["kind"] not in CURVED and "key" in a.m["a"] and "key" in a.m["b"]:
                self.make_room(a)
            self.state["arrows"].append(a.m)
            self.arrows.append(a)
            self.push_undo(self._before)
            return
        super().mouseReleaseEvent(ev)
        self._origins = {}
        self.push_undo(self._before)
        self._before = None

    def _struct_press(self, sp, lower=False):
        hit = self.struct_hit(sp)
        if hit is None:
            self.message({"bond": "Bond tool: click a bond to change its order, or drag from "
                                  "an atom to another atom (also of another molecule) to join them",
                          "erase": "Erase tool: click an atom, a bond, or a drawn H "
                                   "(show the H first with the Hydrogens button)"}.get(
                                       self.tool, "Click an atom"))
            return
        kind, item, x = hit
        if self.tool == "bond":
            if kind == "bond":
                self.cycle_bond(item, *x, lower=lower)
            elif kind == "atom":
                p = item.mapToScene(QPointF(*item.atoms[x]))
                line = QGraphicsLineItem(p.x(), p.y(), p.x(), p.y())
                line.setPen(QPen(_BLUE, 0, Qt.DashLine))
                line.setZValue(10)
                self.scene().addItem(line)
                self._bondline = {"item": item, "i": x, "line": line}
        elif self.tool == "erase":
            self.erase(hit)
        else:
            if kind == "bond":
                self.message("Click an atom")
                return
            dq, dh = {"plus": (1, 0), "minus": (-1, 0), "proton": (1, 1)}[self.tool]
            self.charge(item, x, dq, dh)

    def _struct_release(self, sp):
        b, self._bondline = self._bondline, None
        self.scene().removeItem(b["line"])
        hit = self.struct_hit(sp)
        if hit is None or hit[0] == "bond" or (hit[1] is b["item"] and hit[2] == b["i"]):
            self.message("Drag from one atom to another to join them with a bond")
            return
        self.join(b["item"], b["i"], hit[1], hit[2])

    def mouseDoubleClickEvent(self, ev):
        sp = self.mapToScene(ev.position().toPoint())
        a, t = self._top(sp, ArrowItem), self._top(sp, TextItem)
        if self.tool == "atoms":  # the whole molecule
            hit = self.atom_at(sp)
            if hit:
                self.set_atom_sel(hit[0].key, set(range(hit[0].mol.GetNumAtoms())))
            return
        if self.tool == "select" and t is not None:
            self.edit_text(t)
        elif self.tool == "select" and a is not None:
            self.edit_arrow(a)
        else:
            super().mouseDoubleClickEvent(ev)

    def wheelEvent(self, ev):
        if ev.modifiers() & Qt.ControlModifier:
            f = 1.15 ** (ev.angleDelta().y() / 120.0)
            self.scale(f, f)
        else:
            super().wheelEvent(ev)

    def keyPressEvent(self, ev):
        k = ev.key()
        if self.on_type and self.on_type(ev):  # typing meant for the text being edited
            return
        if k in (Qt.Key_Delete, Qt.Key_Backspace):
            self.delete_selected()
        elif k == Qt.Key_Escape:
            self.scene().clearSelection()
            self.set_tool("select")
            if self.on_tool:
                self.on_tool("select")
        elif self.tool == "atoms" and k in (Qt.Key_Left, Qt.Key_Right):
            step = 1.0 if ev.modifiers() & Qt.ShiftModifier else 15.0
            self.rotate_by(step if k == Qt.Key_Left else -step)
        elif k in (Qt.Key_Left, Qt.Key_Right, Qt.Key_Up, Qt.Key_Down):
            step = 10.0 if ev.modifiers() & Qt.ShiftModifier else 1.0
            d = {Qt.Key_Left: (-step, 0), Qt.Key_Right: (step, 0),
                 Qt.Key_Up: (0, -step), Qt.Key_Down: (0, step)}[k]
            self.nudge(*d)
        else:
            super().keyPressEvent(ev)

    # ---- editing
    def duplicate(self, names, dx, dy):
        """Copy the canvas part of a duplication: names {old key: new key} of
        the molecules copied (their new editor lines are added by the caller).
        Their edits, position and attached texts are copied; selected arrows
        and texts too, re-attached to the copies where both were copied."""
        for old, new in names.items():
            e = self.state["edits"].get(old)
            if e is not None and "merged" not in e:
                self.state["edits"][new] = json.loads(json.dumps(e))
            it = self.mols[old]
            self.state["pos"][new] = [_r1(it.x() + dx), _r1(it.y() + dy)]
        sel = self.scene().selectedItems()
        texts = [t for t in self.texts if t.isSelected() or t.m.get("mol") in names]
        for t in texts:
            m = json.loads(json.dumps(t.m))
            m["pos"] = [_r1(m["pos"][0] + dx), _r1(m["pos"][1] + dy)]
            if m.get("mol") in names:
                m["mol"] = names[m["mol"]]
            else:
                for k in ("mol", "off", "tag"):
                    m.pop(k, None)
            self.state["texts"].append(m)
        for a in [x for x in sel if isinstance(x, ArrowItem)]:
            m = json.loads(json.dumps(a.m))
            for k in ("a", "b"):
                if m[k].get("key") in names:
                    m[k]["key"] = names[m[k]["key"]]
                    m[k].pop("last", None)
                else:
                    p = self.endpoint(a.m[k])[0]
                    m[k] = {"pos": [_r1(p[0] + dx), _r1(p[1] + dy)]}
            self.state["arrows"].append(m)
        return len(texts) + sum(isinstance(x, ArrowItem) for x in sel)

    def nudge(self, dx, dy):
        before = self.snapshot()
        for it in self.scene().selectedItems():
            if isinstance(it, ArrowItem):
                self.shift_arrow(it.m, dx, dy)
                it.refresh()
            elif not self.attached(it):
                it.moveBy(dx, dy)
        self.push_undo(before)

    def delete_selected(self):
        key, sel = self.atom_sel
        if key in self.mols and sel:  # atoms selected with the atom tool: delete them
            before, n0, item = self.snapshot(), len(self.undo_stack), self.mols[key]
            for i in sorted(sel, reverse=True):
                if self.mols.get(key) is item and item.mol.GetNumAtoms() > 1:
                    self.erase(("atom", item, i))
            self.undo_stack = self.undo_stack[:n0]
            self.push_undo(before)
            return
        before, mols = self.snapshot(), 0
        for it in self.scene().selectedItems():
            if isinstance(it, ArrowItem):
                self.state["arrows"].remove(it.m)
                self.arrows.remove(it)
            elif isinstance(it, TextItem):
                self.state["texts"].remove(it.m)
                self.texts.remove(it)
            else:
                mols += 1
                continue
            self.scene().removeItem(it)
        if mols:
            self.message("Molecules come from the editor: delete their line there")
        self.push_undo(before)

    def align(self, axis):
        """Line up the selected molecules/texts on their mean centre:
        axis 'h' = same height (a row), 'v' = same x (a column)."""
        its = [it for it in self.scene().selectedItems()
               if not isinstance(it, ArrowItem) and not self.attached(it)]
        if len(its) < 2:
            self.message("Select two or more molecules to align")
            return
        before = self.snapshot()
        cs = [it.sceneBoundingRect().center() for it in its]
        if axis == "h":
            y = sum(c.y() for c in cs) / len(cs)
            for it, c in zip(its, cs):
                it.moveBy(0, y - c.y())
        else:
            x = sum(c.x() for c in cs) / len(cs)
            for it, c in zip(its, cs):
                it.moveBy(x - c.x(), 0)
        self.push_undo(before)

    def _only(self, it):
        self.scene().clearSelection()
        it.setSelected(True)

    def edit_arrow(self, a):
        """Select the arrow and put the cursor in its conditions (property bar)."""
        self._only(a)
        if self.on_edit:
            self.on_edit("arrow")

    def add_text(self, pos):
        """A new, empty text at pos, edited in the property bar; it is dropped
        again if it stays empty."""
        self.scene().clearSelection()  # finishes the text being edited, if any
        self.pending_before = self.snapshot()
        m = {"text": "", "pos": [_r1(pos.x()), _r1(pos.y())]}
        self.state["texts"].append(m)
        it = TextItem(self, m)
        self.scene().addItem(it)
        self.texts.append(it)
        self.edit_text(it)

    def edit_text(self, it):
        self._only(it)
        if self.on_edit:
            self.on_edit("text")

    def remove_text(self, it):
        if it.m in self.state["texts"]:
            self.state["texts"].remove(it.m)
        if it in self.texts:
            self.texts.remove(it)
        if it.scene() is not None:
            self.scene().removeItem(it)

    # ---- output
    def append_text(self, t):
        """Add t to the one selected canvas text; False if there is none."""
        sel = [it for it in self.scene().selectedItems() if isinstance(it, TextItem)]
        if len(sel) != 1:
            return False
        before = self.snapshot()
        sel[0].m["text"] += t
        sel[0].refresh()
        self.push_undo(before)
        return True

    def export_svg(self, selected_only=False):
        """The canvas (or the selection) as one SVG, or None if empty."""
        its = list(self.mols.values()) + self.arrows + self.texts
        if selected_only:
            its = [it for it in its if it.isSelected()]
        if not its:
            return None
        rect = QRectF()
        for it in its:
            rect = rect.united(it.box if isinstance(it, ArrowItem) else it.sceneBoundingRect())
        rect = rect.adjusted(-4, -4, 4, 4)
        els = []
        for it in sorted(its, key=lambda i: i.zValue()):
            els.extend(it.svg_elements())
        return wrap_svg(els, (rect.x(), rect.y(), rect.width(), rect.height()), True)


def _icon(elements, text=None, size=20):
    svg = wrap_svg([e.replace('stroke-width="0.9"', 'stroke-width="1.6"') for e in elements]
                   + ([text_svg(text, 16, 16 + size * 0.36, size)] if text else []), (0, 0, 32, 32))
    pm = QPixmap(64, 64)
    pm.fill(Qt.transparent)
    p = QPainter(pm)
    QSvgRenderer(qt_svg(svg)).render(p, QRectF(0, 0, 64, 64))
    p.end()
    return QIcon(pm)


def _arc_icon(ccw):
    """Round arrow: counterclockwise (ccw) or clockwise on screen."""
    cx, cy, r = 16.0, 17.0, 10.0
    a0, a1 = (math.radians(40), math.radians(-220)) if ccw else (math.radians(140), math.radians(400))
    pts = [(cx + r * math.cos(a0 + (a1 - a0) * k / 24), cy + r * math.sin(a0 + (a1 - a0) * k / 24))
           for k in range(25)]
    t = a1
    u = (math.sin(t), -math.cos(t)) if ccw else (-math.sin(t), math.cos(t))
    return _icon(['<polyline points="%s" %s/>' % (" ".join("%.1f,%.1f" % q for q in pts[:-2]), _STROKE),
                  _head(pts[-1], u, length=8.0, width=4.0)], "15", 9)


SYMBOLS = [
    ("°", "degree, as in 80 °C"), ("°C", "degrees Celsius"), ("±", "plus-minus"),
    ("×", "times"), ("·", "middle dot (hydrates: CuSO4·5H2O)"), ("→", "arrow"),
    ("⇌", "equilibrium"), ("Δ", "Delta: heat"), ("‡", "double dagger: transition state"),
    ("hν", "light"), ("•", "radical dot"), ("⊕", "positive charge"), ("⊖", "negative charge"),
    ("δ+", "partial positive charge"), ("δ−", "partial negative charge"), ("≈", "approximately"),
    ("≤", "less or equal"), ("≥", "greater or equal"), ("α", "alpha"), ("β", "beta"),
    ("γ", "gamma"), ("δ", "delta"), ("ε", "epsilon"), ("λ", "lambda"), ("μ", "mu"),
    ("ν", "nu"), ("π", "pi"), ("σ", "sigma"), ("Å", "Angstrom"), ("‰", "per mille"),
]


class SymbolBar(QWidget):
    """Row of common symbols. A click types the symbol at the cursor of the
    text field being edited (the buttons never take the focus). With the
    canvas focused, it is added to the selected text on the canvas."""

    def __init__(self, canvas=None, message=None):
        super().__init__()
        self.canvas, self.message = canvas, message or (lambda t: None)
        lay = QHBoxLayout(self)
        lay.setContentsMargins(2, 0, 2, 0)
        lay.setSpacing(0)
        lab = QLabel("Symbols ")
        lab.setStyleSheet("color: #666;")
        lay.addWidget(lab)
        for sym, tip in SYMBOLS:
            b = QToolButton()
            b.setText(sym)
            b.setToolTip(tip + "  (inserted at the cursor)")
            b.setFocusPolicy(Qt.NoFocus)
            b.setAutoRaise(True)
            b.setMinimumWidth(26)
            b.clicked.connect(lambda _=False, t=sym: self.insert(t))
            lay.addWidget(b)
        lay.addStretch(1)

    def insert(self, t):
        w = QApplication.focusWidget()
        if isinstance(w, QLineEdit) and w.window() is self.window():
            w.insert(t)
        elif isinstance(w, QPlainTextEdit) and w.window() is self.window():
            w.insertPlainText(t)
        elif self.canvas is not None and self.canvas.append_text(t):
            pass
        else:
            self.message("Click into a text field first (or select a text on the canvas)")


class PropertyBar(QWidget):
    """Edits the selection in the window itself, no dialogs: an arrow's type
    and conditions, a text, or the angle to rotate atoms or molecules by.
    Changes show on the canvas while typing."""

    def __init__(self, view):
        super().__init__()
        self.v = view
        self.arrow = self.titem = None
        self._before, self._loading, self._busy = None, False, False
        lay = QHBoxLayout(self)
        lay.setContentsMargins(4, 2, 4, 2)

        def group(*widgets):
            g = QWidget()
            gl = QHBoxLayout(g)
            gl.setContentsMargins(0, 0, 0, 0)
            for w, stretch in widgets:
                gl.addWidget(w, stretch)
            lay.addWidget(g, 1)
            return g

        self.kind = QComboBox()
        for k, label in ARROW_KINDS:
            self.kind.addItem(label, k)
        self.above = QLineEdit()
        self.above.setPlaceholderText("above (right of a vertical arrow), e.g. H_2 ; Pd/C ; @SMILES")
        self.below = QLineEdit()
        self.below.setPlaceholderText("below (left), e.g. MeOH ; 80 °C")
        self.g_arrow = group((QLabel("Arrow"), 0), (self.kind, 0), (QLabel("Above"), 0),
                             (self.above, 1), (QLabel("Below"), 0), (self.below, 1))
        self.text = QLineEdit()
        self.text.setPlaceholderText("type the text: _2 subscript, ^+ superscript, | new line; "
                                     "Enter when done")
        self.g_text = group((QLabel("Text"), 0), (self.text, 1))
        self.angle = QDoubleSpinBox()
        self.angle.setRange(-360.0, 360.0)
        self.angle.setDecimals(1)
        self.angle.setValue(90.0)
        self.angle.setSuffix(" °")
        self.angle.setToolTip("Counterclockwise; negative = clockwise")
        b_rot, b_clean, b_reset = QPushButton("Rotate"), QPushButton("Clean up"), QPushButton("Reset")
        b_rot.clicked.connect(lambda: self.v.rotate_by(self.angle.value()))
        self.angle.lineEdit().returnPressed.connect(lambda: self.v.rotate_by(self.angle.value()))
        b_clean.clicked.connect(self.v.cleanup)
        b_clean.setToolTip("Tidy the selected atoms (the rest stays), or redraw whole "
                           "molecules cleanly in their present orientation")
        b_reset.clicked.connect(self.v.reset_structure)
        b_reset.setToolTip("Remove all rotations, flips, lone pairs, H and C labels")
        self.g_struct = group((QLabel("Rotate by"), 0), (self.angle, 0), (b_rot, 0),
                              (b_clean, 0), (b_reset, 0), (QWidget(), 1))
        self.hint = QLabel("Select an arrow or a text to edit it here, molecules or atoms to "
                           "rotate them.   Ctrl: horizontal/vertical, Shift: 15° steps")
        self.hint.setStyleSheet("color: #777;")
        lay.addWidget(self.hint, 1)

        self.kind.currentIndexChanged.connect(self._kind)
        for e in (self.above, self.below):
            e.textChanged.connect(self._labels)
            e.editingFinished.connect(self._commit)
            e.returnPressed.connect(self.v.setFocus)
        self.text.textChanged.connect(self._text)
        self.text.editingFinished.connect(self._text_done)
        self.text.returnPressed.connect(self.v.setFocus)
        view.scene().selectionChanged.connect(self.refresh)
        view.on_atoms = self.refresh
        view.on_edit = self.focus_field
        view.on_type = self._type_into
        self.refresh()

    def refresh(self):
        if self._loading or self._busy:
            return
        try:
            sel = self.v.scene().selectedItems()
        except RuntimeError:  # closing down
            return
        texts = [it for it in sel if isinstance(it, TextItem)]
        if self.titem is not None and self.titem not in texts:
            self._text_done()  # finish the text that was being edited
            sel = self.v.scene().selectedItems()
            texts = [it for it in sel if isinstance(it, TextItem)]
        arrows = [it for it in sel if isinstance(it, ArrowItem)]
        prev = (self.arrow, self.titem)
        self.arrow = arrows[0] if len(sel) == 1 and arrows else None
        self.titem = texts[0] if len(sel) == 1 and texts else None
        struct = bool(self.v.atom_sel[1]) or any(
            isinstance(it, MolItem) and it.mol is not None for it in sel)
        self._loading = True
        if self.arrow is not None:
            m = self.arrow.m
            self.kind.setCurrentIndex([k for k, _ in ARROW_KINDS].index(m["kind"]))
            self.above.setText("; ".join(m.get("above", [])))
            self.below.setText("; ".join(m.get("below", [])))
            curved = m["kind"] in CURVED
            self.above.setEnabled(not curved)
            self.below.setEnabled(not curved)
        if self.titem is not None:
            self.text.setText(self.titem.m["text"].replace("\n", " | "))
        self._loading = False
        self.g_arrow.setVisible(self.arrow is not None)
        self.g_text.setVisible(self.titem is not None)
        self.g_struct.setVisible(struct and self.arrow is None and self.titem is None)
        self.hint.setVisible(not (self.arrow or self.titem or struct))
        if self.titem is not None and self.v.pending_before is not None:
            self._before = self.v.pending_before  # a new text: undo to before it existed
            self.v.pending_before = None
        elif (self.arrow, self.titem) != prev or self._before is None:
            self._before = self.v.snapshot()  # undo point for edits of a newly selected item

    def focus_field(self, which):
        self.refresh()
        w = {"arrow": self.above, "text": self.text, "angle": self.angle}[which]
        w.setFocus(Qt.OtherFocusReason)
        # Called from the canvas's mouse press: on some Windows systems (pen,
        # touch, touchpad, input methods) the canvas takes the focus back once
        # the click is done, and the typing goes nowhere. Focus again after it.
        QTimer.singleShot(0, lambda: self._refocus(which, w))
        if which == "angle":
            self.angle.selectAll()
        elif which == "arrow":
            self.above.selectAll()

    def _refocus(self, which, w):
        try:
            if w.isVisible() and not w.hasFocus() and (
                    which != "text" or self.titem is not None):
                w.setFocus(Qt.OtherFocusReason)
        except RuntimeError:  # closing down
            pass

    def _type_into(self, ev):
        """A key pressed on the canvas while a text is being edited (the focus
        did not reach the text field): send it to the field. Backspace and
        Delete still delete the selected text unless the Text tool is on."""
        if self.titem is None or not self.g_text.isVisible():
            return False
        k, t = ev.key(), ev.text()
        typing = bool(t) and t.isprintable() and not (
            ev.modifiers() & (Qt.ControlModifier | Qt.AltModifier | Qt.MetaModifier))
        if not (typing or (self.v.tool == "text" and k in (
                Qt.Key_Backspace, Qt.Key_Delete, Qt.Key_Return, Qt.Key_Enter))):
            return False
        self.text.setFocus(Qt.OtherFocusReason)
        QApplication.sendEvent(self.text, ev)
        return True

    def _commit(self):
        if self._before is not None:
            self.v.push_undo(self._before)
        self._before = self.v.snapshot()

    def _kind(self):
        if self._loading or self.arrow is None:
            return
        m = self.arrow.m
        m["kind"] = self.kind.currentData()
        if m["kind"] in CURVED:
            m.setdefault("ctrl", [0.5, -0.4])
        self.above.setEnabled(m["kind"] not in CURVED)
        self.below.setEnabled(m["kind"] not in CURVED)
        self.arrow.refresh()
        self._commit()

    def _labels(self):
        if self._loading or self.arrow is None:
            return
        for key, e in (("above", self.above), ("below", self.below)):
            self.arrow.m[key] = [t.strip() for t in e.text().split(";") if t.strip()]
        self.arrow.refresh()

    def _text(self, t):
        if self._loading or self.titem is None:
            return
        if "|" in t:  # | starts a new line (\| is a |; not inside l"...")
            t = "\n".join(p.strip() for p in split_bar(t))
        self.titem.m["text"] = t
        self.titem.refresh()

    def _text_done(self):
        if self._busy or self.titem is None:
            return
        win = self.text.window()
        if win.focusWidget() is self.text and not win.isActiveWindow():
            return  # the window lost the focus for a moment (Windows): still editing
        if QApplication.focusWidget() is self.v and self.titem.isSelected():
            # The canvas took the focus back right after the click that made
            # the text (Windows): keep it; it is finished when deselected.
            return
        self._busy = True
        it = self.titem
        if not it.m["text"].strip():  # an empty text is not kept
            self.titem = None
            self.v.remove_text(it)
        else:
            it.m["text"] = "\n".join(p.strip() for p in it.m["text"].strip().split("\n") if p.strip())
            it.refresh()
        self._commit()
        self._busy = False


def split_bar(t):
    """Split property-bar text at | (not \\| and not inside l"...")."""
    parts, cur, pos = [], "", 0
    for m in _LATEX.finditer(t):
        chunk = re.split(r"(?<!\\)\|", t[pos:m.start()])
        cur += chunk[0]
        for c in chunk[1:]:
            parts.append(cur)
            cur = c
        cur += m.group(0)
        pos = m.end()
    chunk = re.split(r"(?<!\\)\|", t[pos:])
    cur += chunk[0]
    for c in chunk[1:]:
        parts.append(cur)
        cur = c
    return parts + [cur]


class CanvasPanel(QWidget):
    """Canvas with a ChemDraw-like two-column tool palette on its right."""

    def __init__(self, entry_fn=None, message=None):
        super().__init__()
        self.view = CanvasView(entry_fn, message)
        self.view.on_tool = self.select_tool
        self.group, self.actions = QActionGroup(self), {}
        self.group.setExclusive(True)
        box = '<rect x="%d" y="%d" width="%d" height="%d" fill="none" stroke="#000000" stroke-width="1.4"/>'
        dash = '<line x1="%d" y1="%d" x2="%d" y2="%d" stroke="#2a7de1" stroke-width="1.4" stroke-dasharray="3,2"/>'
        dot = '<circle cx="%.1f" cy="%.1f" r="%.1f" fill="%s"/>'
        tools = [
            ("select", "Select and move (Esc). Drag a box to select several; hold Ctrl\n"
                       "to move only horizontally or vertically. Drag arrow ends to\n"
                       "re-attach them, the middle handle to bend",
             _icon(['<polygon points="10,4 10,26 15.5,21 19.5,29.5 23,28 19,19.5 26,19.5" '
                    'fill="#000000"/>'])),
            ("atoms", "Atom select: click atoms (Shift adds), drag a box, double-click for the\n"
                      "whole molecule. Drag a selected atom to rotate the selection about the\n"
                      "atom it hangs on (Shift: 15 degree steps; Ctrl: that atom exactly\n"
                      "level with or above/below the pivot); Left/Right keys turn by 15",
             _icon(['<polyline points="3,22 10,14 17,22 24,14 30,20" %s/>' % _STROKE,
                    '<rect x="13" y="9" width="17" height="16" fill="none" stroke="#2a7de1" '
                    'stroke-width="1.4" stroke-dasharray="3,2"/>',
                    dot % (17, 22, 3.2, "#2a7de1"), dot % (24, 14, 3.2, "#2a7de1")])),
        ]
        for kind, label in ARROW_KINDS:
            if kind in CURVED:
                els = arrow_elements(kind, (5.0, 23.0), (27.0, 23.0), (0.5, -0.75))
            else:
                els = arrow_elements(kind, (3.0, 16.0), (29.0, 16.0))
            tools.append((kind, label + ": drag from molecule to molecule to connect them.\n"
                          "Ctrl: horizontal or vertical, Shift: 15 degree steps. Select it\n"
                          "(or double-click it) to type its conditions in the bar above",
                          _icon(els)))
        tools.append(("text", "Text: click and type (in the bar above the canvas), e.g. + or H_2O",
                      _icon([], "T")))
        buttons = []
        for key, tip, icon in tools:
            act = QAction(icon, tip.split(":")[0].split(" (")[0], self)
            act.setToolTip(tip)
            act.setCheckable(True)
            act.triggered.connect(lambda _=False, k=key: self.view.set_tool(k))
            self.group.addAction(act)
            self.actions[key] = act
            buttons.append(act)
        self.actions["select"].setChecked(True)
        ring = '<circle cx="16" cy="16" r="10" fill="none" stroke="#000000" stroke-width="1.6"/>'
        bar = '<line x1="%d" y1="%d" x2="%d" y2="%d" stroke="#000000" stroke-width="2"/>'
        struct_tools = [
            ("bond", "Bond: click a bond to make it double, triple, then single again;\n"
                     "Shift+click (or right-click) makes it one order lower (C=O to C-O);\n"
                     "drag from an atom to another atom to join them with a bond (an atom\n"
                     "of another molecule joins that molecule to this one). Charges follow\n"
                     "the electrons: HO- + C=O gives HO-C-O- once the C=O is made single",
             _icon(['<line x1="4" y1="21" x2="26" y2="9" %s/>' % _STROKE,
                    '<line x1="7" y1="26" x2="29" y2="14" %s/>' % _STROKE])),
            ("erase", "Erase: click an atom or a bond to delete it, or a drawn H to take it\n"
                      "off as H+ (O-H gives O-; show H with the Hydrogens button first).\n"
                      "Del deletes the atoms selected with the Atom select tool",
             _icon(['<polygon points="4,20 15,8 28,19 18,29 11,29" fill="#f3b3c0" '
                    'stroke="#000000" stroke-width="1.4"/>',
                    '<line x1="9" y1="14" x2="22" y2="25" stroke="#000000" stroke-width="1.4"/>'])),
            ("plus", "Positive charge: click an atom to add +1 to its charge",
             _icon([ring, bar % (10, 16, 22, 16), bar % (16, 10, 16, 22)])),
            ("minus", "Negative charge: click an atom to add -1 to its charge",
             _icon([ring, bar % (10, 16, 22, 16)])),
            ("proton", "Add H+: click an atom to protonate it (one more H, charge +1);\n"
                       "the Erase tool on that H takes it off again",
             _icon([], "H^+", 15)),
        ]
        stools = []
        for key, tip, icon in struct_tools:
            a = QAction(icon, tip.split(":")[0], self)
            a.setToolTip(tip)
            a.setCheckable(True)
            a.triggered.connect(lambda _=False, k=key: self.view.set_tool(k))
            self.group.addAction(a)
            self.actions[key] = a
            stools.append(a)

        def act(tip, icon, fn):
            a = QAction(icon, tip, self)
            a.setToolTip(tip)
            a.triggered.connect(fn)
            return a

        v, st = self.view, self.style()
        structure = stools + [
            act("Rotate 15 degrees counterclockwise (the selected atoms or molecules)",
                _arc_icon(True), lambda: v.rotate_by(15.0)),
            act("Rotate 15 degrees clockwise", _arc_icon(False), lambda: v.rotate_by(-15.0)),
            act("Rotate by an angle (typed in the bar above the canvas)", _icon([], "n°", 13),
                v.rotate_prompt),
            act("Clean up: tidy the selected atoms (the rest stays put), or redraw\n"
                "the selected molecules cleanly in their present orientation",
                _icon(['<polygon points="16,4 26,10 26,22 16,28 6,22 6,10" %s/>' % _STROKE,
                       '<path d="M 20,2 L 30,12 M 24,2 L 30,8" stroke="#2a7de1" stroke-width="2"/>']),
                v.cleanup),
            act("Reset structure: undo all rotations, flips, lone pairs, H and C labels,\n"
                "and all bond, atom and charge changes (joined molecules come apart)",
                st.standardIcon(QStyle.SP_BrowserReload), v.reset_structure),
            act("Flip left-right (a substituent: mirror it across its bond)",
                _icon([dash % (16, 2, 16, 30), '<polygon points="13,8 13,24 4,24" fill="#000000"/>',
                       '<polygon points="19,8 19,24 28,24" %s/>' % _STROKE]),
                lambda: v.flip("h")),
            act("Flip up-down (a substituent: mirror it across its bond)",
                _icon([dash % (2, 16, 30, 16), '<polygon points="8,13 24,13 24,4" fill="#000000"/>',
                       '<polygon points="8,19 24,19 24,28" %s/>' % _STROKE]),
                lambda: v.flip("v")),
            act("Lone pairs on/off: on the selected atoms, or on all heteroatoms\n"
                "of the selected molecules",
                _icon([text_svg("O", 16, 23, 17), dot % (13, 5, 1.6, "#000"), dot % (19, 5, 1.6, "#000"),
                       dot % (27, 13, 1.6, "#000"), dot % (27, 19, 1.6, "#000")]),
                lambda: v.toggle_atoms("lp")),
            act("Hydrogens on/off: draw the H of the selected atoms (or of the\n"
                "selected molecules) as bonds", _icon(
                    ['<line x1="4" y1="26" x2="13" y2="18" %s/>' % _STROKE], "H", 15),
                lambda: v.toggle_atoms("hs")),
            act("Carbon labels on/off: write C, CH, CH2, CH3 at the selected carbons\n"
                "(or all carbons of the selected molecules)", _icon([], "C", 18),
                lambda: v.toggle_atoms("cl")),
        ]
        layout_acts = [
            act("Align in a row (same height)", _icon([dash % (1, 16, 31, 16), box % (3, 10, 7, 12),
                                                     box % (13, 6, 7, 20), box % (23, 12, 7, 8)]),
                lambda: v.align("h")),
            act("Align in a column (same x)", _icon([dash % (16, 1, 16, 31), box % (10, 3, 12, 7),
                                                   box % (6, 13, 20, 7), box % (12, 23, 8, 7)]),
                lambda: v.align("v")),
            act("Re-arrange all molecules (forget their positions)",
                _icon([box % (4, 4, 10, 10), box % (18, 4, 10, 10), box % (4, 18, 10, 10),
                       box % (18, 18, 10, 10)]), v.rearrange),
            act("Duplicate the selection (Ctrl+D): molecules get a new line in the\n"
                "editor (name 2, name 3 ...) with their canvas edits; arrows and texts\n"
                "are copied too", _icon([box % (4, 4, 16, 16), box % (12, 12, 16, 16)]),
                lambda: v.on_duplicate and v.on_duplicate()),
            act("Delete selected arrows and texts (Del)",
                st.standardIcon(QStyle.SP_TrashIcon), v.delete_selected),
            act("Undo (Ctrl+Z)", st.standardIcon(QStyle.SP_ArrowBack), v.undo),
            act("Redo (Ctrl+Shift+Z)", st.standardIcon(QStyle.SP_ArrowForward), v.redo),
        ]
        pal = QWidget()
        pal.setObjectName("toolpal")  # light, so the black icons show in a dark system theme too
        pal.setAttribute(Qt.WA_StyledBackground, True)
        pal.setStyleSheet("#toolpal { background: #f3f3f3; }")
        grid = QGridLayout(pal)
        grid.setContentsMargins(2, 2, 2, 2)
        grid.setSpacing(1)
        row = 0
        for title, acts in (("Draw", buttons), ("Structure", structure), ("Layout", layout_acts)):
            lab = QLabel(title)
            lab.setStyleSheet("color: #666; font-size: 10px;")
            grid.addWidget(lab, row, 0, 1, 2)
            row += 1
            for k, a in enumerate(acts):
                b = QToolButton()
                b.setDefaultAction(a)
                b.setIconSize(QSize(26, 26))
                b.setAutoRaise(True)
                grid.addWidget(b, row + k // 2, k % 2)
            row += (len(acts) + 1) // 2
        grid.setRowStretch(row, 1)
        self.props = PropertyBar(v)
        outer = QVBoxLayout(self)
        outer.setContentsMargins(0, 0, 0, 0)
        outer.setSpacing(0)
        outer.addWidget(self.props)
        lay = QHBoxLayout()
        lay.setContentsMargins(0, 0, 0, 0)
        lay.addWidget(self.view, 1)
        lay.addWidget(pal)
        outer.addLayout(lay, 1)
        for seq, fn in (("Ctrl+Z", v.undo), ("Ctrl+Shift+Z", v.redo), ("Ctrl+Y", v.redo)):
            sc = QShortcut(QKeySequence(seq), self)
            sc.setContext(Qt.WidgetWithChildrenShortcut)
            sc.activated.connect(fn)
        sc = QShortcut(QKeySequence("Ctrl+A"), v)
        sc.setContext(Qt.WidgetWithChildrenShortcut)
        sc.activated.connect(lambda: [it.setSelected(True) for it in v.scene().items()])

    def select_tool(self, key):
        self.actions[key].setChecked(True)


class Job(QThread):
    """Runs fn() off the GUI thread: done(result, error text)."""
    done = Signal(object, str)

    def __init__(self, fn):
        super().__init__()
        self.fn = fn

    def run(self):
        try:
            self.done.emit(self.fn(), "")
        except Exception as e:  # noqa: BLE001
            self.done.emit(None, str(e))


def escape_markup(t):
    """Plain text -> canvas text markup that shows it as it is (_ ^ | kept)."""
    return t.replace("\\", "\\\\").replace("_", "\\_").replace("^", "\\^").replace("|", "\\|")


class SpectrumPlot(QWidget):
    """Stick spectrum: m/z against % of the highest peak, the larger peaks labelled."""

    def __init__(self, height=120):
        super().__init__()
        self.peaks, self.title, self.digits, self.hot = [], "", 4, set()
        self.setMinimumHeight(height)

    def set_peaks(self, peaks, title="", digits=4, hot=()):
        self.peaks, self.title, self.digits, self.hot = list(peaks), title, digits, set(hot)
        self.update()

    def paintEvent(self, ev):
        p = QPainter(self)
        p.setRenderHint(QPainter.Antialiasing)
        p.fillRect(self.rect(), QColor("white"))
        f = p.font()
        f.setPointSizeF(7.5)
        p.setFont(f)
        fm = p.fontMetrics()
        left, right, top, bottom = 8.0, 8.0, 26.0, 18.0
        w, h = self.width() - left - right, self.height() - top - bottom
        p.setPen(QColor("#777"))
        p.drawText(QPointF(left, 11.0), self.title)
        if not self.peaks or w < 20 or h < 10:
            return
        lo = min(m for m, _ in self.peaks)
        hi = max(m for m, _ in self.peaks)
        pad = max(1.0, (hi - lo) * 0.06)
        lo, hi = lo - pad, hi + pad
        x = lambda m: left + (m - lo) / (hi - lo) * w
        base = top + h
        p.setPen(QPen(QColor("#999"), 1))
        p.drawLine(QPointF(left, base), QPointF(left + w, base))
        p.setPen(QColor("#777"))
        p.drawText(QPointF(left, base + 13), _num(round(lo, 1), 1))
        t = _num(round(hi, 1), 1)
        p.drawText(QPointF(left + w - fm.horizontalAdvance(t), base + 13), t)
        taken = []
        for k, (m, i) in sorted(enumerate(self.peaks), key=lambda t: -t[1][1]):
            hot = k in self.hot
            p.setPen(QPen(_BLUE if hot else QColor("black"), 2 if hot else 1.4))
            xx = x(m)
            p.drawLine(QPointF(xx, base), QPointF(xx, base - h * i / 100.0))
            lab = "%.*f" % (self.digits, m)
            lw = fm.horizontalAdvance(lab)
            span = (xx - lw / 2 - 2, xx + lw / 2 + 2)
            if i >= 2.0 and all(span[1] < a or span[0] > b for a, b in taken):
                taken.append(span)
                p.setPen(_BLUE if hot else QColor("#333"))
                p.drawText(QPointF(xx - lw / 2, base - h * i / 100.0 - 3), lab)


class IRPlot(QWidget):
    """IR spectrum: % transmittance against wavenumber (high on the left),
    the picked bands labelled."""

    def __init__(self, height=200):
        super().__init__()
        self.x, self.y, self.peaks, self.title = [], [], [], ""
        self.setMinimumHeight(height)

    def set_spectrum(self, x, y, peaks=(), title=""):
        self.x, self.y, self.peaks, self.title = list(x), list(y), list(peaks), title
        self.update()

    def paintEvent(self, ev):
        p = QPainter(self)
        p.setRenderHint(QPainter.Antialiasing)
        p.fillRect(self.rect(), QColor("white"))
        f = p.font()
        f.setPointSizeF(7.5)
        p.setFont(f)
        fm = p.fontMetrics()
        left, right, top, bottom = 30.0, 10.0, 22.0, 30.0
        w, h = self.width() - left - right, self.height() - top - bottom
        p.setPen(QColor("#777"))
        p.drawText(QPointF(left, 12.0), self.title)
        if len(self.x) < 2 or w < 40 or h < 20:
            return
        lo = math.floor(self.x[0] / 100.0) * 100.0
        hi = math.ceil(self.x[-1] / 100.0) * 100.0
        if hi <= lo:
            return
        X = lambda v: left + (hi - v) / (hi - lo) * w
        Y = lambda t: top + (100.0 - max(0.0, min(t, 100.0))) / 100.0 * h
        p.setPen(QPen(QColor("#bbb"), 1))
        p.drawRect(QRectF(left, top, w, h))
        p.setPen(QColor("#777"))
        for t in (0, 50, 100):
            lab = str(t)
            p.drawText(QPointF(left - 4 - fm.horizontalAdvance(lab), Y(t) + 3), lab)
        step = 500.0 if hi - lo > 1500 else 100.0
        v = math.ceil(lo / step) * step
        while v <= hi:
            lab = "%d" % v
            p.drawLine(QPointF(X(v), top + h), QPointF(X(v), top + h + 3))
            p.drawText(QPointF(X(v) - fm.horizontalAdvance(lab) / 2, top + h + 13), lab)
            v += step
        cap = "wavenumber (cm⁻¹)    % transmittance"
        p.drawText(QPointF(left + w - fm.horizontalAdvance(cap), top + h + 25), cap)
        cols = {}  # one pixel column: lowest and highest point, so large spectra stay fast
        for xv, yv in zip(self.x, self.y):
            k = int(X(xv))
            if k in cols:
                cols[k] = (min(cols[k][0], yv), max(cols[k][1], yv))
            else:
                cols[k] = (yv, yv)
        path = QPainterPath()
        for n, k in enumerate(sorted(cols)):
            a, b = cols[k]
            if n == 0:
                path.moveTo(k, Y(a))
            else:
                path.lineTo(k, Y(a))
            if b != a:
                path.lineTo(k, Y(b))
        p.setPen(QPen(QColor("black"), 1.1))
        p.drawPath(path)
        p.setPen(_BLUE)
        taken = []
        for wn, _ in self.peaks:
            i = min(range(len(self.x)), key=lambda j: abs(self.x[j] - wn))
            xx, yy = X(wn), Y(self.y[i])
            lab = "%d" % wn
            lw = fm.horizontalAdvance(lab)
            span = (xx - lw / 2 - 1, xx + lw / 2 + 1)
            if all(span[1] < a or span[0] > b for a, b in taken):
                taken.append(span)
                p.drawText(QPointF(xx - lw / 2, min(yy + 11, top + h - 2)), lab)


class PropertiesPanel(QWidget):
    """Properties of the selected molecule (RDKit, and PubChem on request),
    its ions, isotope pattern, candidate fragments and PubChem's reference
    mass spectra. Checked properties, the HRMS line or a peak list can be
    put below the molecule on the canvas."""

    def __init__(self, canvas, add_line, message):
        super().__init__()
        self.canvas, self.add_line, self.message = canvas, add_line, message
        self.key = self.mol = self.smi = None
        self.checked = {"Formula", "Molecular weight (g/mol)"}
        self.ions, self.frags, self.spectra, self.assigned = [], [], [], []
        self._jobs, self._loading = [], False
        lay = QVBoxLayout(self)
        lay.setContentsMargins(4, 4, 4, 4)
        self.head = QLabel("Select a molecule on the canvas (or a tile)")
        self.head.setWordWrap(True)
        self.head.setStyleSheet("font-weight: bold;")
        lay.addWidget(self.head)
        tabs = QTabWidget()
        lay.addWidget(tabs, 1)

        # ---- properties
        w = QWidget()
        v = QVBoxLayout(w)
        v.setContentsMargins(2, 4, 2, 2)
        self.filter = QLineEdit()
        self.filter.setPlaceholderText("Filter, e.g. logp, mass, melting")
        self.filter.setClearButtonEnabled(True)
        self.filter.textChanged.connect(self._filter)
        self.tree = QTreeWidget()
        self.tree.setHeaderLabels(["Property", "Value"])
        self.tree.setColumnWidth(0, 170)
        self.tree.setAlternatingRowColors(True)
        self.tree.setToolTip("Tick what to put below the molecule. Double-click a value to edit\n"
                             "it first (e.g. to keep one of several melting points)")
        self.tree.itemChanged.connect(self._item_changed)
        self.tree.itemDoubleClicked.connect(self._edit_value)
        b_pub = QPushButton("Fetch from PubChem")
        b_pub.setToolTip("Sends the structure (InChIKey, or SMILES) to pubchem.ncbi.nlm.nih.gov and\n"
                         "adds its computed properties, CAS number, synonyms, experimental data\n"
                         "(m.p., b.p., density, solubility, pKa, ...) and GHS safety data")
        b_pub.clicked.connect(self.fetch_pubchem)
        self.b_pub = b_pub
        b_paste = QPushButton("Paste below molecule")
        b_paste.setToolTip("Put the ticked properties below the molecule on the canvas, one per\n"
                           "line. The text moves with the molecule; pasting again replaces it")
        b_paste.clicked.connect(self.paste_props)
        b_copy = QPushButton("Copy")
        b_copy.setToolTip("Copy the ticked properties (all, if none is ticked) as tab-separated text")
        b_copy.clicked.connect(self.copy_props)
        b_nist = QPushButton("Fetch from NIST")
        b_nist.setToolTip("Sends the structure (InChI, or the CAS number from PubChem) to the NIST\n"
                          "Chemistry WebBook (webbook.nist.gov) and adds its gas and condensed phase\n"
                          "thermochemistry, phase change data (b.p., m.p., ΔvapH, Antoine), Henry's\n"
                          "law and ion energetics data, and its IR spectra (IR tab)")
        b_nist.clicked.connect(lambda: self.fetch_nist(self.b_nist))
        self.b_nist = b_nist
        fetch = QHBoxLayout()
        fetch.addWidget(b_pub)
        fetch.addWidget(b_nist)
        row = QHBoxLayout()
        row.addWidget(b_paste, 1)
        row.addWidget(b_copy)
        v.addWidget(self.filter)
        v.addWidget(self.tree, 1)
        v.addLayout(fetch)
        v.addLayout(row)
        tabs.addTab(w, "Properties")

        # ---- mass spectrometry
        ms = QSplitter(Qt.Vertical)
        top = QWidget()
        tv = QVBoxLayout(top)
        tv.setContentsMargins(2, 4, 2, 2)
        r = QHBoxLayout()
        self.ion = QComboBox()
        self.ion.currentIndexChanged.connect(self._ion_changed)
        b_hrms = QPushButton("Paste HRMS line")
        b_hrms.setToolTip("Put 'HRMS (ESI) m/z: [M + H]+ calcd for ... ' below the molecule")
        b_hrms.clicked.connect(self.paste_hrms)
        r.addWidget(QLabel("Ion"))
        r.addWidget(self.ion, 1)
        r.addWidget(b_hrms)
        tv.addLayout(r)
        self.ion_info = QLabel()
        self.ion_info.setTextInteractionFlags(Qt.TextSelectableByMouse)
        self.ion_info.setWordWrap(True)
        tv.addWidget(self.ion_info)
        self.iso_plot = SpectrumPlot(110)
        tv.addWidget(self.iso_plot, 1)
        ms.addWidget(top)

        mid = QWidget()
        mv = QVBoxLayout(mid)
        mv.setContentsMargins(2, 2, 2, 2)
        lab = QLabel("Candidate fragments: bond cleavages, McLafferty, retro-Diels–Alder and "
                     "common losses. Rule-based, for assigning peaks: no intensities")
        lab.setWordWrap(True)
        lab.setStyleSheet("color: #666;")
        mv.addWidget(lab)
        self.frag_tree = QTreeWidget()
        self.frag_tree.setHeaderLabels(["m/z", "Ion", "How"])
        self.frag_tree.setRootIsDecorated(False)
        self.frag_tree.setColumnWidth(0, 72)
        self.frag_tree.setColumnWidth(1, 80)
        self.frag_tree.setToolTip("Select a fragment to mark its atoms on the canvas")
        self.frag_tree.itemSelectionChanged.connect(self._frag_selected)
        mv.addWidget(self.frag_tree, 1)
        self.b_add = QPushButton("Add fragment to the editor")
        self.b_add.setToolTip("Adds the selected fragment ion (simple cleavages) as a new line,\n"
                              "so it can be drawn, e.g. in a fragmentation scheme")
        self.b_add.clicked.connect(self.add_fragment)
        mv.addWidget(self.b_add)
        ms.addWidget(mid)

        bot = QWidget()
        bv = QVBoxLayout(bot)
        bv.setContentsMargins(2, 2, 2, 2)
        r = QHBoxLayout()
        b_spec = QPushButton("Reference spectra")
        b_spec.setToolTip("Fetch the experimental mass spectra PubChem holds for this compound\n"
                          "(GC-MS, LC-MS, MS/MS; five highest peaks each), and with NIST ticked\n"
                          "the full EI spectra of the NIST WebBook, and assign their peaks")
        b_spec.clicked.connect(self.fetch_spectra)
        self.b_spec = b_spec
        self.ms_nist = QCheckBox("NIST")
        self.ms_nist.setChecked(True)
        self.ms_nist.setToolTip("Also fetch the full EI mass spectra of the NIST Chemistry WebBook\n"
                                "(all peaks; listed first). Without them, or if NIST has none,\n"
                                "only PubChem's spectra are shown")
        self.spec = QComboBox()
        self.spec.currentIndexChanged.connect(self._spectrum)
        r.addWidget(b_spec)
        r.addWidget(self.ms_nist)
        r.addWidget(self.spec, 1)
        bv.addLayout(r)
        self.spec_plot = SpectrumPlot(100)
        bv.addWidget(self.spec_plot, 1)
        self.peak_tree = QTreeWidget()
        self.peak_tree.setHeaderLabels(["m/z", "%", "Assignment"])
        self.peak_tree.setRootIsDecorated(False)
        self.peak_tree.setColumnWidth(0, 72)
        self.peak_tree.setColumnWidth(1, 36)
        self.peak_tree.itemSelectionChanged.connect(self._peak_selected)
        bv.addWidget(self.peak_tree, 1)
        b_peaks = QPushButton("Paste peak list below molecule")
        b_peaks.setToolTip("Put 'MS (EI) m/z (%): ...' with these reference peaks below the molecule")
        b_peaks.clicked.connect(self.paste_peaks)
        bv.addWidget(b_peaks)
        ms.addWidget(bot)
        ms.setSizes([170, 260, 260])
        tabs.addTab(ms, "Mass spec")

        # ---- IR (NIST)
        ir = QWidget()
        iv = QVBoxLayout(ir)
        iv.setContentsMargins(2, 4, 2, 2)
        r = QHBoxLayout()
        self.b_nist_ir = QPushButton("Fetch from NIST")
        self.b_nist_ir.setToolTip("Fetch the IR spectra the NIST Chemistry WebBook holds for this\n"
                                  "compound (with its thermochemistry, see the Properties tab)")
        self.b_nist_ir.clicked.connect(lambda: self.fetch_nist(self.b_nist_ir))
        self.ir_combo = QComboBox()
        self.ir_combo.currentIndexChanged.connect(self._ir_changed)
        r.addWidget(self.b_nist_ir)
        r.addWidget(self.ir_combo, 1)
        iv.addLayout(r)
        self.ir_info = QLabel("Gas phase (and other) IR spectra from the NIST Chemistry WebBook")
        self.ir_info.setWordWrap(True)
        self.ir_info.setTextInteractionFlags(Qt.TextSelectableByMouse)
        self.ir_info.setStyleSheet("color: #666;")
        iv.addWidget(self.ir_info)
        self.ir_plot = IRPlot(200)
        iv.addWidget(self.ir_plot, 1)
        self.ir_text = QLabel()
        self.ir_text.setWordWrap(True)
        self.ir_text.setTextInteractionFlags(Qt.TextSelectableByMouse)
        iv.addWidget(self.ir_text)
        r = QHBoxLayout()
        b = QPushButton("Paste bands")
        b.setToolTip("Put 'IR (gas): νmax 2985 (s), ... cm⁻¹' below the molecule\n"
                     "(bands picked from the spectrum: s, m, w = strong, medium, weak)")
        b.clicked.connect(self.paste_ir)
        r.addWidget(b, 1)
        b = QPushButton("Copy data")
        b.setToolTip("Copy the spectrum as two tab-separated columns: cm⁻¹ and % transmittance")
        b.clicked.connect(self.copy_ir)
        r.addWidget(b)
        b = QPushButton("WebBook page")
        b.setToolTip("Open the compound's page of the NIST Chemistry WebBook in the browser")
        b.clicked.connect(self.open_nist)
        r.addWidget(b)
        iv.addLayout(r)
        tabs.addTab(ir, "IR")
        self.nist, self.ir_spec = None, None
        self.tabs = tabs
        self.setMinimumWidth(260)

    # ---- which molecule
    def set_mol(self, key, mol):
        """Show a molecule (key = its canvas key), or nothing (mol None).
        While the panel is hidden this only remembers it (see showEvent)."""
        if self.isHidden():
            self._pending = (key, mol)
            return
        self._pending = None
        smi = Chem.MolToSmiles(mol) if mol is not None else None
        if key == self.key and smi == self.smi:
            self.mol = mol  # same molecule, new object (after a render)
            return
        self._unmark()
        self.key, self.mol, self.smi = key, mol, smi
        self.spectra = []
        self.spec.blockSignals(True)
        self.spec.clear()
        self.spec.blockSignals(False)
        self.spec_plot.set_peaks([])
        self.peak_tree.clear()
        self._show_nist(_NIST_CACHE.get(smi) if smi else None)
        if mol is None:
            it = self.canvas.mols.get(key) if key else None
            self.head.setText("%s: finish the step first (atoms ringed in red)" % key
                              if it is not None and it.bad else
                              "Select a molecule on the canvas (or a tile)")
            self.tree.clear()
            self.frag_tree.clear()
            self.ion.clear()
            self.iso_plot.set_peaks([])
            self.ion_info.setText("")
            return
        self.head.setText("%s   %s" % (key, formula_text(_atom_counts(mol), Chem.GetFormalCharge(mol))))
        self._fill_props()
        self.ions = mol_ions(mol)
        self.ion.blockSignals(True)
        self.ion.clear()
        for lab, ion, z, rad, src in self.ions:
            self.ion.addItem("%s  %s" % (plain(lab), formula_text(ion, z, rad)))
        self.ion.setCurrentIndex(1 if len(self.ions) > 1 else 0)
        self.ion.blockSignals(False)
        self._ion_changed()

    def from_canvas(self):
        try:
            sel = [it for it in self.canvas.scene().selectedItems()
                   if isinstance(it, MolItem) and it.mol is not None]
        except RuntimeError:  # closing down
            return
        if len(sel) == 1:
            self.set_mol(sel[0].key, sel[0].clean)

    def struct_changed(self, item):
        """A molecule's structure was edited on the canvas: show it as it is now."""
        pend = getattr(self, "_pending", None)
        if self.key == item.key or (pend is not None and pend[0] == item.key):
            self.set_mol(item.key, item.clean)

    def catch_up(self):
        """Shown again: show the molecule selected while it was hidden."""
        pend = getattr(self, "_pending", None)
        if pend is not None:
            self.set_mol(*pend)
        self.from_canvas()

    def after_render(self):
        """The editor was drawn again: follow the molecule shown, if it is still there."""
        pend = getattr(self, "_pending", None)
        if pend is not None:
            self._pending = (pend[0], self.canvas.mol_for(pend[0]))
        elif self.key is not None:
            self.set_mol(self.key, self.canvas.mol_for(self.key))

    # ---- properties
    def _fill_props(self):
        self._loading = True
        self.tree.clear()
        self.groups = {}
        for group, name, value, paste in rdkit_properties(self.mol):
            self._row(group, name, value, paste, [])
        rec = _PUBCHEM_CACHE.get(self.smi)
        if rec:
            self._add_pubchem(rec)
        rec = _NIST_CACHE.get(self.smi)
        if rec:
            self._add_pubchem(rec)  # same row format
        for k in range(self.tree.topLevelItemCount()):
            g = self.tree.topLevelItem(k)
            g.setExpanded(not g.text(0).startswith("All RDKit"))
        self._loading = False
        self._filter(self.filter.text())

    def _row(self, group, name, value, paste, values):
        g = self.groups.get(group)
        if g is None:
            g = self.groups[group] = QTreeWidgetItem(self.tree, [group])
            g.setFirstColumnSpanned(True)
            g.setFlags(Qt.ItemIsEnabled)
            f = g.font(0)
            f.setBold(True)
            g.setFont(0, f)
            g.setExpanded(True)
        it = QTreeWidgetItem(g, [name, value])
        it.setFlags(Qt.ItemIsEnabled | Qt.ItemIsSelectable | Qt.ItemIsUserCheckable)
        it.setCheckState(0, Qt.Checked if self._ck(group, name) in self.checked or name in self.checked
                         else Qt.Unchecked)
        it.setData(0, Qt.UserRole, paste)
        it.setData(1, Qt.UserRole, value)
        it.setToolTip(1, "\n".join(values[:25]) if len(values) > 1 else value)
        return it

    @staticmethod
    def _ck(group, name):
        return "%s/%s" % (group, name)

    def _add_pubchem(self, rec):
        for group, name, value, paste, values in rec["rows"]:
            self._row(group, name, value, paste, values)

    def _filter(self, t):
        t = t.strip().lower()
        for k in range(self.tree.topLevelItemCount()):
            g = self.tree.topLevelItem(k)
            shown = 0
            for j in range(g.childCount()):
                it = g.child(j)
                hide = bool(t) and t not in it.text(0).lower() and t not in it.text(1).lower()
                it.setHidden(hide)
                shown += not hide
            g.setHidden(shown == 0)
            if t and shown:
                g.setExpanded(True)

    def _item_changed(self, it, col):
        if self._loading or it.parent() is None:
            return
        key = self._ck(it.parent().text(0), it.text(0))
        if col == 0:
            if it.checkState(0) == Qt.Checked:
                self.checked.add(key)
            else:
                self.checked.discard(key)
                self.checked.discard(it.text(0))

    def _edit_value(self, it, col):
        if it.parent() is not None and col == 1:
            it.setFlags(it.flags() | Qt.ItemIsEditable)
            self.tree.editItem(it, 1)

    def _ticked(self):
        out = []
        for k in range(self.tree.topLevelItemCount()):
            g = self.tree.topLevelItem(k)
            for j in range(g.childCount()):
                it = g.child(j)
                if it.checkState(0) == Qt.Checked:
                    out.append(it)
        return out

    def _line(self, it):
        """The canvas text (markup) of a property row."""
        paste, orig = it.data(0, Qt.UserRole), it.data(1, Qt.UserRole)
        if paste and "{}" in paste:  # a template for the (possibly edited) value
            return paste.replace("{}", escape_markup(it.text(1)))
        if paste and it.text(1) == orig:
            return paste
        return escape_markup("%s: %s" % (it.text(0), it.text(1)))

    def _need_canvas(self):
        if self.mol is None:
            self.message("Select a molecule first")
            return False
        if self.key not in self.canvas.mols:
            self.message("%s is not on the canvas" % self.key)
            return False
        return True

    def paste_props(self):
        if not self._need_canvas():
            return
        lines = [self._line(it) for it in self._ticked()]
        if not lines:
            self.message("Tick the properties to paste first")
            return
        self.canvas.text_below(self.key, "\n".join(lines), "props")

    def copy_props(self):
        its = self._ticked()
        if not its:
            its = [self.tree.topLevelItem(k).child(j) for k in range(self.tree.topLevelItemCount())
                   for j in range(self.tree.topLevelItem(k).childCount())]
        QApplication.clipboard().setText("\n".join("%s\t%s" % (it.text(0), it.text(1)) for it in its))
        self.message("Copied %d properties" % len(its))

    # ---- network
    def _run(self, fn, done, button):
        smi = self.smi
        job = Job(fn)
        button.setEnabled(False)

        def finish(res, err):
            button.setEnabled(True)
            if job in self._jobs:
                self._jobs.remove(job)
            if smi == self.smi:  # still the same molecule
                done(res, err)

        job.done.connect(finish)
        self._jobs.append(job)
        job.start()

    def fetch_pubchem(self):
        if self.mol is None:
            self.message("Select a molecule first")
            return
        mol = Chem.Mol(self.mol)

        def done(rec, err):
            if err:
                self.message("PubChem: %s" % err)
                return
            self._fill_props()
            self.message("PubChem CID %d: %d entries added" % (rec["cid"], len(rec["rows"])))

        self.message("Asking PubChem ...")
        self._run(lambda: pubchem_record(mol), done, self.b_pub)

    def fetch_spectra(self):
        if self.mol is None:
            self.message("Select a molecule first")
            return
        mol = Chem.Mol(self.mol)

        use_nist = self.ms_nist.isChecked()

        def job():
            got, errs = [], []
            for name, fn, on in (("NIST", nist_ms, use_nist), ("PubChem", pubchem_spectra, True)):
                if not on:
                    continue
                try:
                    got += fn(mol)
                except ValueError as e:  # one source failing leaves the other
                    errs.append("%s: %s" % (name, e))
            if not got:
                raise ValueError("; ".join(errs))
            return got, errs

        def done(res, err):
            if err:
                self.message(err)
                return
            spectra, errs = res
            spectra.sort(key=lambda s: (s.get("src") != "NIST", s["kind"] != "EI", s["title"]))
            self.spectra = spectra
            self.spec.clear()
            for s in spectra:
                self.spec.addItem(s["title"])
            n = sum(s.get("src") == "NIST" for s in spectra)
            self.message("%d reference spectra (%d from NIST, %d from PubChem)%s"
                         % (len(spectra), n, len(spectra) - n, ("; " + "; ".join(errs)) if errs else ""))

        self.message("Asking %s for mass spectra ..." % ("NIST and PubChem" if use_nist else "PubChem"))
        self._run(job, done, self.b_spec)

    def fetch_nist(self, button):
        if self.mol is None:
            self.message("Select a molecule first")
            return
        mol = Chem.Mol(self.mol)

        def job():
            rec = nist_record(mol)
            if rec["ir"]:
                try:
                    nist_ir(rec["ir"][0]["id"], rec["ir"][0]["index"])
                except ValueError:
                    pass  # shown when it is picked in the IR tab
            return rec

        def done(rec, err):
            if err:
                self.message("NIST: %s" % err)
                return
            self._fill_props()
            self._show_nist(rec)
            self.message("NIST WebBook %s: %d entries, %d IR spectra"
                         % (rec["id"], len(rec["rows"]), len(rec["ir"])))

        self.message("Asking the NIST Chemistry WebBook (a few seconds) ...")
        self._run(job, done, button)

    # ---- IR (NIST)
    def _show_nist(self, rec):
        """Fill the IR tab from a NIST record (None: empty it)."""
        self.nist, self.ir_spec = rec, None
        self.ir_combo.blockSignals(True)
        self.ir_combo.clear()
        for s in (rec or {}).get("ir", []):
            self.ir_combo.addItem(s["label"])
            self.ir_combo.setItemData(self.ir_combo.count() - 1, s["source"], Qt.ToolTipRole)
        self.ir_combo.blockSignals(False)
        self.ir_plot.set_spectrum([], [])
        self.ir_text.setText("")
        if rec is None:
            self.ir_info.setText("Gas phase (and other) IR spectra from the NIST Chemistry WebBook")
        elif not rec["ir"]:
            self.ir_info.setText("The NIST WebBook has no IR spectrum of %s (nor of its "
                                 "stereoisomers)" % rec["name"])
        else:
            self._ir_changed()

    def _ir_changed(self):
        k = self.ir_combo.currentIndex()
        if self.nist is None or not 0 <= k < len(self.nist["ir"]):
            return
        entry = self.nist["ir"][k]
        nid = entry.get("id") or self.nist["id"]
        if (nid, entry["index"]) in _NIST_IR:
            self._ir_show(_NIST_IR[(nid, entry["index"])], entry)
            return

        def done(sp, err):
            if self.ir_combo.currentIndex() != k:
                return
            if err:
                self.ir_info.setText("NIST: %s" % err)
                self.message("NIST: %s" % err)
                return
            self._ir_show(sp, entry)

        self.ir_info.setText("Fetching the spectrum ...")
        self.ir_plot.set_spectrum([], [])
        self._run(lambda: nist_ir(nid, entry["index"]), done, self.b_nist_ir)

    def _ir_show(self, sp, entry):
        self.ir_spec = sp
        peaks = ir_peaks(sp["x"], sp["y"])
        hd = sp["head"]
        state = ir_state(hd)
        self.ir_plot.set_spectrum(sp["x"], sp["y"], peaks, hd.get("TITLE", ""))
        self.ir_info.setText("%s. %s. %s; data © U.S. Secretary of Commerce (NIST)."
                             % (hd.get("STATE") or entry["label"], entry["source"],
                                hd.get("ORIGIN", "")))
        self.ir_text.setText("IR (%s): νmax %s cm⁻¹" % (
            state or "?", ", ".join("%d (%s)" % b for b in peaks)) if peaks else "")

    def paste_ir(self):
        if not self._need_canvas():
            return
        if self.ir_spec is None:
            self.message("Fetch an IR spectrum from NIST first (IR tab)")
            return
        peaks = ir_peaks(self.ir_spec["x"], self.ir_spec["y"])
        state = ir_state(self.ir_spec["head"]) or "gas"
        self.canvas.text_below(self.key, "IR (%s): ν_{max} %s cm^{-1}" % (
            escape_markup(state), ", ".join("%d (%s)" % b for b in peaks)), "ir")

    def copy_ir(self):
        if self.ir_spec is None:
            self.message("Fetch an IR spectrum from NIST first (IR tab)")
            return
        sp = self.ir_spec
        QApplication.clipboard().setText("cm-1\t%T\n" + "\n".join(
            "%.2f\t%.3f" % xy for xy in zip(sp["x"], sp["y"])))
        self.message("Copied %d points" % len(sp["x"]))

    def open_nist(self):
        if self.nist is None:
            self.message("Fetch from NIST first")
            return
        QDesktopServices.openUrl(QUrl(self.nist["url"]))

    # ---- mass spectrometry
    def _ion_changed(self):
        k = self.ion.currentIndex()
        if self.mol is None or not 0 <= k < len(self.ions):
            return
        lab, ion, z, rad, src = self.ions[k]
        pat = isotope_pattern(ion, z)
        mono = ion_mz(ion, z)
        rel = ", ".join("M+%d %.1f%%" % (round(m - mono), i) for m, i in pat
                        if round(m - mono) > 0 and i >= 0.5)[:120]
        self.ion_info.setText("m/z %.4f  (%s)%s" % (mono, formula_text(ion, z, rad),
                                                     "   " + rel if rel else ""))
        self.iso_plot.set_peaks(pat, "Isotope pattern of %s" % plain(lab))
        self.frags = fragment_ions(self.mol, self.ions[k])
        self._unmark()
        self.frag_tree.clear()
        for f in self.frags:
            it = QTreeWidgetItem(self.frag_tree, ["%.4f" % f["mz"],
                                                  formula_text(f["formula"], f["charge"], f["radical"]),
                                                  f["how"]])
            it.setToolTip(2, f["how"])
            it.setData(0, Qt.UserRole, f)

    def _mark(self, atoms):
        if self.key in self.canvas.mols and self.canvas.mols[self.key].mol is self.mol:
            self.canvas.set_atom_sel(self.key, set(atoms))

    def _unmark(self):
        if self.key is not None and self.canvas.atom_sel[0] == self.key:
            self.canvas.set_atom_sel(None, set())

    def _frag_selected(self):
        its = self.frag_tree.selectedItems()
        f = its[0].data(0, Qt.UserRole) if its else None
        self.b_add.setEnabled(bool(f and f["smiles"]))
        if f is not None and f["atoms"]:
            self._mark(f["atoms"])
        else:
            self._unmark()

    def add_fragment(self):
        its = self.frag_tree.selectedItems()
        f = its[0].data(0, Qt.UserRole) if its else None
        if not f or not f["smiles"]:
            self.message("Select a simple cleavage fragment (one with a structure) first")
            return
        self.add_line("%s  m/z %.4f" % (f["smiles"], f["mz"]))

    def paste_hrms(self):
        k = self.ion.currentIndex()
        if self._need_canvas() and 0 <= k < len(self.ions):
            self.canvas.text_below(self.key, hrms_line(*self.ions[k]), "hrms")

    def _spectrum(self):
        k = self.spec.currentIndex()
        self.peak_tree.clear()
        if not 0 <= k < len(self.spectra) or self.mol is None:
            self.spec_plot.set_peaks([])
            return
        s = self.spectra[k]
        nominal = all(abs(m - round(m, 1)) < 1e-9 for m, _ in s["peaks"])
        ion = ion_for(self.mol, s["precursor"])
        self.assigned = assign_peaks(sorted(s["peaks"]), fragment_ions(self.mol, ion), ion, nominal)
        hot = []
        for j, (mz, inten, fr, sf) in enumerate(self.assigned):
            if fr:
                f = fr[0]
                txt = "%s  %s" % (formula_text(f["formula"], f["charge"], f["radical"]), f["how"])
                hot.append(j)
            elif sf:
                fm, err = sf[0]
                txt = "%s (%+.1f mDa), formula only" % (formula_text(fm, ion[2]), err * 1000)
            else:
                txt = "not assigned"
            it = QTreeWidgetItem(self.peak_tree, [("%.1f" if nominal else "%.4f") % mz,
                                                  "%.0f" % inten, txt])
            it.setToolTip(2, "\n".join(
                ["%.4f %s  %s" % (f["mz"], formula_text(f["formula"], f["charge"], f["radical"]),
                                  f["how"]) for f in fr[:6]]
                + ["%s (%+.1f mDa)" % (formula_text(fm, ion[2]), e * 1000) for fm, e in sf])
                + "\n\n" + s["info"][:400])
            it.setData(0, Qt.UserRole, fr[0] if fr else None)
        self.spec_plot.set_peaks(sorted(s["peaks"]), s["title"] if s.get("src") == "NIST"
                                 else "%s (PubChem %s)" % (s["title"], s["id"]),
                                 1 if nominal else 4, hot)

    def _peak_selected(self):
        its = self.peak_tree.selectedItems()
        f = its[0].data(0, Qt.UserRole) if its else None
        if f is not None and f["atoms"]:
            self._mark(f["atoms"])
        else:
            self._unmark()

    def paste_peaks(self):
        k = self.spec.currentIndex()
        if not self._need_canvas():
            return
        if not 0 <= k < len(self.spectra):
            self.message("Fetch the reference spectra and pick one first")
            return
        s = self.spectra[k]
        nominal = all(abs(m - round(m, 1)) < 1e-9 for m, _ in s["peaks"])
        strong = sorted(s["peaks"], key=lambda t: -t[1])[:12]  # full spectra: the 12 strongest
        peaks = ", ".join("%s (%.0f)" % (("%.0f" if nominal else "%.4f") % m, i)
                          for m, i in sorted(strong, key=lambda t: -t[0]))
        src = s["kind"]
        self.canvas.text_below(self.key, "MS (%s) m/z (%%): %s" % (src, peaks), "ms")


# ---- reaction builder: boxes for reactants, reagents and products -> a scheme line
def is_smiles(token):
    """True if token parses as a SMILES (RDKit's log is off, see the top)."""
    return bool(token) and not token.startswith("@") and Chem.MolFromSmiles(token) is not None


def builder_species(text):
    """The species lines of a builder box (blank lines and spaces dropped)."""
    return [" ".join(ln.split()) for ln in text.splitlines() if ln.strip()]


def builder_line(segments, arrows, resolve=lambda s: s):
    """Scheme line from the builder: segments = [[species line, ...], ...]
    (one more than arrows), arrows = [([above lines], [below lines]), ...].
    resolve(species line) -> 'SMILES name' (or None: not known yet)."""
    out = []
    for k, seg in enumerate(segments):
        out.append(" + ".join(resolve(s) for s in seg))
        if k < len(arrows):
            above, below = (" ; ".join(t.strip() for t in part if t.strip()) for part in arrows[k])
            if below or above.endswith("]"):  # "@[Pd]]->" would end the label early
                out.append("-[%s | %s]->" % (above, below))
            else:
                out.append("-[%s]->" % above if above else "->")
    return " ".join(p for p in out if p)


def builder_parts(line):
    """A scheme line -> (segments, arrows) for the builder; None if the line
    is not a plain scheme (no arrow, or a branch or comment line)."""
    s = line.strip()
    if not s or s[0] in "#>" or not _ARROW.search(s):
        return None
    segs, arrows, cur = [], [], []
    for n in parse_scheme(s):
        if n["type"] == "sp":
            t = n["smi"] + ((" " + n["name"]) if n["name"] else "")
            cur.append(t + (" (%s)" % _num(n["angle"], 1) if n["angle"] else ""))
        elif n["type"] == "arrow":
            segs.append(cur)
            cur = []
            arrows.append((n["above"], n["below"]))
    segs.append(cur)
    return segs, arrows


class ReactionBuilder(QWidget):
    """A reaction written in boxes (reactants, reagents above and below the
    arrow, products), step by step, instead of as a scheme line. Names are
    looked up on PubChem. The result is a normal scheme line in the editor."""

    SPECIES_HINT = ("One per line: a SMILES, or a name to look up (PubChem, NIST).\n"
                    "Optional label after a SMILES:\n  O=Cc1ccco1 furfural\n  ammonia")
    REAGENT_HINT = "One per line, e.g.\n  MeOH\n  25 °C\n  @C=O  (a structure)"

    def __init__(self, win):
        super().__init__()
        self.win = win
        self.segs, self.arrows, self.k = [[], []], [([], [])], 0
        self.cache, self.failed, self.asking = {}, {}, set()  # name -> (smiles, source) / error
        self.edit_block, self._loading, self._thread = None, False, None
        lay = QVBoxLayout(self)

        nav = QHBoxLayout()
        self.step_label = QLabel()
        self.step_label.setStyleSheet("font-weight: bold;")
        self.b_prev, self.b_next = QToolButton(), QToolButton()
        self.b_prev.setArrowType(Qt.LeftArrow)
        self.b_next.setArrowType(Qt.RightArrow)
        self.b_prev.setToolTip("Previous step")
        self.b_next.setToolTip("Next step")
        self.b_prev.clicked.connect(lambda: self.show_step(self.k - 1))
        self.b_next.clicked.connect(lambda: self.show_step(self.k + 1))
        b_add = QPushButton("Add step  →")
        b_add.setToolTip("Continue the scheme: a new step that starts from these products")
        b_add.clicked.connect(self.add_step)
        self.b_del = QPushButton("Remove this step")
        self.b_del.clicked.connect(self.remove_step)
        for w in (self.step_label, self.b_prev, self.b_next, b_add, self.b_del):
            nav.addWidget(w)
        nav.addStretch(1)
        nav.addWidget(QLabel("Look names up on"))
        self.source = QComboBox()
        for label, _ in NAME_SOURCES:
            self.source.addItem(label)
        self.source.setToolTip("Where a name typed in Reactants or Products is looked up.\n"
                               "PubChem knows far more compounds; the NIST WebBook is tried\n"
                               "next for names PubChem does not know")
        self.source.currentIndexChanged.connect(self._source_changed)
        nav.addWidget(self.source)
        lay.addLayout(nav)

        def box(hint, height=None):
            e = QPlainTextEdit()
            e.setPlaceholderText(hint)
            e.setTabChangesFocus(True)
            if height:
                e.setMaximumHeight(height)
            e.textChanged.connect(self._changed)
            return e

        grid = QGridLayout()
        self.r_label, self.p_label = QLabel(), QLabel()
        for lab in (self.r_label, self.p_label):
            lab.setStyleSheet("font-weight: bold;")
        self.r_box, self.p_box = box(self.SPECIES_HINT), box(self.SPECIES_HINT)
        self.a_box, self.b_box = box(self.REAGENT_HINT, 110), box(self.REAGENT_HINT, 110)
        arrow = QLabel("⟶")
        arrow.setAlignment(Qt.AlignCenter)
        f = arrow.font()
        f.setPointSize(f.pointSize() * 3)
        arrow.setFont(f)
        mid = QVBoxLayout()
        mid.addWidget(QLabel("Above the arrow (reagents, catalyst)"))
        mid.addWidget(self.a_box)
        mid.addWidget(arrow)
        mid.addWidget(QLabel("Below the arrow (solvent, temperature, time)"))
        mid.addWidget(self.b_box)
        grid.addWidget(self.r_label, 0, 0)
        grid.addWidget(self.p_label, 0, 2)
        grid.addWidget(self.r_box, 1, 0)
        grid.addLayout(mid, 1, 1)
        grid.addWidget(self.p_box, 1, 2)
        grid.setColumnStretch(0, 3)
        grid.setColumnStretch(1, 2)
        grid.setColumnStretch(2, 3)
        lay.addLayout(grid, 2)

        self.preview = QSvgWidget()
        white = self.preview.palette()  # white, not the system colour (dark themes)
        white.setColor(QPalette.Window, QColor("white"))
        self.preview.setPalette(white)
        self.preview.setAutoFillBackground(True)
        self.svg = None
        self.preview_area = QScrollArea()
        self.preview_area.setWidgetResizable(False)
        self.preview_area.setAlignment(Qt.AlignCenter)
        self.preview_area.setStyleSheet("QScrollArea { background: white; }")
        self.preview_area.setMinimumHeight(170)
        self.preview_area.setWidget(self.preview)
        self.preview_area.viewport().setPalette(white)
        self.preview_area.viewport().setAutoFillBackground(True)
        self.note = QLabel()
        self.note.setWordWrap(True)
        lay.addWidget(QLabel("Preview"))
        lay.addWidget(self.preview_area, 2)
        self.line = QLineEdit()
        self.line.setReadOnly(True)
        self.line.setToolTip("The scheme line this writes into the editor")
        lay.addWidget(self.line)
        lay.addWidget(self.note)

        row = QHBoxLayout()
        b_clear = QPushButton("Clear")
        b_clear.setToolTip("Start a new reaction")
        b_clear.clicked.connect(self.clear)
        self.b_put = QPushButton("Add to editor")
        self.b_put.setDefault(True)
        self.b_put.clicked.connect(self.put)
        b_copy = QPushButton("Copy SVG")
        b_copy.setToolTip("Copy the scheme in the preview to the clipboard as SVG\n"
                          "(paste into Inkscape, Word, PowerPoint ...)")
        b_copy.clicked.connect(self.copy_svg)
        b_close = QPushButton("Back to canvas")
        b_close.setToolTip("Go back to the canvas (the builder keeps what is in it)")
        b_close.clicked.connect(lambda: self.win.tabs.setCurrentWidget(self.win.canvas_panel))
        row.addWidget(b_clear)
        row.addStretch(1)
        row.addWidget(b_copy)
        row.addWidget(self.b_put)
        row.addWidget(b_close)
        lay.addLayout(row)

        self.timer = QTimer(self)
        self.timer.setSingleShot(True)
        self.timer.setInterval(700)
        self.timer.timeout.connect(self.update_preview)
        self.show_step(0)

    # ---- the reaction, step by step
    def load(self, segs, arrows, block=None, text=None):
        """Show a reaction; block/text: the editor line it came from (replaced on Update)."""
        self.segs = [list(s) for s in segs] or [[], []]
        self.arrows = [(list(a), list(b)) for a, b in arrows] or [([], [])]
        while len(self.segs) < len(self.arrows) + 1:
            self.segs.append([])
        self.edit_block = (block, text) if block is not None else None
        self.b_put.setText("Update line %d" % (block + 1) if block is not None else "Add to editor")
        self.show_step(0)

    def clear(self):
        self.load([[], []], [([], [])])

    def show_step(self, k):
        k = max(0, min(k, len(self.arrows) - 1))
        self.k = k
        n = len(self.arrows)
        self._loading = True
        self.r_box.setPlainText("\n".join(self.segs[k]))
        self.p_box.setPlainText("\n".join(self.segs[k + 1]))
        self.a_box.setPlainText("\n".join(self.arrows[k][0]))
        self.b_box.setPlainText("\n".join(self.arrows[k][1]))
        self._loading = False
        self.step_label.setText("Step %d of %d" % (k + 1, n))
        self.r_label.setText("Reactants" if k == 0 else "Starting materials (products of step %d)" % k)
        self.p_label.setText("Products" if k == n - 1 else "Products (start of step %d)" % (k + 2))
        self.b_prev.setEnabled(k > 0)
        self.b_next.setEnabled(k < n - 1)
        self.b_del.setEnabled(n > 1)
        self.update_preview()

    def add_step(self):
        self.arrows.insert(self.k + 1, ([], []))
        self.segs.insert(self.k + 2, [])
        self.show_step(self.k + 1)
        self.p_box.setFocus()

    def remove_step(self):
        """Remove the current arrow and what it led to (its products, unless
        a later step starts from them)."""
        if len(self.arrows) < 2:
            return
        k = self.k
        del self.arrows[k]
        del self.segs[k + 1]
        self.show_step(min(k, len(self.arrows) - 1))

    def _changed(self):
        if self._loading:
            return
        k = self.k
        self.segs[k] = builder_species(self.r_box.toPlainText())
        self.segs[k + 1] = builder_species(self.p_box.toPlainText())
        self.arrows[k] = ([t for t in self.a_box.toPlainText().splitlines() if t.strip()],
                          [t for t in self.b_box.toPlainText().splitlines() if t.strip()])
        self.timer.start()

    # ---- names -> SMILES (PubChem)
    def resolve(self, s):
        """'SMILES label' as it is; a name -> 'SMILES name' once known, else None."""
        if is_smiles(s.split()[0]):
            return s
        hit = self.cache.get(s.lower())
        return "%s %s" % (hit[0], s) if hit else None

    def _source_changed(self):
        self.failed = {}  # try the names that were not found again, on the new sources
        self.update_preview()

    def _lookup(self, names):
        if not names or (self._thread is not None and self._thread.isRunning()):
            return
        self.asking = {n.lower() for n in names}
        self._thread = NameThread(sorted(names), NAME_SOURCES[self.source.currentIndex()][1])
        self._thread.got.connect(self._looked_up)
        self._thread.start()

    def _looked_up(self, ok, bad):
        for name, smi, src in ok:
            self.cache[name.lower()] = (smi, src)
        for name, err in bad:
            self.failed[name.lower()] = err
        self.asking = set()
        self.update_preview()

    # ---- preview and output
    def _problems(self):
        """(unknown names, names PubChem did not find, syntax warnings)."""
        unknown, missing, warn = [], [], []
        for seg in self.segs:
            for s in seg:
                if self.resolve(s) is None:
                    (missing if s.lower() in self.failed else unknown).append(s)
                if " + " in s or "->" in s:
                    warn.append("'%s': a species cannot contain ' + ' or '->'" % s)
        for a, b in self.arrows:
            for t in a + b:
                if "|" in t or "]->" in t:
                    warn.append("'%s': '|' and ']->' cannot be used on the arrow" % t)
        return unknown, missing, warn

    def update_preview(self):
        unknown, missing, warn = self._problems()
        todo = {s for s in unknown if s.lower() not in self.asking}
        if todo:
            self._lookup(todo)
        elif unknown and not self.asking:  # asked while another lookup ran: ask again soon
            self.timer.start()
        line = builder_line(self.segs, self.arrows, lambda s: self.resolve(s) or "?")
        self.line.setText(line)
        notes = []
        if unknown:
            notes.append("Looking up (%s): %s" % (self.source.currentText(), ", ".join(unknown)))
        if missing:
            notes.append("<span style='color:#b00020'>Not found: %s. Write its SMILES instead, or "
                         "look it up elsewhere.</span>" % "; ".join(
                             "%s (%s)" % (m, self.failed.get(m.lower(), "")) for m in missing))
        found = ["%s → %s (%s)" % (s, self.cache[s.lower()][0], self.cache[s.lower()][1])
                 for seg in self.segs for s in seg if s.lower() in self.cache]
        if found:
            notes.append("<span style='color:#666'>Looked up: %s</span>" % "; ".join(found))
        notes += ["<span style='color:#b00020'>%s</span>" % w for w in warn]
        empty = not self.segs[0] or not any(self.segs[1:])
        if empty:
            notes.append("Fill in at least a reactant and a product.")
        self.note.setText("<br>".join(notes))
        self.b_put.setEnabled(not (unknown or missing or warn or empty))
        if unknown or missing or empty:
            self._show_svg(None)
            return
        try:
            nodes = parse_scheme(line)
            svg = self.win._draw_scheme(nodes, [], self.win.scheme_template, self.win.hetero.currentText())
            self._show_svg(svg)
        except Exception as e:  # noqa: BLE001
            self._show_svg(None)
            self.note.setText("<span style='color:#b00020'>%s</span>" % str(e).replace("\n", " "))
            self.b_put.setEnabled(False)

    def copy_svg(self):
        if self.svg is None:
            self.win.statusBar().showMessage("Nothing to copy yet: fill in the reaction first", 4000)
            return
        self.win._to_clipboard(self.svg, "the reaction scheme")

    def _show_svg(self, svg):
        self.svg = svg
        if svg is None:
            self.preview.load(QByteArray(b'<svg xmlns="http://www.w3.org/2000/svg" width="1" height="1"/>'))
            self.preview.setFixedSize(1, 1)
            return
        self.preview.load(qt_svg(svg))
        size = self.preview.renderer().defaultSize()
        z = self.win.zoom.value()
        self.preview.setFixedSize(QSize(int(size.width() * z), int(size.height() * z)))

    def put(self):
        unknown, missing, warn = self._problems()
        if unknown or missing or warn:
            return
        line = builder_line(self.segs, self.arrows, self.resolve)
        ed = self.win.editor
        if self.edit_block is not None:
            n, old = self.edit_block
            blk = ed.document().findBlockByNumber(n)
            if blk.isValid() and blk.text() == old:
                cur = QTextCursor(blk)  # the whole line (block), not its wrapped first row
                cur.movePosition(QTextCursor.EndOfBlock, QTextCursor.KeepAnchor)
                cur.insertText(line)
                self.edit_block = (n, line)
                self.win.render()
                self.win.statusBar().showMessage("Updated line %d" % (n + 1), 4000)
                return
            self.edit_block = None  # the line changed meanwhile: add a new one
            self.b_put.setText("Add to editor")
        text = ed.toPlainText()
        ed.setPlainText(text + ("" if not text or text.endswith("\n") else "\n") + line + "\n")
        n = ed.document().blockCount() - 2
        self.edit_block = (n, line)
        self.b_put.setText("Update line %d" % (n + 1))
        self.win.render()
        self.win.statusBar().showMessage("Added the reaction as line %d" % (n + 1), 4000)


class MainWindow(QMainWindow):
    def __init__(self, smi_path=None):
        super().__init__()
        self.setWindowTitle("ChemRD %s" % __version__)
        self.resize(1440, 760)
        self.results = []  # (name, svg or None, error or None)
        self.tiles = []
        self.selected = None

        # ---- left panel: input + options
        self.editor = QPlainTextEdit()
        self.editor.setPlaceholderText("SMILES  name  (optional rotation in degrees), one per line")
        font = self.editor.font()
        font.setFamily("monospace")
        self.editor.setFont(font)

        self.core = QLineEdit("auto")
        self.core.setPlaceholderText("auto (default), a SMILES/SMARTS, or none")
        self.core.setToolTip(
            "auto (or empty): align on the largest skeleton shared by all molecules;\n"
            "  one molecule or nothing shared: straighten its longest chain\n"
            "typed SMILES/SMARTS (e.g. OCCCCCCO, c1ccoc1): always used instead\n"
            "none: no alignment")
        self.hetero = QComboBox()
        self.hetero.addItems(["up", "down", "free"])
        self.zoom = QDoubleSpinBox()
        self.zoom.setRange(0.5, 4.0)
        self.zoom.setSingleStep(0.25)
        self.zoom.setValue(1.5)
        self.zoom.setSuffix(" x")
        self.cols = QSpinBox()
        self.cols.setRange(1, 10)
        self.cols.setValue(3)

        self.level = QCheckBox("Level chain ends (small tilt)")
        self.level.setToolTip("An even-length zigzag has its two ends half a step apart;\n"
                              "this tilts the drawing slightly so they sit at the same height")
        self.flip_v = QCheckBox("Flip vertical")
        self.flip_h = QCheckBox("Flip horizontal")
        self.cip = QCheckBox("Show CIP labels (R/S, E/Z)")
        self.scheme_names = QCheckBox("Names under structures in schemes")
        self.scheme_names.setChecked(True)
        self.btn_example = QPushButton("Example")
        self.btn_example.setCheckable(True)
        self.btn_example.setToolTip("Show an example of molecules, schemes and branches with\n"
                                    "the syntax explained; press again to go back to your own\n"
                                    "text and canvas (changes made to the example are dropped)")
        self.btn_example.toggled.connect(self.toggle_example)
        self._stash = None
        self.btn_builder = QPushButton("Reaction builder")
        self.btn_builder.setToolTip("Write a reaction in boxes: reactants, reagents above and below\n"
                                    "the arrow, products, step by step, with a live preview. Names\n"
                                    "are looked up on PubChem. With the cursor on a scheme line,\n"
                                    "that line is loaded to edit it")
        self.btn_builder.clicked.connect(self.open_builder)
        self.lookup_edit = QLineEdit()
        self.lookup_edit.setPlaceholderText("PubChem name or CAS; separate several with ;")
        self.btn_lookup = QPushButton("Add from PubChem")
        self.btn_lookup.clicked.connect(self.lookup)
        self.lookup_edit.returnPressed.connect(self.lookup)
        lrow = QHBoxLayout()
        lrow.addWidget(self.lookup_edit, 1)
        lrow.addWidget(self.btn_lookup)
        self._thread = None

        form = QFormLayout()
        # journal style: a preset, or Custom with its four values
        self.style = QComboBox()
        self.style.addItems(list(STYLES) + ["Custom"])
        self.st_bond, self.st_line = QDoubleSpinBox(), QDoubleSpinBox()
        self.st_font, self.st_space = QSpinBox(), QSpinBox()
        for w, lo, hi, step, suf, tip in (
                (self.st_bond, 4.0, 40.0, 0.1, " pt", "Bond length (1 cm = 28.35 pt)"),
                (self.st_line, 0.1, 3.0, 0.05, " pt", "Line width"),
                (self.st_font, 4, 24, 1, " pt", "Atom label and text size (whole points)"),
                (self.st_space, 5, 40, 1, " %", "Double bond spacing, % of the bond length")):
            w.setRange(lo, hi)
            w.setSingleStep(step)
            w.setSuffix(suf)
            w.setToolTip(tip)
            w.valueChanged.connect(self._style_values)
        self.st_line.setDecimals(2)
        srow = QGridLayout()
        srow.setContentsMargins(0, 0, 0, 0)
        for n, (lab, w) in enumerate((("Bond", self.st_bond), ("Line", self.st_line),
                                      ("Labels", self.st_font), ("Spacing", self.st_space))):
            srow.addWidget(QLabel(lab), n // 2, (n % 2) * 2)
            srow.addWidget(w, n // 2, (n % 2) * 2 + 1)
        srow.setColumnStretch(1, 1)
        srow.setColumnStretch(3, 1)
        self.style.currentTextChanged.connect(self._style_preset)
        self._style_preset("ACS 1996")
        form.addRow("Journal style", self.style)
        form.addRow(srow)
        form.addRow("Align on core", self.core)
        form.addRow("Heteroatom", self.hetero)
        form.addRow("Preview zoom", self.zoom)
        form.addRow("Columns", self.cols)
        form.addRow(self.level)
        form.addRow(self.flip_v)
        form.addRow(self.flip_h)
        form.addRow(self.cip)
        form.addRow(self.scheme_names)

        btn_open = QPushButton("Open .smi")
        btn_save = QPushButton("Save .smi")
        btn_export = QPushButton("Export all SVGs...")
        self.live = QCheckBox("Live update while typing")
        btn_run = QPushButton("Run  (Ctrl+Enter)")
        btn_run.setDefault(True)
        btn_copy = QPushButton("Copy SVG (selection / selected tile)")
        btn_copy_all = QPushButton("Copy whole canvas as one SVG")
        btn_run.clicked.connect(self.render)
        btn_copy.clicked.connect(self.copy_selected)
        btn_copy_all.clicked.connect(self.copy_all)
        QShortcut(QKeySequence("Ctrl+Return"), self, self.render)
        QShortcut(QKeySequence("Ctrl+Enter"), self, self.render)
        btn_open.clicked.connect(self.open_smi)
        btn_save.clicked.connect(self.save_smi)
        btn_export.clicked.connect(self.export_all)

        row = QHBoxLayout()
        row.addWidget(btn_open)
        row.addWidget(btn_save)

        left = QWidget()
        lv = QVBoxLayout(left)
        head = QHBoxLayout()
        head.addWidget(QLabel("Molecules"))
        head.addStretch(1)
        head.addWidget(self.btn_builder)
        head.addWidget(self.btn_example)
        lv.addLayout(head)
        lv.addWidget(self.editor, 1)
        lv.addLayout(lrow)
        lv.addLayout(form)
        lv.addWidget(self.live)
        lv.addWidget(btn_run)
        lv.addWidget(btn_copy)
        lv.addWidget(btn_copy_all)
        lv.addLayout(row)
        lv.addWidget(btn_export)

        # ---- right panel: preview grid
        self.grid_host = QWidget()
        self.grid = QGridLayout(self.grid_host)
        self.grid.setAlignment(Qt.AlignTop | Qt.AlignLeft)
        self.grid.setSpacing(12)
        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setWidget(self.grid_host)

        self.canvas_panel = CanvasPanel(self._canvas_entry,
                                        lambda t: self.statusBar().showMessage(t, 5000))
        self.canvas = self.canvas_panel.view
        self.canvas.set_zoom = lambda z: self.canvas.setTransform(
            self.canvas.transform().fromScale(z, z))
        self.canvas.set_zoom(self.zoom.value())
        self.tabs = QTabWidget()
        self.tabs.addTab(self.canvas_panel, "Canvas")
        self.tabs.addTab(scroll, "Tiles (errors, stereo badges)")
        self.builder = ReactionBuilder(self)
        self.tabs.addTab(self.builder, "Reaction builder")
        self.btn_props = QPushButton("Properties")
        self.btn_props.setCheckable(True)
        self.btn_props.setToolTip("Show or hide the properties and mass spectra panel\n"
                                  "for the selected molecule")
        self.tabs.setCornerWidget(self.btn_props, Qt.TopRightCorner)

        say = lambda t: self.statusBar().showMessage(t, 6000)
        self.props = PropertiesPanel(self.canvas, self.add_line, say)
        self.canvas.scene().selectionChanged.connect(self.props.from_canvas)
        self.canvas.on_struct = self.props.struct_changed
        self.canvas.on_duplicate = self.duplicate
        sc = QShortcut(QKeySequence("Ctrl+D"), self.canvas_panel)
        sc.setContext(Qt.WidgetWithChildrenShortcut)
        sc.activated.connect(self.duplicate)

        split = QSplitter()
        split.addWidget(left)
        split.addWidget(self.tabs)
        split.addWidget(self.props)
        split.setStretchFactor(1, 1)
        split.setSizes([330, 760, 350])
        self.split = split
        self.props.hide()
        self.btn_props.toggled.connect(self.toggle_props)
        central = QWidget()
        cv = QVBoxLayout(central)
        cv.setContentsMargins(0, 0, 0, 0)
        cv.setSpacing(0)
        cv.addWidget(split, 1)
        self.symbols = SymbolBar(self.canvas, lambda t: self.statusBar().showMessage(t, 5000))
        cv.addWidget(self.symbols)
        self.setCentralWidget(central)

        # ---- live update with a short debounce
        self.timer = QTimer(self, singleShot=True, interval=350)
        self.timer.timeout.connect(self.render)
        self.editor.textChanged.connect(self._maybe_live)
        self.core.textChanged.connect(self._maybe_live)
        self.hetero.currentIndexChanged.connect(self.timer.start)
        self.zoom.valueChanged.connect(self.timer.start)
        self.zoom.valueChanged.connect(lambda z: self.canvas.set_zoom(z))
        self.cols.valueChanged.connect(self.timer.start)
        for cb in (self.level, self.flip_v, self.flip_h, self.cip, self.scheme_names):
            cb.toggled.connect(self.timer.start)

        self.editor.setPlaceholderText(
            "One molecule per line:  SMILES  name\n\n"
            "OCc1ccc(C=O)o1  HMF\n"
            "OCc1ccc(C=O)o1 HMF -[H_2 | Pd/C]-> OCc1ccc(CO)o1 BHMF\n\n"
            "then Run (Ctrl+Enter). Press Example for more.")
        if smi_path:
            self.load_file(smi_path)
        self.render()

    def open_builder(self):
        """Show the reaction builder tab; with the cursor on a scheme line, load it."""
        blk = self.editor.textCursor().block()
        parts = builder_parts(blk.text())
        if parts:
            self.builder.load(*parts, block=blk.blockNumber(), text=blk.text())
        self.tabs.setCurrentWidget(self.builder)

    def scheme_template(self, smiles):
        """The alignment template render() would pick for these SMILES."""
        txt = self.core.text().strip()
        low = txt.lower()
        if low in ("", "auto"):
            return auto_template(smiles, self.hetero.currentText()) or "chain"
        if low == "none":
            return None
        try:
            return make_template(txt)
        except ValueError:
            return None

    def toggle_example(self, on):
        """Example on: keep the user's text and canvas aside and show EXAMPLE;
        off: bring them back."""
        if on:
            self._stash = (self.editor.toPlainText(), json.loads(json.dumps(self.canvas.state)))
            self.canvas.load_state({})
            self.editor.setPlainText(EXAMPLE)
        else:
            text, state = self._stash or ("", {})
            self._stash = None
            self.canvas.load_state(state)
            self.editor.setPlainText(text)
        self.render()

    def duplicate(self):
        """Ctrl+D: copy the selected molecules (a new editor line each, named
        "name 2", "name 3" ..., with all their canvas edits), arrows and texts,
        placed to the right of the selection."""
        cv = self.canvas
        sel = cv.scene().selectedItems()
        if not sel:
            self.statusBar().showMessage("Select what to duplicate (molecules, arrows, texts)", 5000)
            return
        text = self.editor.toPlainText()
        lines = line_keys(text)
        mols = [it for it in sel if isinstance(it, MolItem) and it.key in lines]
        skipped = sum(isinstance(it, MolItem) and it.key not in lines for it in sel)
        taken = {v[1] for v in lines.values()} | set(cv.svgs)
        names, new_lines = {}, []
        for it in sorted(mols, key=lambda i: lines[i.key][0]):
            _, name, smi, angle = lines[it.key]
            m = re.match(r"^(.*\S)\s+(\d+)$", name)
            base, k = (m.group(1), int(m.group(2)) + 1) if m else (name, 2)
            while "%s %d" % (base, k) in taken:
                k += 1
            new = "%s %d" % (base, k)
            taken.add(new)
            names[it.key] = new
            new_lines.append("%s  %s%s" % (smi, new, " (%g)" % angle if angle else ""))
        r = QRectF()
        for it in sel:
            r = r.united(it.sceneBoundingRect())
        before = cv.snapshot()
        n_old = (len(cv.state["texts"]), len(cv.state["arrows"]))
        extra = cv.duplicate(names, r.width() + 30.0, 0.0)
        if new_lines:  # through the cursor, so the editor's own undo can take them back
            cur = QTextCursor(self.editor.document())
            cur.movePosition(QTextCursor.End)
            cur.insertText(("" if not text or text.endswith("\n") else "\n")
                           + "\n".join(new_lines) + "\n")
            self.render()
        elif extra:
            cv.rebuild()
        cv.push_undo(before)
        cv.scene().clearSelection()
        for new in names.values():
            if new in cv.mols:
                cv.mols[new].setSelected(True)
        fresh = {id(m) for m in cv.state["texts"][n_old[0]:] + cv.state["arrows"][n_old[1]:]}
        for it in cv.texts + cv.arrows:
            if id(it.m) in fresh:
                it.setSelected(True)
        msg = "Duplicated %d molecule%s" % (len(names), "" if len(names) == 1 else "s")
        if extra:
            msg += " and %d arrow%s/text%s" % (extra, "" if extra == 1 else "s", "" if extra == 1 else "s")
        if skipped:
            msg += "; schemes cannot be duplicated: copy their line in the editor"
        self.statusBar().showMessage(msg, 6000)

    def toggle_props(self, on):
        sizes = self.split.sizes()
        self.props.setVisible(on)
        if on:
            self.props.catch_up()
        if on and sizes[2] == 0:  # give it room again, taken from the canvas
            w = 350
            self.split.setSizes([sizes[0], max(200, sizes[1] - w), w])

    # ---- rendering
    def _draw(self, smi, template, hetero, angle):
        """One molecule through the whole pipeline -> (svg, stereo badge)."""
        m, badge = self._prepare(smi, template, hetero, angle)
        return render_mol(m, None, self.cip.isChecked())[0], badge

    def _prepare(self, smi, template, hetero, angle):
        """SMILES -> (molecule with its final 2D layout, stereo badge)."""
        m = build(smi, template, hetero)
        if self.level.isChecked():
            level_ends(m)
        flip_coords(m, self.flip_h.isChecked(), self.flip_v.isChecked())
        rotate_coords(m, angle)  # last, so (90) is the final on-screen angle
        badge = stereo_badge(m)
        if m.HasProp("unaligned"):
            note = "not aligned: the shared layout would draw its E/Z geometry wrongly"
            badge = (("%s | not aligned" % badge[0]) if badge else "not aligned (E/Z)",
                     True, (badge[2] + "\n" if badge else "") + note)
        return m, badge

    def _draw_scheme(self, nodes, branches, pick, hetero):
        """Reaction scheme (main line plus its > branch lines) -> one SVG.
        All species are aligned among themselves (small ones like NH3 are
        simply drawn on their own)."""
        for b in branches:
            if "error" in b:
                raise ValueError(b["error"])
        big = []
        for n in nodes + [n for b in branches for n in b["nodes"]]:
            if n["type"] == "sp":
                mol = Chem.MolFromSmiles(n["smi"])
                if mol is not None and mol.GetNumHeavyAtoms() >= 3:
                    big.append(n["smi"])
        template = pick(big)

        def draw_all(lst):
            return [self._draw_node(n, template, hetero) for n in lst]

        segs, drawn = [draw_all(nodes)], []
        for b in branches:
            parent = find_species(segs, b["ref"])
            if parent is None:
                raise ValueError("branch: no species '%s' earlier in this scheme\n"
                                 "(give its name or SMILES)" % b["ref"])
            segs.append(draw_all(b["nodes"]))
            drawn.append({"parent": parent, "dir": b["dir"], "nodes": segs[-1],
                          "arrow": self._draw_node(b["arrow"], template, hetero)})
        return compose_scheme(segs[0], self.scheme_names.isChecked(), size=style_font(),
                              branches=drawn)

    def _draw_node(self, n, template, hetero):
        """Scheme node -> copy with "svg" keys for its structures."""
        if n["type"] == "sp":
            try:
                svg, _ = self._draw(n["smi"], template, hetero, n["angle"])
            except Exception as e:  # noqa: BLE001
                raise ValueError("%s: %s" % (n["name"] or n["smi"], e))
            return dict(n, svg=svg)
        if n["type"] == "arrow":
            n = dict(n)
            for key in ("above", "below"):
                ents = []
                for t in n[key]:
                    if t.startswith("@"):  # "@SMILES" = a structure on the arrow
                        _, smi, angle = parse_entry(t[1:].strip(), 0)
                        try:
                            ents.append({"svg": self._draw(smi, None, hetero, angle)[0]})
                        except Exception as e:  # noqa: BLE001
                            raise ValueError("%s: %s" % (smi, e))
                    else:
                        ents.append(t)
                n[key] = ents
        return n

    def render(self):
        while self.grid.count():
            w = self.grid.takeAt(0).widget()
            if w:
                w.setParent(None)  # hide immediately, not at next event loop
                w.deleteLater()

        self.results, self.tiles, self.selected = [], [], None
        items = parse_document(self.editor.toPlainText())
        hetero = self.hetero.currentText()
        txt = self.core.text().strip()
        low = txt.lower()
        typed, core_ok = None, True
        if low not in ("", "auto", "none"):
            try:
                typed = make_template(txt)
            except ValueError as e:
                core_ok = False
                self.statusBar().showMessage(str(e))

        def pick(smiles):  # typed core always wins over auto
            if low in ("", "auto"):
                return auto_template(smiles, hetero) or "chain"
            return typed  # None for "none" / a bad core

        mol_template = pick([it[2] for it in items if it[0] == "mol"])
        kinds, nscheme, molobj = [], 0, {}
        for it in items:
            if it[0] == "mol":
                _, name, smi, angle = it
                kinds.append("mol")
                try:
                    m, badge = self._prepare(smi, mol_template, hetero, angle)
                    svg = render_mol(m, None, self.cip.isChecked())[0]
                    self.results.append((name, svg, None, badge))
                    molobj[len(self.results) - 1] = m
                except Exception as e:  # noqa: BLE001
                    self.results.append((name, None, "%s\n%s" % (e, smi), None))
            elif it[0] == "error":
                kinds.append("scheme")
                self.results.append(("error", None, it[1], None))
            else:
                nscheme += 1
                kinds.append("scheme")
                name = "scheme_%d" % nscheme
                try:
                    self.results.append(
                        (name, self._draw_scheme(it[1], it[2], pick, hetero), None, None))
                except Exception as e:  # noqa: BLE001
                    self.results.append((name, None, str(e), None))

        ncol = self.cols.value()
        row = col = 0
        for (name, svg, err, badge), kind in zip(self.results, kinds):
            tile = Tile(name, svg, err, self.zoom.value(), self.select_tile,
                        self.copy_svg, badge)
            self.tiles.append(tile)
            if kind == "scheme":  # a scheme gets a row of its own
                if col:
                    row, col = row + 1, 0
                self.grid.addWidget(tile, row, 0, 1, ncol, Qt.AlignLeft)
                row += 1
            else:
                self.grid.addWidget(tile, row, col)
                col += 1
                if col >= ncol:
                    row, col = row + 1, 0

        keys, seen = [], {}
        for j, (name, svg, _, _) in enumerate(self.results):  # canvas keys: unique names
            seen[name] = seen.get(name, 0) + 1
            if svg is not None:
                keys.append((name if seen[name] == 1 else "%s#%d" % (name, seen[name]),
                             svg, molobj.get(j)))
        self.canvas.cip = self.cip.isChecked()
        self.canvas.set_items(keys)
        self.props.after_render()

        if core_ok:
            nbad = sum(1 for r in self.results if r[1] is None)
            msg = "%d items" % len(self.results)
            if nbad:
                msg += ", %d with errors (shown in the Tiles tab)" % nbad
            self.statusBar().showMessage(msg)

    def _style_preset(self, name):
        """Show a preset's values (editable only for Custom) and draw with it."""
        custom = name == "Custom"
        if not custom:
            st = STYLES[name]
            for w, v in ((self.st_bond, st["bond"]), (self.st_line, st["line"]),
                         (self.st_font, int(st["font"])), (self.st_space, round(st["spacing"] * 100))):
                w.blockSignals(True)
                w.setValue(v)
                w.blockSignals(False)
            self.style.setToolTip(st["source"])
        else:
            self.style.setToolTip("Your own values: bond length, line width, label size and "
                                  "double bond spacing")
        for w in (self.st_bond, self.st_line, self.st_font, self.st_space):
            w.setEnabled(custom)
        self._style_values()

    def _style_values(self):
        name = self.style.currentText()
        set_style(name, {"bond": self.st_bond.value(), "line": self.st_line.value(),
                         "font": self.st_font.value(), "spacing": self.st_space.value() / 100.0}
                  if name == "Custom" else None)
        if hasattr(self, "timer"):
            self.timer.start()

    def style_dict(self):
        d = {"name": self.style.currentText()}
        if d["name"] == "Custom":
            d.update(bond=self.st_bond.value(), line=self.st_line.value(),
                     font=self.st_font.value(), spacing=self.st_space.value() / 100.0)
        return d

    def apply_style(self, d):
        name = (d or {}).get("name", "ACS 1996")
        if name == "Custom":
            for w, k, f in ((self.st_bond, "bond", float), (self.st_line, "line", float),
                            (self.st_font, "font", int), (self.st_space, "spacing", None)):
                if k in d:
                    w.blockSignals(True)
                    w.setValue(round(d[k] * 100) if f is None else f(d[k]))
                    w.blockSignals(False)
        if self.style.findText(name) < 0:
            name = "ACS 1996"
        if self.style.currentText() == name:
            self._style_preset(name)
        else:
            self.style.setCurrentText(name)

    def _canvas_entry(self, text):
        """'@SMILES (deg)' in a canvas arrow label -> a drawn structure."""
        _, smi, angle = parse_entry(text[1:].strip(), 0)
        return {"svg": self._draw(smi, None, self.hetero.currentText(), angle)[0]}

    # ---- actions
    def lookup(self):
        names = [n.strip() for n in self.lookup_edit.text().split(";") if n.strip()]
        if not names or (self._thread is not None and self._thread.isRunning()):
            return
        self.btn_lookup.setEnabled(False)
        self.statusBar().showMessage("Looking up %s on PubChem ..." % "; ".join(names))
        self._thread = LookupThread(names)
        self._thread.got.connect(self._lookup_done)
        self._thread.start()

    def _lookup_done(self, ok, bad):
        self.btn_lookup.setEnabled(True)
        if ok:
            text = self.editor.toPlainText()
            if text and not text.endswith("\n"):
                text += "\n"
            text += "".join("%s  %s\n" % (smi, name) for name, smi in ok)
            self.editor.setPlainText(text)
            self.lookup_edit.clear()
            self.render()
        if bad:
            self.statusBar().showMessage("PubChem lookup failed - " + " | ".join(bad), 12000)
        elif ok:
            self.statusBar().showMessage("Added %d from PubChem" % len(ok), 4000)

    def _maybe_live(self):
        if self.live.isChecked():
            self.timer.start()

    def select_tile(self, tile):
        if self.selected is not None:
            self.selected.set_selected(False)
        self.selected = tile
        tile.set_selected(True)
        if self.canvas.molobjs.get(tile.name) is not None:
            self.props.set_mol(tile.name, self.canvas.molobjs[tile.name])

    def add_line(self, line):
        """Append a molecule line to the editor and draw."""
        t = self.editor.toPlainText().rstrip("\n")
        self.editor.setPlainText(t + "\n" + line + "\n")
        self.render()
        self.statusBar().showMessage("Added to the editor: " + line, 5000)

    def _to_clipboard(self, svg, label):
        mime = QMimeData()
        mime.setData("image/svg+xml", QByteArray(svg.encode()))
        mime.setText(svg)
        QApplication.clipboard().setMimeData(mime)
        self.statusBar().showMessage("Copied %s as SVG to clipboard" % label, 4000)

    def copy_svg(self, tile):
        self.select_tile(tile)
        self._to_clipboard(tile.svg, tile.name)

    def copy_selected(self):
        if self.tabs.currentWidget() is self.builder:
            self.builder.copy_svg()
            return
        if self.tabs.currentWidget() is self.canvas_panel:
            svg = self.canvas.export_svg(selected_only=True)
            if svg is None:
                self.statusBar().showMessage(
                    "Select something on the canvas first, or copy the whole canvas", 4000)
            else:
                self._to_clipboard(svg, "the selection")
            return
        good = [t for t in self.tiles if t.svg is not None]
        if self.selected is not None:
            self.copy_svg(self.selected)
        elif len(good) == 1:
            self.copy_svg(good[0])
        else:
            self.statusBar().showMessage("Click a tile to select it first, or use Copy all", 4000)

    def copy_all(self):
        svg = self.canvas.export_svg()
        if svg:
            self._to_clipboard(svg, "the canvas")

    def load_file(self, path):
        if self.btn_example.isChecked():  # the file replaces the example
            self._stash = None
            self.btn_example.blockSignals(True)
            self.btn_example.setChecked(False)
            self.btn_example.blockSignals(False)
        with open(path, encoding="utf-8") as fh:
            text, style = split_style(fh.read())
        text, state = split_canvas_state(text)
        self.apply_style(style)
        self.canvas.load_state(state)
        self.editor.setPlainText(text)
        self.setWindowTitle("ChemRD %s - %s" % (__version__, os.path.basename(path)))

    def open_smi(self):
        path, _ = QFileDialog.getOpenFileName(
            self, "Open SMILES file", "", "SMILES (*.smi *.txt);;All files (*)")
        if path:
            self.load_file(path)
            self.render()

    def save_smi(self):
        path, _ = QFileDialog.getSaveFileName(
            self, "Save SMILES file", "molecules.smi", "SMILES (*.smi)")
        if path:
            with open(path, "w", encoding="utf-8") as fh:
                fh.write(join_canvas_state(self.editor.toPlainText(), self.canvas.state,
                                           self.style_dict()))
            self.statusBar().showMessage("Saved " + path, 3000)

    def export_all(self):
        good = [(r[0], r[1]) for r in self.results if r[1] is not None]
        if not good:
            QMessageBox.information(self, "Export", "Nothing to export.")
            return
        outdir = QFileDialog.getExistingDirectory(self, "Export SVGs to folder")
        if not outdir:
            return
        canvas = self.canvas.export_svg()
        if canvas:
            good.append(("canvas", canvas))
        for name, svg in good:
            safe = "".join(c if c.isalnum() or c in "-_." else "_" for c in name)
            with open(os.path.join(outdir, safe + ".svg"), "w", encoding="utf-8") as fh:
                fh.write(svg)
        self.statusBar().showMessage(
            "Exported %d SVGs (canvas.svg is the whole canvas) to %s" % (len(good), outdir), 5000)


def selftest():
    """Headless smoke test for a frozen build: python/exe --selftest"""
    app = QApplication([])
    win = MainWindow()
    win.editor.setPlainText("OC[C@@H](O)[C@@H](O)[C@H](O)[C@@H](O)CO sorbitol\nCC(=O)O acetic_acid\n"
                            "O=Cc1ccco1 f + N NH_3 -[MeOH | 25 C]-> N=Cc1ccco1 i -> NCc1ccco1 a\n"
                            "> f -[O_2]-> OC(=O)c1ccco1 acid\n>^ i -> CNCc1ccco1 m\n")
    win.render()
    ok = len(win.tiles) == 3 and all(r[1] and "<svg" in r[1] for r in win.results)
    ok = ok and "<text" in win.results[2][1] and win.results[2][1].count("<polygon") == 4
    ok = ok and win.results[0][3] is not None and pubchem_ok_parse() and nist_ok_parse()
    line = "O=Cc1ccco1 furfural + N -[MeOH | 25 °C]-> N=Cc1ccco1 imine -[H_2]-> NCc1ccco1 (90)"
    parts = builder_parts(line)  # reaction builder: scheme line -> boxes -> the same line
    ok = ok and parts is not None and builder_line(*parts) == line and builder_parts("> a -> b") is None
    cv = win.canvas  # canvas: an arrow between two molecules, saved and restored
    k = list(cv.mols)
    cv.state["arrows"].append({"kind": "equilibrium", "a": {"key": k[0], "off": [5, 5]},
                               "b": {"pos": [-80, -60]}, "above": ["H_2"], "below": []})
    cv.rebuild()
    text, state = split_canvas_state(join_canvas_state(win.editor.toPlainText(), cv.state))
    ok = ok and len(cv.mols) == 3 and state == json.loads(json.dumps(cv.state))
    ok = ok and (cv.export_svg() or "").count("<polygon") >= 6
    it = cv.mols["acetic_acid"]  # structure edits: lone pairs, rotation of a group
    cv.set_atom_sel("acetic_acid", {2, 3})
    cv.toggle_atoms("lp")
    xy = cv.coords(it)
    cv.rotate_by(30)
    new = cv.coords(it)  # the two O turn about the C they hang on
    ok = ok and it.svg.count("<circle") == 8 and math.dist(new[1], xy[1]) < 1e-3
    ok = ok and math.dist(new[3], xy[3]) > 0.3 and abs(math.dist(new[3], new[1]) - math.dist(xy[3], xy[1])) < 1e-3
    cv.set_atom_sel(None, set())  # clean up a whole molecule: unit bonds, same place
    cv.scene().clearSelection()
    it.setSelected(True)
    cv.cleanup()
    c = cv.coords(it)
    lens = [math.dist(c[b.GetBeginAtomIdx()], c[b.GetEndAtomIdx()]) for b in it.mol.GetBonds()]
    ok = ok and max(lens) / min(lens) < 1.05
    win.style.setCurrentText("Nature")  # journal style: 0.381 cm bonds, 6 pt labels
    win.render()
    ok = ok and all(r[1] for r in win.results) and 'font-size="6"' in win.results[2][1]
    win.style.setCurrentText("ACS 1996")
    win.render()
    cv.scene().clearSelection()  # properties panel: a molecule's data, pasted below it
    cv.mols["acetic_acid"].setSelected(True)
    win.btn_props.setChecked(True)
    p = win.props
    ok = ok and p.key == "acetic_acid" and p.tree.topLevelItemCount() >= 6
    cv.load_state({})
    cv.rebuild()
    p.paste_props()
    t = next((x for x in cv.texts if x.m.get("mol") == "acetic_acid"), None)
    ok = ok and t is not None and t.m["text"].startswith("C_2H_4O_2\nMW 60.05")
    if t is not None:
        y0 = t.y()
        cv.mols["acetic_acid"].moveBy(0, 30)
        ok = ok and abs(t.y() - y0 - 30) < 0.1  # positions are kept to 0.1
    m = Chem.MolFromSmiles("CC(=O)Oc1ccccc1C(=O)O")  # aspirin: [M+H]+ 181.0495, ketene loss
    ion = next(i for i in mol_ions(m) if i[0] == "[M + H]^+")
    ok = ok and abs(ion_mz(ion[1], ion[2]) - 181.0495) < 1e-4
    ok = ok and abs(isotope_pattern(ion[1], ion[2])[1][1] - 10.0) < 0.3
    fr = fragment_ions(m, mol_ions(m)[0])
    ok = ok and any(abs(f["mz"] - 138.0311) < 1e-3 for f in fr)
    it = cv.mols.get("acetic_acid")  # structure edits: proton off, bond orders, join
    if it is not None:
        cv.erase(("h", it, 3))
        it = cv.mols["acetic_acid"]
        ok = ok and Chem.MolToSmiles(it.mol) == "CC(=O)[O-]" and not it.bad
        cv.cycle_bond(it, 0, 1)
        cv.cycle_bond(it, 0, 1, lower=True)
        ok = ok and Chem.MolToSmiles(cv.mols["acetic_acid"].mol) == "CC(=O)[O-]"
        cv.undo()
        cv.undo()
        cv.undo()
        ok = ok and Chem.MolToSmiles(cv.mols["acetic_acid"].mol) == "CC(=O)O"
    cv.scene().clearSelection()  # Ctrl+D: a new editor line, the edits copied
    if "acetic_acid" in cv.mols:
        cv.erase(("h", cv.mols["acetic_acid"], 3))
        cv.mols["acetic_acid"].setSelected(True)
        win.duplicate()
        dup = cv.mols.get("acetic_acid 2")
        ok = ok and dup is not None and Chem.MolToSmiles(dup.mol) == "CC(=O)[O-]"
        ok = ok and "acetic_acid 2" in win.editor.toPlainText()
    m = Chem.RWMol(struct_mol(struct_of(Chem.MolFromSmiles("CC(C)=O.[OH-]"))))
    Chem.Kekulize(m, clearAromaticFlags=True)
    form_bond(m, 4, 1)
    break_bond(m, 1, 3)
    ok = ok and Chem.MolToSmiles(struct_mol(struct_of(m))) == "CC(C)([O-])O"
    try:  # LaTeX in text, if matplotlib is installed
        import matplotlib  # noqa: F401
        el = text_svg('a l"\\Delta G^\\circ_{298}" b', 0, 0, 10)
        ok = ok and "<path" in el and text_width('l"\\frac{1}{2}"', 10) > 0
    except ImportError:
        pass
    print("selftest:", "OK" if ok else "FAILED")
    return 0 if ok else 1


def nist_ok_parse():
    """Offline check of the NIST WebBook parsers (a table, an IR list, a JCAMP file)."""
    page = ('<table class="data" aria-label="One dimensional data"><tr><th>Quantity</th><th>Value</th>'
            '<th>Units</th><th>Method</th><th>Reference</th></tr><tr><td>T<sub>boil</sub></td>'
            '<td>351.5 &plusmn; 0.2</td><td>K</td><td>AVG</td><td>N/A</td></tr></table>')
    rows = _nist_rows("NIST", _nist_tables(page))
    ok = rows and rows[0][1] == "Tboil" and rows[0][2] == "351.5 ± 0.2 K (78.4 °C)"
    ok = ok and rows[0][3] == "T_{boil} = 351.5 ± 0.2 K"
    ir = nist_ir_list('Data compiled by:</strong> X</p><ul><li><a href="/cgi/cbook.cgi?ID=C1&amp;'
                      'Type=IR-SPEC&amp;Index=3#IR-SPEC">gas</a></li></ul>')
    ok = ok and ir == [{"id": "", "index": 3, "label": "gas", "source": "X", "set": False}]
    one = nist_ir_list('<h2 id="IR-Spec">IR</h2><h3>Gas Phase Spectrum</h3><a href="/cgi/cbook.cgi?'
                       'JCAMP=C1&amp;Index=0&amp;Type=IR">JCAMP-DX</a>', "C1")  # a single spectrum
    ok = ok and [(e["id"], e["index"], e["label"]) for e in one] == [("C1", 0, "Gas Phase Spectrum")]
    ms = parse_jcamp("##TITLE=t\n##XUNITS=M/Z\n##YUNITS=RELATIVE INTENSITY\n##PEAK TABLE=(XY..XY)\n"
                     "15,240 43,3723\n120,9999\n##END=")  # an EI mass spectrum
    ok = ok and ms["x"] == [15, 43, 120] and ms["y"] == [240, 3723, 9999]
    sp = parse_jcamp("##TITLE=t\n##XUNITS=1/CM\n##YUNITS=ABSORBANCE\n##YFACTOR=0.01\n"
                     "##DELTAX=10\n##XYDATA=(X++(Y..Y))\n1000 0 0 100 0 0\n##END=")
    ok = ok and sp["x"] == [1000, 1010, 1020, 1030, 1040] and abs(sp["y"][2] - 10.0) < 1e-9
    return bool(ok)


def pubchem_ok_parse():
    """Offline check that the lookup code path imports and parses."""
    import io
    class R(io.BytesIO):
        def __enter__(self): return self
        def __exit__(self, *a): return False
    real = urllib.request.urlopen
    urllib.request.urlopen = lambda req, timeout=0: R(
        b'{"PropertyTable":{"Properties":[{"CID":1,"SMILES":"CCO"}]}}')
    try:
        return pubchem_smiles("ethanol") == "CCO"
    finally:
        urllib.request.urlopen = real


def main():
    if "--version" in sys.argv:
        print("ChemRD", __version__)
        sys.exit(0)
    if "--selftest" in sys.argv:
        sys.exit(selftest())
    app = QApplication(sys.argv)
    win = MainWindow(sys.argv[1] if len(sys.argv) > 1 else None)
    win.show()
    sys.exit(app.exec())


if __name__ == "__main__":
    main()
