"""Molecules and schemes -> CDXML, so a figure can be edited in ChemDraw (style-spec.md §13).
Phase 1: M1 species. Phase 2 (style-spec.md §13.1): M2 schemes, i.e. reaction and equilibrium
arrows, conditions, plus signs and compound numbers as captions, and <scheme><step>. Phase 3
(style-spec.md §13.2): M3 mechanisms, i.e. curved arrows and lone-pair and radical dots. Phase 4a
(style-spec.md §13.3): abbreviations as nickname nodes, resonance ↔ arrows and brackets, and so
the wrapped and multi-row specs that use them. Phase 4b (style-spec.md §13.4, charges_lewis_x*):
circled signs, 2+ / 2- and charge_labels texts, two unpaired electrons, Lewis structures.
Catalytic cycles (style-spec.md §15.3): arc arrows and tails as ChemDraw arc arrows.

The header (root attributes, color and font tables, page) is presets/cdxml/<preset>.xml, and
each abbreviation's group presets/cdxml/<preset>.nicknames.xml, both copied from the ChemDraw
references by scripts/cdxml_headers.py; this module types no style numbers. Per species, one
<fragment>:
- <n> per atom at its drawn position: Element (atomic number; carbon has none), and on a labeled
  atom NumHydrogens and NeedsClean="yes", as ChemDraw writes its own labeled atoms; Charge (the
  SMILES charge, whatever is drawn); Radical="Doublet", or "Singlet" for two unpaired electrons
  (ChemDraw's own for two Electron dots, charges_lewis_x*' CH2; RDKit reads two radicals) and
  for a singlet carbene / nitrene, whose pair is a bound LonePair (unmeasured, ungated: keeps
  ChemDraw from adding H; style-spec.md §6 Open).
- A labeled atom's <t>: the text in CDXML order (NH2 even when drawn H2N), one <s> in the
  header's label font, size and face. p: x is the element symbol's glyph origin, or for a
  right-justified label (H on the left) the end of its advance (labels_x1.0, clearance_x*: -Cl
  sits 1.11 right of the atom); y is the label's center line plus half the ink height of the
  element's first glyph, as ChemDraw stores it (all references: 0.3684 x size for O, C, S, Cl;
  0.3586 for N, H, F, I, Br), though it draws every label's baseline at 0.3585 x size: half
  the ink top of the label's full-size glyphs (NO2 and TMS: 3.68, for the O and S).
  BoundingBox: the union of the drawn runs' ink boxes, moved by the same stored - drawn offset.
  LabelJustification / LabelAlignment Left or Right from Label.h_side (an NH with its H above or
  below: Left, LabelAlignment Above / Below and ChemDraw's LineStarts, nh_x*), plus
  Justification="Right"; a centered label (draw_mol.centered_label: Pd in a cross, SiMe4)
  Center for all three, p at its advance center, on the atom (metals_x*); a one-character label (-F, -H) is always Left, and only labels of more
  than one character get LabelAlignment, as in the references.
- An abbreviation (phase 4a, abbrev_x*): <n NodeType="Fragment"> (OMe, CO2Me, NO2, ...) or
  "Nickname" (Ph, Bn, Et, Ac, silyl groups; IsNickname="yes" on the <t>), no Element,
  NeedsClean="yes". Inside, ChemDraw's group from the template, turned and moved rigidly so its
  attachment atom is on the atom and its ExternalConnectionPoint points at the one neighbor. The
  <t> is the key text (OMe) in both forms, placed as a label: a right-justified one (drawn MeO)
  has p.x at the end of the drawn text's advance.
- <b>: Order 2 / 3 (a dative bond is single: Order="dative" draws ChemDraw's arrow, gate
  2026-10-30); wedges Display WedgeBegin / WedgedHashBegin with B at the narrow end
  (Bond.a). DoublePosition only where our second line is not where ChemDraw places it by itself
  (Drawer.double_position: an η² C=C's side away from its metal; Left / Right in y-up terms). A Lewis structure drawn with
  dots for bonds: Visible="no" (ChemDraw hides it; the chemistry stays).
- A charge (_Writer.charge): <graphic GraphicType="Symbol" SymbolType="Plus|Minus"> with
  <represent attribute="Charge">, its BoundingBox the bars' center (Drawer.charge_center) and
  (center x - cdxml.charge_box_dx, center y). Circled: CirclePlus / CircleMinus, dx
  cdxml.circled_box_dx (ChemDraw sizes the drawn ring from the box). ChemDraw binds every sign
  symbol to the nearest atom on open and resets that atom's charge from it (phase 4b gate), so
  the drawing keeps each sign nearest its own atom (Drawer._nearest_atom). Digits (2+, a
  charge_labels text such as +3, a Lewis oxidation state) are one free <t> instead with
  InterpretChemically="no" ("2+", "+3", "+"; digit size, its ink centered where the drawing
  centers digits and bars), written after the fragments (user decisions 2026-10-28/29; ChemDraw
  has no multiple-charge symbol, a free sign symbol gets bound, and a free "+" text is read as
  a charge). ChemDraw drops the Charge of a node with no sign symbol (Fe2+ opens as Fe): the
  CDXML is for appearance, not chemistry.
- Dots (phase 3, mech_basic_x*), each bound to its atom by <represent attribute="Radical">: a
  lone pair is <graphic SymbolType="LonePair"> with BoundingBox the two dot centers,
  counterclockwise on screen around the atom; a radical dot SymbolType="Electron", BoundingBox
  (dot center, center x - cdxml.electron_box_dx, center y), and the node keeps Radical.
- Lewis structures (phase 4b): every atom labeled. A bond's electrons: each column of two dots
  across the bond a free LonePair (shared pairs; assigned ones counterclockwise around their
  owner; ChemDraw binds the off-center ones to the nearer atom, which only warns), an odd
  assigned electron a filled oval (<graphic GraphicType="Oval" OvalType="Circle Filled">,
  radius lone_pair.dot_radius; unmeasured form, user decision 2026-10-28), because ChemDraw
  makes any Electron near a node a radical of it (charges_lewis_x*' HCN, phase 4b gate). Bond
  lines (lewis_lines): plain bonds and no shared pairs.

Scheme objects (phase 2), from the neutral records CdxScheme / CdxArrow / CdxText / CdxStep
(scheme_records builds them from a SchemeLayout; tests build them from a reference). Ink boxes
come from what the layout drew (the records' `ink`, a decoration's groups); only a record read
from a reference, with no drawing, is drawn here to get its ink:
- A caption <t>: every conditions line set, plus sign and compound number. A stacked caption
  with a sub- or superscript is one <t> per line instead (ChemDraw's line pitch for explicit
  script runs is not ours; user decision 2026-10-28), each placed as below. p is the first line's
  first glyph origin on its baseline (Left), or that line's advance center (Center, with
  CaptionJustification and Justification); LineHeight="auto"; lines joined with "\\n" and, for
  more than one, LineStarts (each line's end offset in UTF-8 bytes, its newline included:
  scheme_multi_x*'s "90 °C, 12 h" ends at 34). One <s> per richtext run at the nominal caption
  size: Helvetica (no face), Helvetica Oblique face 2, Helvetica Bold face 1, plus 32 for a
  subscript and 64 for a superscript. BoundingBox: the ink box, except that a text of more than
  one line reaches the advance end of each line that ends in a full-size run (scheme_*:
  ChemDraw's box of a stacked caption). No Warning attribute (ChemDraw's
  interpretation note; it writes its own). Conditions wrapped to the row width (layout._wrapped)
  are ordinary stacked lines: a centered caption gets its "\\n"s and LineStarts; a wrapped stage's
  later lines are Left captions of their own at their hanging indent.
- An arrow: <graphic GraphicType="Line" SupersededBy> (ArrowType FullHead, Equilibrium or Resonance,
  BoundingBox Head3D then Tail3D) plus the <arrow> it points to, with the same Z. Head
  attributes per head variant from cdxml.arrow_heads; ↔ arrows Full at both ends (phase 4a);
  equilibrium arrows HalfLeft at both ends,
  ArrowShaftSpacing = equilibrium.shaft_spacing and ArrowEquilibriumRatio =
  ratios.equilibrium_long_per_short, x 100 / LineWidth and x 100. Head3D / Tail3D: a forward
  arrow's tip and tail; a balanced equilibrium arrow's ends moved in by equilibrium.stagger; one
  favoring products, its ends; one favoring reactants, reversed (Head3D on the left, as ChemDraw
  stores it, so the step's reactants are the species on its right). Center3D is the midpoint,
  MajorAxisEnd3D = Center3D + (Head3D - Tail3D), MinorAxisEnd3D = Center3D + that turned 90°.
  BoundingBox: along the axis the drawn ends; across it the half width (ArrowheadWidth x
  LineWidth / 100, plus half the shaft spacing), with cdxml.arrow_box_pad more on the top of a
  forward arrow and on both sides of an equilibrium arrow whose Head3D is on the right; a ↔
  arrow's, cdxml.resonance_box_pad on both sides.
  Retrosynthetic arrows (style-spec.md §3.8, arrows_retro_x1.0): <graphic ArrowType="RetroSynthetic">
  and an <arrow ArrowheadType="Angle"> with cdxml.retro_heads' HeadSize, ArrowheadCenterSize,
  ArrowheadWidth and ArrowShaftSpacing; Head3D the chevron's tip, Tail3D the shafts' butts; BoundingBox
  cdxml.mark_box_pad beyond the tail and the arms' reach across, cdxml.retro_box_tip beyond the tip.
  No-reaction arrows: a forward arrow's <graphic> and <arrow>, with NoGo="Cross" | "Hash" (ChemDraw
  draws its own mark on Center3D); BoundingBox cdxml.mark_box_pad beyond the tail, the tip and the
  mark's center lines (mark_size / 2) across.
- <scheme> per drawn sequence (a new_row step starts one; the rows of a wrapped sequence stay
  one), <step> with ReactionStepReactants / Products (fragment ids), ReactionStepArrows (the
  <graphic> id, as ChemDraw cites it) and ReactionStepObjectsAbove / BelowArrow (<t> ids, and
  the fragments of species drawn above the arrow: a reactant a mechanism step adds, or `over`;
  user decision 2026-10-28). A resonance step: one <step> per ↔, contributor k to k + 1, in
  its sequence's <scheme>.
- A bracket (phase 4a, CdxBracket): a free <graphic GraphicType="Bracket" BracketType="Square"
  LipSize=cdxml.bracket_lip_size>, no <bracketedgroup> (user decision 2026-10-28); BoundingBox
  the bar's x and its lips' stroke centers, (x, bottom, x, top) for "[" and (x, top, x, bottom)
  for "]", as resonance_x* stores them.
- A curved arrow (phase 3, CdxCurve): a free <curve> on the page (no <group>; no step cites it;
  user decision 2026-10-28), no BoundingBox. Two-electron: CurveType 8, ArrowheadHead Full,
  CurvePoints (2p0 - c1, p0, c1, c2, p3, 2p3 - c2). Fishhook: CurveType 32, the same six points
  (the references repeat the last anchor: not written, see _Writer.curve), ArrowheadHead HalfRight when mechanism.fishhook_side is +1 (the
  references' fishhooks), HalfLeft otherwise. p3 is the stroke end, not the head tip: every
  reference curve's last anchor is its stroke end.
- An arc arrow (CdxArc, style-spec.md §15.1, arcs_x*, arcs_eq_x*): <graphic GraphicType="Arc"
  SupersededBy> (BoundingBox Head3D then the center; ArrowType FullHead, HalfHead for an
  equilibrium, none for a headless arc; AngularSize the arc tool ChemDraw would start from, the
  smallest of 90 / 120 / 180 / 270 that holds the sweep, with the sweep's sign, the other sign
  for a headless arc) plus its <arrow>: head attributes
  as above (an equilibrium's HalfLeft at both ends, ArrowShaftSpacing, ArrowEquilibriumRatio when
  unbalanced; a headless arc's without ArrowheadHead), AngularSize the sweep (+ counterclockwise
  on the page, one decimal), Head3D and Tail3D on the center circle (an equilibrium favoring
  reactants reversed, Head3D at its start, as straight ones), Center3D its center, MajorAxisEnd3D
  / MinorAxisEnd3D center + (r, 0) / (0, r), and BoundingBox the drawn ink. A cycle
  (cycles_records, §15.3): each arrow one arc, a leaving tail a forward arc and an entering one a
  headless arc; one <scheme> with a <step> per arrow citing its arc.
Page order as in the references: fragments, captions, graphics (arrows, arcs, then brackets),
curves, schemes, arrows.

Not written: atom maps (never drawn, so the file matches the figure; user decision 2026-12-01).

Fragment BoundingBox: the drawn ink box (Drawing.fragment_ink_bbox: stroke widths, second lines, charge signs)
with the stored label boxes and each dot center plus cdxml.lone_pair_box_reach /
electron_box_reach, as ChemDraw's; the root's also covers the captions, arrows, brackets and
curves' ink.
Coordinates are in the caller's frame: each species' offset is added to its atom positions, and
CdxScheme.offset to the arrows, captions, curves and brackets (figure.Figure.cdxml passes to_svg's offset,
so the file lines up with the SVG).
Numbers are written with two decimals, as ChemDraw writes them. CreationProgram names this
package, and the page grows by whole pages to fit the drawing.
"""

from __future__ import annotations

import math
import sys
from collections.abc import Callable
from functools import lru_cache
from typing import TYPE_CHECKING
from importlib.metadata import version
from dataclasses import dataclass, field, replace

from lxml import etree
from rdkit import Chem

from . import abbrev, colors, richtext
from .arrows import ARROW_TYPES, NO_REACTION_MARKS, arc_step_arrow
from .brackets import square_bracket
from .abbrev import LabelInfo
from .chem import Molecule, dative_as_single, prefer_coordgen
from .decorations import DAGGER, BracketMarks, Decoration, ratio_line, subscript_line, subscript_runs
from .draw_mol import Drawer, Drawing, label_info
from .fontmetrics import load_face
from .geometry import Point, add, arc_point, arc_segments, mul, shift_box, sub, union_box, unit
from .placed import M1Layout, Placed, Tag
from .mechanism import curved_arrow, fishhook_side
from . import preset as preset_mod
from .preset import PRESET_DIR, load_preset
from .scene import Path, TextRun
from .spec import ResonanceStep, Spec

if TYPE_CHECKING:
    from .cycle import CycleLayout
    from .cycles import CyclesLayout
    from .layout import SchemeLayout

HEADER_DIR = PRESET_DIR / "cdxml"
_PARSER = etree.XMLParser(load_dtd=False, no_network=True, remove_blank_text=True)
FACE_BITS = {"regular": 0, "italic": 2, "bold": 1}  # <s face>: style bits ...
SCRIPT_BITS = {"base": 0, "sub": 32, "sup": 64}  # ... and script bits
ARC_TOOLS = (90, 120, 180, 270)  # ChemDraw's arc tools: the legacy <graphic>'s AngularSize (arcs_x*, arcs_eq_x*)
_PT = Chem.GetPeriodicTable()


CANT_INTERPRET = "ChemDraw can't interpret this label."  # abbrev_2_x*, ligands_x*: Unspecified labels


class CdxmlUnsupported(ValueError):
    """The species can't be written as correct chemistry in this phase."""


@dataclass
class CdxArrow:
    """A step's arrow as drawn: tail and head as the layout passes them to arrows.step_arrow."""
    tail: Point
    head: Point
    kind: str = "forward"  # forward | equilibrium | equilibrium_products | equilibrium_reactants | resonance | retro | no_reaction(_hash)
    variant: str | None = None  # arrow.heads variant; None: the preset's default_head
    ink: tuple | None = None  # a slanted arrow's drawn ink box (its BoundingBox; arrow_box)


@dataclass
class CdxText:
    """A caption: laid-out lines (richtext.Line with its parts and runs) and its justification."""
    lines: list[richtext.Line]
    justify: str = "Left"  # Left | Center
    size: float | None = None  # font size; None: the preset's caption_size (a salt: label_size)

    @classmethod
    def block(cls, lines: list[richtext.Line]) -> CdxText:
        """A centered block (a caption, a cycle step label): one line Left, as 1.0 wrote it; several
        one centered <t>, as drawn."""
        return cls(list(lines), "Center" if len(lines) > 1 else "Left")


@dataclass
class CdxBracket:
    """A square bracket as drawn: its bar's stroke center x, its lips' stroke centers top and
    bottom; side "left" ([) or "right" (])."""
    x: float
    top: float
    bottom: float
    side: str
    ink: tuple | None = None  # its drawn ink box (the layout's group); None: drawn here (a record read from a reference)


@dataclass
class CdxCurve:
    """A curved arrow as drawn: the cubic p0 -> p3 with controls c1, c2 (mechanism.MechArrow;
    p3 is the stroke end, not the head tip)."""
    p0: Point
    c1: Point
    c2: Point
    p3: Point
    kind: str = "two_electron"  # two_electron | fishhook
    color: str | None = None  # "#RRGGBB" (CurvedArrow.color); None: black
    ink: tuple | None = None  # its drawn ink box (MechArrow.group); None: drawn here (a record read from a reference)


@dataclass
class CdxArc:
    """An arc arrow as drawn (arrows.arc_step_arrow): its circle and the tail and tip angles
    (radians, counterclockwise on screen from +x). kind: an arrow_type (forward, equilibrium,
    equilibrium_products, equilibrium_reactants) or "none" (a headless arc: an entering tail)."""
    center: Point
    r: float
    a0: float
    a1: float
    kind: str = "forward"
    variant: str | None = None
    ink: tuple | None = None  # its drawn ink box (the layout's group); None: drawn here (a record read from a reference)


@dataclass
class CdxStep:
    """Indices into CdxScheme.species, .arrows (None: none), .arcs and .texts; above_species /
    below_species index CdxScheme.species drawn above / below the arrow (a reactant a mechanism
    step adds)."""
    reactants: list[int]
    products: list[int]
    arrow: int | None
    above: list[int] = field(default_factory=list)
    below: list[int] = field(default_factory=list)
    above_species: list[int] = field(default_factory=list)
    below_species: list[int] = field(default_factory=list)
    arcs: list[int] = field(default_factory=list)


@dataclass
class CdxScheme:
    species: list[tuple[Molecule, Drawer, Point]]  # (molecule, its Drawer, offset added to its atoms)
    arrows: list[CdxArrow] = field(default_factory=list)
    texts: list[CdxText] = field(default_factory=list)
    schemes: list[list[CdxStep]] = field(default_factory=list)  # one <scheme> per drawn sequence
    curves: list[CdxCurve] = field(default_factory=list)
    brackets: list[CdxBracket] = field(default_factory=list)
    arcs: list[CdxArc] = field(default_factory=list)
    offset: Point = (0.0, 0.0)  # added to the arrows, arcs, captions, curves and brackets


def f2(v: float) -> str:
    s = f"{v:.2f}"
    return "0.00" if s == "-0.00" else s


def pts(*xy: float) -> str:
    return " ".join(f2(v) for v in xy)


ECP_INSET = 0.05  # an ExternalConnectionPoint sits BondLength - 0.05 from its atom (abbrev_x*: -14.35 at 14.4)


def outer_bonds(mol: Molecule, i: int) -> list[tuple[int, object]]:
    """Atom i's bonds in ExternalConnectionPoint order ([*:k] of a composed label's SMILES):
    by neighbor index, as chem.compose numbered them."""
    return sorted(mol.neighbors(i), key=lambda nb: nb[0])


def _fit_turn(have: list[Point], want: list[Point]) -> tuple[float, float, bool]:
    """(cos, sin, mirror) of the turn (after mirroring y when that fits better) taking the
    template's connection directions `have` onto the bond directions `want` (least squares)."""
    best = None
    for mirror in (False, True):
        hs = [(x, -y) if mirror else (x, y) for x, y in have]
        sx = sum(h[0] * w[0] + h[1] * w[1] for h, w in zip(hs, want))
        sy = sum(h[0] * w[1] - h[1] * w[0] for h, w in zip(hs, want))
        ang = math.atan2(sy, sx)
        c, s = math.cos(ang), math.sin(ang)
        err = sum((h[0] * c - h[1] * s - w[0]) ** 2 + (h[0] * s + h[1] * c - w[1]) ** 2 for h, w in zip(hs, want))
        if best is None or err < best[0] - 1e-9:
            best = (err, c, s, mirror)
    return best[1], best[2], best[3]


def generated_nickname(info: LabelInfo, degree: int, bond_length: float) -> etree._Element:
    """A <nickname> template for a label ChemDraw gave no fragment for (style-spec.md §13.3,
    generated; gate 4c passed 2026-11-03): RDKit 2D coordinates of the label's SMILES scaled to the bond
    length, the attachment atom at the origin; one ExternalConnectionPoint per `*` (one: on -x,
    BondLength - 0.05 out; [*:k]: ExternalConnectionNum k). A free anion (degree 0, TfO-) has none:
    its charged heteroatom is the attachment, its group on -x (free_label: ChemDraw expands it, 2026-11-30). Heteroatoms carry Element and
    NumHydrogens, charged atoms Charge, bonds Order, as in abbrev_x*'s templates. NodeType:
    Nickname for a registry entry ChemDraw writes as one, else Fragment."""
    from rdkit.Chem import rdDepictor
    m = Chem.MolFromSmiles(info.smiles)
    laid = dative_as_single(m)  # a donor label's [*:1]<-N (PhNH2 on Pd): CoordGen logs a dative bond
    with prefer_coordgen(True):
        rdDepictor.Compute2DCoords(laid)
    conf = laid.GetConformer()
    stars = sorted((a for a in m.GetAtoms() if a.GetAtomicNum() == 0), key=lambda a: a.GetAtomMapNum())
    if len(stars) != degree:
        raise CdxmlUnsupported(f"abbreviation {info.key}: {len(stars)} connection(s) for {degree} bond(s)")
    if degree:
        attach = stars[0].GetNeighbors()[0].GetIdx()
    else:  # a free anion (TfO-): the charged heteroatom; a free neutral label (PPh3): its heteroatom
        heads = [a.GetIdx() for a in m.GetAtoms() if a.GetSymbol() == info.element and a.GetFormalCharge()]
        if not heads and not any(a.GetFormalCharge() for a in m.GetAtoms()):
            heads = [a.GetIdx() for a in m.GetAtoms() if a.GetSymbol() == info.element]
        if len(heads) != 1:
            raise CdxmlUnsupported(f"abbreviation {info.key}: no single charged {info.element} to attach at")
        attach = heads[0]
    o = conf.GetAtomPosition(attach)
    lengths = [(conf.GetAtomPosition(b.GetBeginAtomIdx()) - conf.GetAtomPosition(b.GetEndAtomIdx())).Length()
               for b in m.GetBonds()]
    k = bond_length / sorted(lengths)[len(lengths) // 2]
    xy = {a.GetIdx(): ((conf.GetAtomPosition(a.GetIdx()).x - o.x) * k, -(conf.GetAtomPosition(a.GetIdx()).y - o.y) * k)
          for a in m.GetAtoms()}
    if degree <= 1:  # turn so the connection point (a free anion: its group, TfO-) is on -x
        sx, sy = xy[stars[0].GetIdx() if degree else m.GetAtomWithIdx(attach).GetNeighbors()[0].GetIdx()]
        ang = math.pi - math.atan2(sy, sx)
        if not degree and not m.GetAtomWithIdx(attach).GetFormalCharge():  # PPh3 reads forward: a group on +x
            ang = -math.atan2(sy, sx)
        c, s = math.cos(ang), math.sin(ang)
        xy = {i: (x * c - y * s, x * s + y * c) for i, (x, y) in xy.items()}
    reach = bond_length - ECP_INSET
    for st in stars:  # each connection point BondLength - 0.05 out along its own direction
        u = unit(xy[st.GetIdx()])
        xy[st.GetIdx()] = (u[0] * reach, u[1] * reach)
    attrs = {"key": info.key, "NodeType": "Nickname" if info.nickname else "Fragment"}
    if info.nickname:
        attrs["IsNickname"] = "yes"
    el = etree.Element("nickname", attrs)
    frag = etree.SubElement(el, "fragment")
    ids = {}
    order = [attach] + [a.GetIdx() for a in m.GetAtoms() if a.GetIdx() != attach and a.GetAtomicNum()] + \
        [st.GetIdx() for st in stars]
    for n, i in enumerate(order, 1):
        a = m.GetAtomWithIdx(i)
        ids[i] = str(n)
        na = {"id": ids[i], "p": pts(*xy[i])}
        if a.GetAtomicNum() == 0:
            na["NodeType"] = "ExternalConnectionPoint"
            if degree > 1:
                na["ExternalConnectionNum"] = str(a.GetAtomMapNum())
        else:
            if a.GetSymbol() != "C":
                na["Element"] = str(a.GetAtomicNum())
                na["NumHydrogens"] = str(a.GetTotalNumHs())
            if a.GetFormalCharge():
                na["Charge"] = str(a.GetFormalCharge())
        etree.SubElement(frag, "n", na)
    Chem.Kekulize(m, clearAromaticFlags=True)
    for n, b in enumerate(m.GetBonds(), len(order) + 1):
        ba = {"id": str(n), "B": ids[b.GetBeginAtomIdx()], "E": ids[b.GetEndAtomIdx()]}
        order_ = {Chem.BondType.DOUBLE: "2", Chem.BondType.TRIPLE: "3"}.get(b.GetBondType())
        if order_:
            ba["Order"] = order_
        etree.SubElement(frag, "b", ba)
    return el


def free_label(lab, off: Point, y: float):
    """A label with no bonds as ChemDraw keeps it (free_anion_variants_x1.0 re-save, 2026-11-30):
    it left-justifies any bond-less label, whatever is stored, with the first glyph's kerned advance
    centered on the node (as for Ts, §3.5). So the displayed text (TfO) is written Left from where
    it is drawn, and the node moves onto its first glyph (T); the inner fragment keeps the O at
    the atom and the sign stays at the O. ChemDraw drops a Charge on the node (the inner O keeps
    it) and a NeedsClean node expands with a "formula changed" warning: neither is written.
    Returns the label to write and the node's p."""
    r0 = lab.runs[0]
    text = "".join(r.text for r in lab.runs)
    first = text[0]
    adv = r0.face.advance(first, r0.size) + (r0.face.kerning(first, text[1], r0.size) if len(text) > 1 else 0.0)
    out = replace(lab, h_side="right", element=first, elem_origin=(r0.x, lab.elem_origin[1]), face=r0.face,
                  size=r0.size, internal_dx=0.0)
    return out, pts(r0.x + adv / 2 + off[0], y)


def label_runs(markup: str, base_face: str) -> list[tuple[str, str]]:
    """(face, text) <s> runs of a label (abbrev_2_x1.0, ligands_x1.0): plain text and count digits
    in the label face (96, formula: ChemDraw subscripts the digits itself), italic runs 96 | 2
    (*t*-Bu: t 98), a letter subscript 32 (+ 2 italic: Lₙ 34), a ^ superscript 64 (Ru(bpy)3^2+;
    unmeasured, gate F2)."""
    out: list[tuple[str, str]] = []
    base = int(base_face or 0)
    for r in richtext.parse(markup):
        italic = FACE_BITS["italic"] if r.style == "italic" else 0
        face = (SCRIPT_BITS["sup"] if r.script == "sup"  # a ^ charge (Ru(bpy)3^2+)
                else SCRIPT_BITS["sub"] if r.script == "sub" and not r.text.isdigit() else base) | italic
        if out and out[-1][0] == str(face):
            out[-1] = (str(face), out[-1][1] + r.text)
        else:
            out.append((str(face), r.text))
    return out


@dataclass
class Ids:
    """Sequential object ids and Z order, as ChemDraw numbers them."""
    next_id: int = 1
    z: int = 1

    def new(self) -> str:
        self.next_id += 1
        return str(self.next_id - 1)

    def next_z(self) -> str:
        self.z += 1
        return str(self.z - 1)


def _header_file(preset_name: str, suffix: str, what: str) -> etree._ElementTree:
    """presets/cdxml/<preset><suffix> (a preset file's: cdxml/<stem><suffix> beside it), parsed;
    `what` names it in the missing-file error."""
    yaml_path, header_dir = preset_mod.resolve(preset_name)
    path = header_dir / f"{yaml_path.stem}{suffix}"
    if not path.exists():
        fix = ("copy it from the preset's source, or write it with scripts/new_preset.py build --out-dir"
               if preset_mod.is_path(preset_name) else "run scripts/cdxml_headers.py")
        raise FileNotFoundError(f"no CDXML {what} for preset {preset_name!r}: expected {path}; {fix}")
    return etree.parse(str(path), _PARSER)


@lru_cache(maxsize=None)
def load_nicknames(preset_name: str) -> dict[str, etree._Element]:
    """ABBREVIATIONS key -> its <nickname> template (presets/cdxml/<preset>.nicknames.xml)."""
    return {el.get("key"): el for el in _header_file(preset_name, ".nicknames.xml", "nickname templates").getroot()}


def load_header(preset_name: str) -> etree._ElementTree:
    return _header_file(preset_name, ".xml", "header")


def label_text(element: str, num_h: int) -> str:
    return element + ("H" + (str(num_h) if num_h > 1 else "") if num_h else "")


def sign_text(sign, center: Point, off: Point) -> tuple[str, Point, tuple]:
    """A ChargeSign as one text ("2+", "+3", "−", δ−): the text, its origin with its ink centered
    on `center` (plus `off`), and its ink box."""
    mark = "+" if sign.sign > 0 else "\u2212"
    text = sign.text or (sign.digits + mark if sign.digits_first else mark + sign.digits)  # \u03b4\u2212: its text
    b = sign.face.text_ink_bounds(text, sign.size)
    x = center[0] - (b[0] + b[2]) / 2 + off[0]
    y = center[1] + (b[1] + b[3]) / 2 + off[1]
    return text, (x, y), (x + b[0], y - b[3], x + b[2], y - b[1])


class _Writer:
    def __init__(self, header: etree._ElementTree, preset_name: str, warn: Callable[[str], None]):
        self.root = header.getroot()
        self.preset = load_preset(preset_name)
        self.warn = warn
        self.ids = Ids()
        font_name = self.preset.font_family
        font = next((f for f in self.root.iter("font") if f.get("name") == font_name), None)
        if font is None:
            raise ValueError(f"header for {preset_name} has no font {font_name!r}")
        self.s_attrs = {"font": font.get("id"), "size": self.root.get("LabelSize"), "color": self.root.get("color", "0"),
                        "face": self.root.get("LabelFace")}
        fonts = {f.get("name"): f.get("id") for f in self.root.iter("font")}
        self.caption_fonts = {style: fonts.get(name) for style, name in (
            ("regular", font_name), ("italic", f"{font_name} Oblique"), ("bold", f"{font_name} Bold"))}
        self.line_width = float(self.root.get("LineWidth"))
        self.preset_name = preset_name
        self.digit_texts: list[etree._Element] = []  # charge digits' <t>s, written after the fragments
        self.colortable = self.root.find("colortable")
        self.label_color: str | None = None  # the color index of the atom whose label is being written
        self.color_ids: dict[str, str] = {}  # "#RRGGBB" -> its color index (color_id)

    def color_id(self, color: str | None) -> str | None:
        """A highlight colour's CDXML color index (style-spec.md §18, highlight_x1.0): the colortable's
        entries count from 2 (0 is the document's foreground), and a colour not in the header's table
        is appended to it. None (black ink): no index."""
        color = colors.ink(color)
        if color is None:
            return None
        if color not in self.color_ids:
            rgb = colors.rgb(color)
            table = list(self.colortable)
            k = next((k for k, c in enumerate(table)
                      if all(abs(float(c.get(ch)) - v) < 1e-6 for ch, v in zip("rgb", rgb))), None)
            if k is None:
                etree.SubElement(self.colortable, "color", {ch: f"{v:.6g}" for ch, v in zip("rgb", rgb)})
                k = len(table)
            self.color_ids[color] = str(k + 2)
        return self.color_ids[color]

    def fragment(self, page, mol: Molecule, d: Drawer, drawing: Drawing, off: Point) -> tuple:
        """mol's <fragment> (its atoms, bonds and decorations, `off` added); its box."""
        frag = etree.SubElement(page, "fragment", {"id": self.ids.new()})
        node_ids, label_boxes, outer_nodes = self.atoms(frag, mol, d, off)
        bond_ids = self.bonds(frag, mol, d, node_ids, outer_nodes)
        if mol.haptic or mol.circles:
            self.haptic(frag, mol, d, off, node_ids)
        dot_boxes = self.decorations(frag, mol, d, off, node_ids)
        self.frag_ids = (node_ids, bond_ids)
        # ChemDraw's fragment box: the drawn ink (strokes, second lines, signs), the stored label
        # boxes, and each dot center plus cdxml.*_box_reach
        b = drawing.fragment_ink_bbox()
        box = union_box(([shift_box(b, off)] if b else [])
                        + label_boxes + dot_boxes)
        frag.set("BoundingBox", pts(*box))
        frag.set("Z", self.ids.next_z())
        return box

    def atoms(self, frag, mol: Molecule, d: Drawer, off: Point) -> tuple[dict, list[tuple], list]:
        """The fragment's <n>s, in atom order: atom idx -> node id, the stored label boxes, and the
        (node, atom idx) of labels with two or more bonds, which get BondOrdering (bonds)."""
        node_ids, label_boxes = {}, []
        outer_nodes = []
        wavy = 0
        for a in mol.atoms:
            x, y = a.x + off[0], a.y + off[1]
            node_ids[a.idx] = nid = self.ids.new()
            attrs = {"id": nid, "p": pts(x, y), "Z": self.ids.next_z()}
            # a highlighted atom (style-spec.md §18): color on the <n>, its <t> and every <s> (self.label)
            self.label_color = self.color_id(a.color)
            if self.label_color is not None:
                attrs["color"] = self.label_color
            if a.abbrev is not None:
                label_boxes.append(self.nickname_node(frag, mol, d, a, attrs, off, y, outer_nodes))
            elif a.end == "wavy":  # ChemDraw's wavy chain end (polymer_x1.0, style-spec.md §17)
                wavy += 1
                etree.SubElement(frag, "n", {**attrs, "NodeType": "ExternalConnectionPoint",
                                             "ExternalConnectionType": "Wavy", "ExternalConnectionNum": str(wavy)})
            else:
                box = self.atom_node(frag, mol, d, a, attrs, off)
                if box is not None:
                    label_boxes.append(box)
        self.label_color = None
        return node_ids, label_boxes, outer_nodes

    def nickname_node(self, frag, mol: Molecule, d: Drawer, a, attrs: dict, off: Point, y: float,
                      outer_nodes: list) -> tuple:
        """An abbreviation's <n>: no Element; its atoms are in the inner fragment. Its label box."""
        info = label_info(a)
        lab = d.labels[a.idx]
        if info.kind == "text":  # no chemistry: Unspecified, no inner fragment (ligands_x*: L, dppf)
            n = etree.SubElement(frag, "n", {**attrs, "NodeType": "Unspecified", "NeedsClean": "yes"})
            text, markup = a.abbrev, info.text
            if lab.h_side == "left" and abbrev.reads_as_formula(a.abbrev):
                # ChemDraw reads IPr as I + Pr and reverses it: store the text its reversal
                # turns into the drawn one (PrI shows IPr; phase 4c label variants, row B). A text
                # label that reverses when drawn starts from the drawn form: OC stored as CO, as
                # coord_geom_x1.0 stores its left-hand CO (phase 15 re-save: stored OC showed CO)
                text = markup = abbrev.chemdraw_stored(abbrev.plain(info.markup("left")))
            return self.label(n, lab, text, off, markup=markup)
        if lab.h_side == "left" and abbrev.chemdraw_tokens(a.abbrev) is None:
            # right-justified, a label ChemDraw can't read (Bpin, P(o-tol)3, p-Tol, a spec's
            # own group): ChemDraw reverses a stored nickname glyph by glyph (pinB -> Bnip)
            # and keeps the text only as its own form, Unspecified with its Warning and no
            # inner fragment (abbrev_2_x*'s typed pinB; label variants, row C). No chemistry.
            n = etree.SubElement(frag, "n", {**attrs, "Warning": CANT_INTERPRET,
                                             "NodeType": "Unspecified", "NeedsClean": "yes"})
            return self.label(n, lab, abbrev.plain(info.markup("left")), off, markup=info.markup("left"))
        tpl = self.nickname_template(mol, a, info)
        if not mol.degree(a.idx):  # a free anion (TfO-) or a free PPh3: ChemDraw's form (free_label)
            shown = info.markup(lab.h_side)
            lab, attrs["p"] = free_label(lab, off, y)
            n = etree.SubElement(frag, "n", {**attrs, "NodeType": tpl.get("NodeType")})
            self.nickname(n, tpl, mol, a, off)
            return self.label(n, lab, abbrev.plain(shown), off, tpl.get("IsNickname"), markup=shown)
        n = etree.SubElement(frag, "n", {**attrs, "NodeType": tpl.get("NodeType"), "NeedsClean": "yes"})
        ecps = self.nickname(n, tpl, mol, a, off)
        if len(ecps) > 1:
            outer_nodes.append((n, a.idx))
        return self.label(n, lab, a.abbrev, off, tpl.get("IsNickname"), markup=info.text)

    def atom_node(self, frag, mol: Molecule, d: Drawer, a, attrs: dict, off: Point) -> tuple | None:
        """An element's (or a generic symbol's) <n>, with its label if it has one: its label box."""
        if a.generic:  # a spec labels: symbol: ChemDraw's GenericNickname, no Element (equilibrium_x1.0's
            # "A"; other symbols and a generic label with H, HX, unmeasured: style-spec.md §13, Open 37)
            attrs["NodeType"] = "GenericNickname"
            # the name as typed (R'); its label text shows the prime (R′). Unmeasured: style-spec.md §13
            attrs["GenericNickname"] = a.element.replace("′", "'")
        elif a.element != "C":
            attrs["Element"] = str(_PT.GetAtomicNumber(a.element))
        lab = d.labels.get(a.idx)
        if lab is not None:
            attrs["NumHydrogens"] = str(a.num_h)
        if a.charge:
            attrs["Charge"] = str(a.charge)
        if a.radicals:  # two Electron symbols: ChemDraw writes Singlet (charges_lewis_x*' CH2)
            attrs["Radical"] = "Doublet" if a.radicals == 1 else "Singlet"
        elif a.singlet:  # a carbene's pair (unmeasured)
            attrs["Radical"] = "Singlet"
        if lab is not None:
            attrs["NeedsClean"] = "yes"
        lone_h_first = (lab is not None and lab.h_side == "left" and lab.salt is None
                        and not mol.neighbors(a.idx) and len(label_text(a.element, a.num_h)) > 1)
        if lone_h_first:
            # a lone atom drawn H first (HO-): ChemDraw re-lays a Right label with no bonds left to
            # right (OH), whatever LabelDisplay says. Stored as ChemDraw stores its own HO- (user's
            # reference, gate 2026-12-02): the drawn text "HO", Left, the node on the first glyph's
            # center (the H), the <t> at its origin; the charge symbol keeps its drawn place. The <t>'s
            # y as any label's (the re-save keeps 3.68 below the node for HO in the formula face)
            first = min(lab.runs, key=lambda r: r.x)
            h0 = first.x
            hx = h0 + lab.face.advance(first.text[0], lab.size) / 2
            attrs["p"] = pts(hx + off[0], a.y + off[1])
        n = etree.SubElement(frag, "n", attrs)
        if lab is None:
            return None
        if lone_h_first:
            shown = "".join(r.text for r in sorted(lab.runs, key=lambda r: r.x))
            head = replace(lab, element=first.text[0], h_side="right", elem_origin=(h0, lab.elem_origin[1]),
                           internal_dx=0.0)
            return self.label(n, head, shown, off)  # y as any label (3.68 for HO: re-save)
        if lab.salt is not None and lab.h_side == "left":
            # ChemDraw reverses a Right formula label (NH2 -> H2N) but not one with a "·" in it:
            # "NH2·HCl" stays as stored (phase 8 gate, 2026-12-01), so store the drawn order
            shown = "".join(r.text for r in sorted(lab.runs, key=lambda r: r.x))
            return self.label(n, replace(lab, salt=None), shown, off)
        return self.label(n, lab, label_text(a.element, a.num_h), off)

    def bonds(self, frag, mol: Molecule, d: Drawer, node_ids: dict, outer_nodes: list) -> dict:
        """The fragment's <b>s, their Z in drawing order (z_order); bond idx -> bond id. Then each
        outer node's BondOrdering (ring NTs, abbrev_2_x*: its outer bonds, in ECP order)."""
        # η bonds at the back: a line behind its ring (a ring above its metal) is cut by the ring's front
        # bonds, and an η² / η³ bond otherwise carves a notch out of the C=C's second line (the user's
        # ChemDraw check, 2026-12-12: fixed there by Send to Back)
        behind = sum(1 for g in mol.haptic if _eta_behind(g))
        zs = [self.ids.next_z() for _ in range(behind + len(mol.bonds))]
        self.haptic_behind_z, zs = zs[:behind], zs[behind:]
        rank = z_order(mol, d)
        bond_ids = {}
        for b in mol.bonds:
            bond_ids[b.idx] = self.ids.new()
            attrs = {"id": bond_ids[b.idx], "Z": zs[rank[b.idx]]}
            if b.color is not None:  # highlight_x1.0: color after Z
                attrs["color"] = self.color_id(b.color)
            attrs.update({"B": node_ids[b.a], "E": node_ids[b.b]})
            if b.ts == "partial" and b.order == 2:  # ts_x1.0: a partial double is Order 1.5, its second line Dash
                attrs.update({"Order": "1.5", "Display2": "Dash"})
            elif b.delocalized:  # in a ring with a circle or ellipse (aromatic_x1.0, haptic_x1.0's arene)
                attrs["Order"] = "1.5"
            elif b.order != 1:
                attrs["Order"] = str(b.order)
            if b.persp == "bold":  # a perspective ring's front edge (haptic_x1.0)
                attrs["Display"] = "Bold"
            elif b.persp == "wedge":  # ... and the bonds to it, narrow at B
                attrs["Display"] = "WedgeBegin"
            if b.ts == "partial" and b.order == 1:
                attrs["Display"] = "Dash"
            elif b.ts == "hbond":  # ChemDraw's hydrogen bond (ts_x1.0)
                attrs.update({"Display": "Dash", "Display2": "DottedHydrogen"})
            if b.stereo:
                attrs["Display"] = {"wedge": "WedgeBegin", "hash": "WedgedHashBegin"}[b.stereo]
            if (pos := d.double_position(b)) is not None:  # drawn where ChemDraw would not place it (Zeise's ethylene)
                attrs["DoublePosition"] = pos
            if mol.lewis and not mol.lewis_lines:  # the dots show the bond; the bond keeps the chemistry
                attrs["Visible"] = "no"
            etree.SubElement(frag, "b", attrs)
        for n, i in outer_nodes:
            n.set("BondOrdering", " ".join(bond_ids[b.idx] for _, b in outer_bonds(mol, i)))
        return bond_ids

    def haptic(self, frag, mol: Molecule, d: Drawer, off: Point, node_ids: dict) -> None:
        """A haptic complex's η bonds and a ring's circle or ellipse (style-spec.md §21.1). Each η bond: a
        NodeType="MultiAttachment" node on the bound atoms (Attachments), where the drawn line starts (the
        ring's center, or margin_width off the C=C or the arc), and a bond from it to the metal; Z behind
        the ring's front bonds when the ring is above its metal, else in front. Each circle and ellipse: an
        Oval <graphic> in the fragment, as aromatic_x1.0 and haptic_x1.0 hold them (an ellipse's gaps are
        ours alone: ChemDraw draws it whole). The η³ arc is on the page (to_cdxml)."""
        from .haptic_draw import line_start, ring_ellipse
        behind = list(getattr(self, "haptic_behind_z", []))
        for g in mol.haptic:
            p = add(line_start(d, g), off)
            nid = self.ids.new()
            etree.SubElement(frag, "n", {"id": nid, "p": pts(*p), "Z": self.ids.next_z(), "NodeType": "MultiAttachment",
                                         "Attachments": " ".join(node_ids[i] for i in g.atoms)})
            z = behind.pop(0) if _eta_behind(g) else self.ids.next_z()
            etree.SubElement(frag, "b", {"id": self.ids.new(), "Z": z, "B": nid, "E": node_ids[g.metal]})
        ovals = [ring_ellipse(d, g) for g in mol.haptic if g.kind == "ring"] + \
            [(c, r, r) for c, r in (ring_circle(d, ring) for ring in mol.circles)]
        for c, a, b in ovals:
            c = add(c, off)
            attrs = {"id": self.ids.new(), "BoundingBox": pts(c[0] + a, c[1], *c), "Z": self.ids.next_z(),
                     "GraphicType": "Oval"}
            attrs["OvalType"] = "Circle" if abs(a - b) < 1e-9 else ""  # haptic_x1.0's ellipses: OvalType=""
            attrs.update({"Center3D": _p3(c), "MajorAxisEnd3D": _p3((c[0] + a, c[1])), "MinorAxisEnd3D": _p3((c[0], c[1] + b))})
            etree.SubElement(frag, "graphic", attrs)

    def decorations(self, frag, mol: Molecule, d: Drawer, off: Point, node_ids: dict) -> list[tuple]:
        """What the fragment holds besides its atoms and bonds: charge symbols, dots and a random
        copolymer's slashes. The dots' boxes (each center plus cdxml.*_box_reach)."""
        for a in mol.atoms:
            if d.charge_sign(a.idx) is not None:
                self.charge(frag, d, a, off, node_ids[a.idx])
        dot_boxes = self.dots(frag, mol, d, off, node_ids)
        if mol.polymer is not None:  # a random copolymer's slashes: <curve>s in the fragment (polymer_x1.0)
            for _, a, b in mol.polymer.slashes:
                p0, p1 = add(a, off), add(b, off)
                # no head said explicitly: without it ChemDraw applies its current curve default
                # (an arrowhead after the user had drawn curved arrows; phase 7 re-save 2026-12-03)
                etree.SubElement(frag, "curve", {"id": self.ids.new(), "Z": self.ids.next_z(), "CurveType": "0",
                                                 "ArrowheadHead": "None", "ArrowheadTail": "None",
                                                 "ArrowheadType": "Solid",
                                                 "CurvePoints": pts(*p0, *p0, *p0, *p1, *p1, *p1)})
        return dot_boxes

    def digit_text(self, d: Drawer, a, off: Point) -> tuple[str, Point, tuple]:
        """Atom a's drawn charge digits and sign ("2+", "+3"): the text, its origin with its ink
        centered where the drawing centers it, and its ink box."""
        return sign_text(d.charge_sign(a.idx), d.charge_center(a.idx), off)

    def free_text(self, text: str, p: Point, box: tuple, size: float, color: str | None = None):
        """A free <t> that ChemDraw must not read as a charge (InterpretChemically="no")."""
        t = etree.Element("t", {"id": self.ids.new(), "p": pts(*p), "BoundingBox": pts(*box),
                                "Z": self.ids.next_z(), "InterpretChemically": "no", "LineHeight": "auto"})
        etree.SubElement(t, "s", {"font": self.s_attrs["font"], "size": f"{size:g}",
                                  "color": color or self.s_attrs["color"]}).text = text
        return t

    def charge(self, frag, d: Drawer, a, off: Point, nid: str) -> None:
        """Atom a's drawn charge (§13.4). A plain ±1 or circled sign is ChemDraw's symbol bound to
        the node (<represent attribute="Charge">), box (center, center x - charge_box_dx /
        circled_box_dx, center y). Digits (2+, charge_labels texts such as +3, oxidation states)
        are one free <t> ("2+", "+3", "+"), its ink centered where the drawing centers digits and
        bars (user decision 2026-10-28): ChemDraw has no symbol for them and rebinds any free
        sign to the nearest atom. The node's Charge stays the SMILES charge."""
        sign, cx = d.charge_sign(a.idx), self.preset.cdxml
        center = d.charge_center(a.idx)
        ink = self.color_id(a.color)  # a highlighted atom's sign too (style-spec.md §18)
        if sign.superscript or a.charge_label is not None:  # δ+ / δ− too: free text, as ts_x1.0 types it
            # free text: ChemDraw binds any sign symbol to the nearest atom and resets its charge
            # to the symbol's (phase 4b gate: Fe2+ came back Fe+, every oxidation-state H a H+),
            # and reads a "+" text beside an atom as a charge unless told not to (gate round 2)
            text, p, box = self.digit_text(d, a, off)
            self.digit_texts.append(self.free_text(text, p, box, sign.size, ink))
            return
        segs, _ = sign.layout(center)
        p, q = segs[0]
        c = add(mul(add(p, q), 0.5), off)
        if sign.circled:
            sym, dx = ("CirclePlus" if sign.sign > 0 else "CircleMinus"), cx.circled_box_dx
        else:
            sym, dx = ("Plus" if sign.sign > 0 else "Minus"), cx.charge_box_dx
        g = etree.SubElement(frag, "graphic", {"id": self.ids.new(), "BoundingBox": pts(c[0], c[1], c[0] - dx, c[1]),
                                               "Z": self.ids.next_z(), **({"color": ink} if ink else {}),
                                               "GraphicType": "Symbol", "SymbolType": sym})
        etree.SubElement(g, "represent", {"attribute": "Charge", "object": nid})

    def dots(self, frag, mol: Molecule, d: Drawer, off: Point, node_ids: dict) -> list[tuple]:
        """Each atom's lone pairs (LonePair, the two dot centers counterclockwise on screen around
        the atom) and radical dots (Electron, (center, center x - cdxml.electron_box_dx, center
        y)), bound to the atom by <represent attribute="Radical"> (mech_basic_x*). The boxes
        they add to the fragment's."""
        cx = self.preset.cdxml
        boxes = []

        def symbol(sym: str, bb: tuple, centers: list[Point], owner: int | None) -> None:
            g = etree.SubElement(frag, "graphic", {"id": self.ids.new(), "BoundingBox": pts(*bb), "Z": self.ids.next_z(),
                                                   **({"color": ink} if ink else {}),
                                                   "GraphicType": "Symbol", "SymbolType": sym})
            if owner is not None:
                etree.SubElement(g, "represent", {"attribute": "Radical", "object": node_ids[owner]})
            r = cx.lone_pair_box_reach if sym == "LonePair" else cx.electron_box_reach
            boxes.extend((c[0] - r, c[1] - r, c[0] + r, c[1] + r) for c in centers)

        def pair(p: Point, q: Point, around: Point, owner: int | None) -> None:
            u, v = sub(p, around), sub(q, around)
            if u[0] * v[1] - u[1] * v[0] > 0:  # clockwise on screen (y down): swap
                p, q = q, p
            symbol("LonePair", (*p, *q), [p, q], owner)

        def oval(p: Point) -> None:  # a dot that is only a drawing (user decision 2026-10-28)
            r = self.preset.lone_pair.dot_radius
            etree.SubElement(frag, "graphic", {
                "id": self.ids.new(), "BoundingBox": pts(p[0], p[1], p[0] + r, p[1]), "Z": self.ids.next_z(),
                **({"color": ink} if ink else {}), "GraphicType": "Oval", "OvalType": "Circle Filled", "Center3D": _p3(p),
                "MajorAxisEnd3D": _p3((p[0] + r, p[1])), "MinorAxisEnd3D": _p3((p[0], p[1] + r))})
            boxes.append((p[0] - r, p[1] - r, p[0] + r, p[1] + r))

        def electron(p: Point, owner: int | None) -> None:
            symbol("Electron", (p[0], p[1], p[0] - cx.electron_box_dx, p[1]), [p], owner)

        sets = [ds for i in sorted(d.dot_sets()) for ds in d.dot_sets()[i]]
        ink = None
        for ds in sets + (d.lewis_dot_sets() if mol.lewis else []):
            i, a = ds.atom, mol.atoms[ds.atom]
            # a highlighted atom's dots; a Lewis shared pair's, its bond's (style-spec.md §18)
            ink = self.color_id(mol.bonds[ds.bond].color if ds.kind == "shared" else a.color)
            dots = [add(t, off) for t in ds.dots]
            if ds.kind == "pair":
                pair(*dots, add(a.p, off), i)
            elif ds.kind == "radical":
                electron(dots[0], i)
            elif ds.kind in ("shared", "assigned"):
                # Lewis (§13.4): each column of two dots across the bond a free LonePair (ChemDraw
                # binds an off-center one to the nearer atom: only a warning); an odd last
                # electron a filled oval, since ChemDraw makes any Electron near a node a radical
                b = mol.bonds[ds.bond]
                mid = add(mul(add(mol.atoms[b.a].p, mol.atoms[b.b].p), 0.5), off)
                around = add(a.p, off) if ds.kind == "assigned" else mid
                for k in range(0, len(dots) - 1, 2):
                    pair(dots[k], dots[k + 1], around, None)
                if len(dots) % 2:
                    oval(dots[-1])
            else:
                raise CdxmlUnsupported(f"{mol.name}: {ds.kind} dots are not written to CDXML")
        return boxes

    def nickname_template(self, mol: Molecule, a, info: LabelInfo) -> etree._Element:
        """ChemDraw's <nickname> template for a one-bond label with a reference (abbrev_x*,
        abbrev_2_x*, ligands_x*, metals_x*), else one generated from the label's SMILES
        (generated_nickname: two-bond labels such as ring NTs, groups without a reference)."""
        tpl = load_nicknames(self.preset_name).get(a.abbrev) if mol.degree(a.idx) == 1 else None
        if tpl is not None:
            return tpl
        if not info.smiles:
            raise CdxmlUnsupported(f"{mol.name}: abbreviation {a.abbrev} has no structure to write")
        return generated_nickname(info, mol.degree(a.idx), float(self.root.get("BondLength")))

    def nickname(self, n, tpl: etree._Element, mol: Molecule, a, off: Point) -> list[str]:
        """The nickname's inner <fragment> (abbrev_x*): the group from the template, turned and
        moved rigidly so its attachment atom is on `a` and its ExternalConnectionPoints (on -x in a
        one-bond template; [*:k] in bond order otherwise) point at a's neighbors; each ECP then sits
        on its bond, BondLength - 0.05 from the atom (ring NTs, abbrev_2_x*). Returns the ECP ids."""
        src = tpl.find("fragment")
        nbs = outer_bonds(mol, a.idx)
        src_ecps = [m for m in src.findall("n") if m.get("NodeType") == "ExternalConnectionPoint"]
        src_ecps.sort(key=lambda m: int(m.get("ExternalConnectionNum", "1")))
        want = [unit(sub(mol.atoms[j].p, a.p)) for j, _ in nbs]
        have = [unit(tuple(float(v) for v in m.get("p").split())) for m in src_ecps]
        c, s, mirror = _fit_turn(have, want)
        frag = etree.SubElement(n, "fragment", {"id": self.ids.new()})
        ids = {m.get("id"): self.ids.new() for m in src.findall("n")}
        reach = float(self.root.get("BondLength")) - ECP_INSET
        for m in src.findall("n"):
            vx, vy = (float(v) for v in m.get("p").split())
            vy = -vy if mirror else vy
            p = (a.x + off[0] + vx * c - vy * s, a.y + off[1] + vx * s + vy * c)
            if m in src_ecps and len(src_ecps) > 1:
                u = want[src_ecps.index(m)]
                p = (a.x + off[0] + u[0] * reach, a.y + off[1] + u[1] * reach)
            etree.SubElement(frag, "n", {"id": ids[m.get("id")], "p": pts(*p),
                                         **{k: v for k, v in m.attrib.items() if k not in ("id", "p")}})
        for b in src.findall("b"):
            etree.SubElement(frag, "b", {"id": self.ids.new(), "B": ids[b.get("B")], "E": ids[b.get("E")],
                                         **{k: v for k, v in b.attrib.items() if k not in ("id", "B", "E")}})
        ecps = [ids[m.get("id")] for m in src_ecps]
        if len(ecps) > 1:
            frag.set("ConnectionOrder", " ".join(ecps))
        return ecps

    def label(self, n, lab, text: str, off: Point, is_nickname: str | None = None,
              markup: str | None = None) -> tuple:
        """A label's <t>: `text` is the CDXML text (NH2, or an abbreviation's key, OMe, in both
        forms); `markup` its richtext form when it has italics or letter subscripts (*t*-Bu,
        L_*n*: label_runs). A salt (Label.salt) follows in CDXML order: "NH2·HCl", and on a Right
        nickname "NMe2·TFA" (ChemDraw shows TFA·Me2N; a plain Right label is stored as drawn,
        HCl·H2N, by the caller: phase 8 gate, style-spec.md §3.7)."""
        if lab.salt is not None:
            markup = f"{markup or text}·{lab.salt}"
            text = f"{text}·{abbrev.plain(lab.salt)}"
        # bonds to the right: right-justified (H2N, HO, -Cl, MeO); one glyph (-F, -H) stays Left
        right = lab.h_side == "left" and len(text) > 1
        center = lab.h_side == "center"  # draw_mol.centered_label (metals_x*: Center x3, p.x on the atom)
        x, base = lab.elem_origin  # the element's (an abbreviation's anchor glyph's) origin
        if right:  # the drawn text ends with the element or anchor glyph
            x += lab.face.advance(lab.element, lab.size)
        elif center:  # p at the advance center, as a centered caption's
            x += lab.face.advance(lab.element, lab.size) / 2
        # ChemDraw stores y half the ink top of the label's full-size glyphs below the label's
        # center line (atom y, or where center_terminal_labels moved it), not the drawn baseline:
        # 3.68 for O, C, S (OH, Cl, NO2, TMS), 3.59 for N, H, F, T (NH2, NHAc), 3.60 for Ph
        size = self.preset.text.label_size  # (lab.size is the anchor's: a subscript N3's 3)
        mid = base - self.preset.ratios.label_baseline_per_size * size
        y = mid + max(r.face.text_ink_bounds(r.text, r.size)[3] for r in lab.runs if r.size == size) / 2
        box = union_box(r.bbox() for r in lab.runs)  # in the stored frame too: moved by y - base
        dx = lab.internal_dx  # ChemDraw's own place of the text (Ts, N3: draw_mol.Label)
        box = (box[0] + dx + off[0], box[1] + y - base + off[1], box[2] + dx + off[0], box[3] + y - base + off[1])
        just = "Right" if right else "Center" if center else "Left"
        # nh_x*: NH, H above / below (LineStarts 2 4 / 2 3); abbrev_2_x*: NTs, Ts above / below (3 5 / 2 4)
        head, tail = len(lab.element), len(text) - len(lab.element)
        vertical = {"top": ("Above", f"{tail + 1} {len(text) + 2}"),
                    "bottom": ("Below", f"{head + 1} {len(text) + 1}")}.get(lab.h_side)
        if lab.h_side == "top":  # p is on the first line, the H's (the tail's)
            y -= self.preset.cdxml.h_above_rise if text == lab.element + "H" else self.preset.cdxml.tail_above_rise
        attrs = {"p": pts(x + off[0], y + off[1]), "BoundingBox": pts(*box)}
        if self.label_color is not None:  # highlight_x1.0: color after BoundingBox
            attrs["color"] = self.label_color
        attrs["LabelJustification"] = just
        if right or center:
            attrs["Justification"] = just
        if vertical:
            attrs["LabelAlignment"], attrs["LineStarts"] = vertical
        elif len(text) > 1:
            attrs["LabelAlignment"] = just
        if is_nickname:
            attrs["IsNickname"] = is_nickname
        t = etree.SubElement(n, "t", attrs)
        for face, run in label_runs(markup or text, self.s_attrs["face"]):
            etree.SubElement(t, "s", {**self.s_attrs, "face": face,
                                      "color": self.label_color or self.s_attrs["color"]}).text = run
        return box


    # ------------------------------------------------------------------ captions

    def _runs(self, text: CdxText) -> list[tuple[dict, str]]:
        """(<s> attributes, text) per run, line breaks on the last run of each line, adjacent
        runs with the same attributes merged."""
        size = f"{text.size or self.preset.text.caption_size:g}"
        out: list[tuple[dict, str]] = []
        for k, ln in enumerate(text.lines):
            for j, part in enumerate(ln.parts):
                font = self.caption_fonts[part.style]
                if font is None:
                    raise ValueError(f"CDXML header has no font for {part.style} captions; run scripts/cdxml_headers.py")
                face = FACE_BITS[part.style] | SCRIPT_BITS[part.script]
                attrs = {"font": font, "size": size, "color": self.root.get("color", "0")}
                if face:
                    attrs["face"] = str(face)
                t = part.text + ("\n" if j == len(ln.parts) - 1 and k < len(text.lines) - 1 else "")
                if out and out[-1][0] == attrs:
                    out[-1] = (attrs, out[-1][1] + t)
                else:
                    out.append((attrs, t))
        return out

    def captions(self, page, text: CdxText, off: Point) -> list[tuple[str, tuple]]:
        """The <t>s of a caption: one, or one per line for a stacked caption with a sub- or
        superscript (ChemDraw sets those lines 11.775 apart at x1.0, not our 10.825 / 10.975: gate
        2026-10-28, style-spec.md §13.1). [(id, BoundingBox)]."""
        if len(text.lines) > 1 and any(p.script != "base" for ln in text.lines for p in ln.parts):
            return [self.caption(page, CdxText([ln], text.justify), off) for ln in text.lines]
        return [self.caption(page, text, off)]

    def caption(self, page, text: CdxText, off: Point) -> tuple[str, tuple]:
        """A <t> on the page; (its id, its BoundingBox)."""
        first = text.lines[0]
        x0, base = first.x0, first.baseline
        x = x0 + (first.advance / 2 if text.justify == "Center" else 0.0)
        box = list(union_box(ln.ink() for ln in text.lines))
        if len(text.lines) > 1:  # ChemDraw's stacked caption box reaches each full-size line end
            for ln in text.lines:
                if ln.parts and ln.parts[-1].script == "base":
                    box[2] = max(box[2], ln.x0 + ln.advance)
        box = shift_box(box, off)
        tid = self.ids.new()
        attrs = {"id": tid, "p": pts(x + off[0], base + off[1]), "BoundingBox": pts(*box), "Z": self.ids.next_z()}
        if text.justify == "Center":
            attrs["CaptionJustification"] = attrs["Justification"] = "Center"
        elif text.justify != "Left":
            raise ValueError(f"caption justification {text.justify!r}: Left or Center")
        attrs["LineHeight"] = "auto"
        if len(text.lines) > 1:
            # our drawn pitch, pinned: ChemDraw's "auto" depends on the glyphs (10.05 for "65%" under a line, 10.46
            # for "(1 to 3)", 10.54 for "migratory insertion": gate phase 23), not our SVG's
            pitches = {round(b.baseline - a.baseline, 2) for a, b in zip(text.lines, text.lines[1:])}
            if len(pitches) > 1:
                raise ValueError(f"caption {text.lines[0].text!r}: lines at pitches {sorted(pitches)}; one LineHeight each")
            attrs["LineHeight"] = f"{pitches.pop():g}"
            ends, n = [], 0
            for k, ln in enumerate(text.lines):
                n += len(ln.text.encode()) + (1 if k < len(text.lines) - 1 else 0)  # UTF-8 bytes: "°" counts 2
                ends.append(str(n))
            attrs["LineStarts"] = " ".join(ends)
        t = etree.SubElement(page, "t", attrs)
        for a, txt in self._runs(text):
            etree.SubElement(t, "s", a).text = txt
        return tid, box

    # ------------------------------------------------------------------ arrows

    def arrow_ends(self, a: CdxArrow) -> tuple[Point, Point]:
        """(Tail3D, Head3D) for a drawn arrow (module docstring)."""
        if a.kind == "equilibrium":
            d = mul(unit(sub(a.head, a.tail)), self.preset.equilibrium.stagger)
            return add(a.tail, d), sub(a.head, d)
        if a.kind == "equilibrium_reactants":
            return a.head, a.tail
        if a.kind in ("forward", "equilibrium_products", "resonance", "retro", *NO_REACTION_MARKS):
            return a.tail, a.head
        raise ValueError(f"unknown arrow kind {a.kind!r}")

    def arrow_attrs(self, a: CdxArrow) -> dict:
        """The <arrow> head attributes, in ChemDraw's order."""
        variant = a.variant or self.preset.arrow.default_head
        if a.kind == "retro":  # arrows_retro_x1.0 (style-spec.md §3.8)
            if variant not in self.preset.cdxml.retro_heads:
                raise ValueError(f"no CDXML retrosynthetic head attributes for {variant!r} (preset cdxml.retro_heads)")
            size, center, width, spacing = self.preset.cdxml.retro_heads[variant]
            return {"FillType": "None", "ArrowheadHead": "Full", "ArrowheadType": "Angle", "HeadSize": str(size),
                    "ArrowheadCenterSize": str(center), "ArrowheadWidth": str(width), "ArrowShaftSpacing": str(spacing)}
        if variant not in self.preset.cdxml.arrow_heads:
            raise ValueError(f"no CDXML head attributes for arrow head {variant!r} (preset cdxml.arrow_heads)")
        size, center, width = self.preset.cdxml.arrow_heads[variant]
        eq = a.kind.startswith("equilibrium")
        attrs = {"FillType": "None", "ArrowheadHead": "HalfLeft" if eq else "Full"}
        if eq or a.kind == "resonance":
            attrs["ArrowheadTail"] = "HalfLeft" if eq else "Full"
        attrs.update({"ArrowheadType": "Solid", "HeadSize": str(size), "ArrowheadCenterSize": str(center),
                      "ArrowheadWidth": str(width)})
        if eq:
            attrs["ArrowShaftSpacing"] = str(round(self.preset.equilibrium.shaft_spacing / self.line_width * 100))
            if a.kind != "equilibrium":
                attrs["ArrowEquilibriumRatio"] = str(round(self.preset.ratios.equilibrium_long_per_short * 100))
        if a.kind in NO_REACTION_MARKS:
            attrs["NoGo"] = NO_REACTION_MARKS[a.kind].capitalize()  # Cross | Hash (arrows_retro_x1.0)
        return attrs

    def arrow_box(self, a: CdxArrow, attrs: dict, tail3d: Point, head3d: Point) -> tuple:
        """<arrow> BoundingBox of a horizontal arrow (module docstring). A slanted one (a cycle
        branch, style-spec.md §15.5): its drawn ink box, as ChemDraw's re-saves store it (gate phase 21:
        within 0.5 pt); without one, the horizontal box turned onto it, boxed."""
        if a.ink is not None and abs(a.head[1] - a.tail[1]) > 1e-6:
            return a.ink
        if abs(a.head[1] - a.tail[1]) > 1e-6:
            L, u = math.dist(a.tail, a.head), unit(sub(a.head, a.tail))
            flat = CdxArrow((0.0, 0.0), (L, 0.0), a.kind, a.variant)
            x0, y0, x1, y1 = self.arrow_box(flat, attrs, *self.arrow_ends(flat))
            pts_ = [add(a.tail, add(mul(u, x), mul((-u[1], u[0]), y))) for x in (x0, x1) for y in (y0, y1)]
            return (min(p[0] for p in pts_), min(p[1] for p in pts_), max(p[0] for p in pts_), max(p[1] for p in pts_))
        y, mpad = a.tail[1], self.preset.cdxml.mark_box_pad
        x0, x1 = min(a.tail[0], a.head[0]), max(a.tail[0], a.head[0])
        if a.kind == "retro":  # the arms' reach across, the tip padded more (arrows_retro_x1.0, §3.8)
            reach = self.preset.retro_head(a.variant).arm_reach + mpad
            return (x0 - mpad, y - reach, x1 + self.preset.cdxml.retro_box_tip, y + reach)
        if a.kind in NO_REACTION_MARKS:  # the mark's center lines' reach across
            reach = self.preset.no_reaction_mark(a.variant).mark_size / 2 + mpad
            return (x0 - mpad, y - reach, x1 + mpad, y + reach)
        lw = self.line_width
        half = int(attrs["ArrowheadWidth"]) * lw / 100 + int(attrs.get("ArrowShaftSpacing", 0)) * lw / 200
        pad = self.preset.cdxml.arrow_box_pad
        if a.kind == "forward":
            top, bottom = pad, 0.0
        elif a.kind == "resonance":
            top = bottom = self.preset.cdxml.resonance_box_pad
        else:
            top = bottom = pad if head3d[0] > tail3d[0] else 0.0
        return (min(a.tail[0], a.head[0]), y - half - top, max(a.tail[0], a.head[0]), y + half + bottom)

    def arrow(self, page, a: CdxArrow, off: Point) -> tuple[str, str, tuple, etree._Element]:
        """The legacy <graphic> on the page and its <arrow> (returned, appended later); (graphic
        id, arrow id, box, arrow element)."""
        attrs = self.arrow_attrs(a)
        tail3d, head3d = (add(p, off) for p in self.arrow_ends(a))
        ink = None if a.ink is None else (a.ink[0] + off[0], a.ink[1] + off[1], a.ink[2] + off[0], a.ink[3] + off[1])
        a = CdxArrow(add(a.tail, off), add(a.head, off), a.kind, a.variant, ink)
        box = self.arrow_box(a, attrs, tail3d, head3d)
        c = mul(add(head3d, tail3d), 0.5)
        d = sub(head3d, tail3d)
        gid, aid, el = self.superseded(
            page, (*head3d, *tail3d), {
                "GraphicType": "Line",
                "ArrowType": {"forward": "FullHead", "resonance": "Resonance", "retro": "RetroSynthetic",
                              **{k: "FullHead" for k in NO_REACTION_MARKS}}.get(a.kind, "Equilibrium"),
                "HeadSize": attrs["HeadSize"]},
            box, {**attrs, "Head3D": _p3(head3d), "Tail3D": _p3(tail3d), "Center3D": _p3(c),
                  "MajorAxisEnd3D": _p3(add(c, d)), "MinorAxisEnd3D": _p3(add(c, (-d[1], d[0])))})
        return gid, aid, box, el

    def superseded(self, page, graphic_box: tuple, graphic_attrs: dict, arrow_box: tuple,
                   arrow_attrs: dict) -> tuple[str, str, etree._Element]:
        """A legacy <graphic SupersededBy> on the page and its <arrow> (returned, appended later),
        sharing one Z; (graphic id, arrow id, arrow element)."""
        gid, aid, z = self.ids.new(), self.ids.new(), self.ids.next_z()
        etree.SubElement(page, "graphic", {"id": gid, "SupersededBy": aid, "BoundingBox": pts(*graphic_box), "Z": z,
                                           **graphic_attrs})
        el = etree.Element("arrow", {"id": aid, "BoundingBox": pts(*arrow_box), "Z": z, **arrow_attrs})
        return gid, aid, el


    def arc(self, page, a: CdxArc, off: Point) -> tuple[str, tuple, etree._Element]:
        """An arc arrow (style-spec.md §15.1): the legacy <graphic GraphicType="Arc"> on the page and
        its <arrow> (returned, appended later); (graphic id, box, arrow element)."""
        c = add(a.center, off)
        a0, a1 = (a.a1, a.a0) if a.kind == "equilibrium_reactants" else (a.a0, a.a1)  # Head3D at the start
        tail, head = arc_point(c, a.r, a0), arc_point(c, a.r, a1)
        sweep = math.degrees(a1 - a0)
        if a.kind == "none":
            attrs = self.arrow_attrs(CdxArrow(tail, head, "forward", a.variant))
            del attrs["ArrowheadHead"]
            arrow_type = None
        elif a.kind in ARROW_TYPES:
            attrs = self.arrow_attrs(CdxArrow(tail, head, a.kind, a.variant))
            arrow_type = "FullHead" if a.kind == "forward" else "HalfHead"
        else:
            raise ValueError(f"unknown arc kind {a.kind!r}")
        if a.ink is not None:
            ink = shift_box(a.ink, off)
        elif a.kind == "none":
            ink = Path(arc_segments(c, a.r, a.a0, a.a1), fill=False, stroke=self.preset.arrow.shaft_width,
                       closed=False).ink_bbox()
        else:
            ink = arc_step_arrow(a.kind, c, a.r, a.a0, a.a1, self.preset, "arc", a.variant).ink_bbox()
        spacing = {k: attrs.pop(k) for k in ("ArrowShaftSpacing", "ArrowEquilibriumRatio") if k in attrs}
        tool = next((t for t in ARC_TOOLS if abs(round(sweep, 1)) <= t), 360)
        gid, _, el = self.superseded(
            page, (*head, *c), {
                "GraphicType": "Arc", **({"ArrowType": arrow_type} if arrow_type else {}), "HeadSize": attrs["HeadSize"],
                # a headless arc's graphic has the other sign (arcs_eq_x*: all six)
                "AngularSize": _angle(math.copysign(tool, -sweep if arrow_type is None else sweep))},
            ink, {**attrs, "AngularSize": _angle(sweep), **spacing, "Head3D": _p3(head), "Tail3D": _p3(tail),
                  "Center3D": _p3(c), "MajorAxisEnd3D": _p3(add(c, (a.r, 0.0))),
                  "MinorAxisEnd3D": _p3(add(c, (0.0, a.r)))})
        return gid, ink, el

    # ------------------------------------------------------------------ brackets

    def bracket(self, page, br: CdxBracket, off: Point) -> tuple:
        """A free bracket <graphic> (resonance_x*; no <bracketedgroup>, user decision
        2026-10-28): BoundingBox the bar's ends, the bottom first for "[" and the top first for
        "]", as ChemDraw writes them; its drawn ink box."""
        x, top, bottom = br.x + off[0], br.top + off[1], br.bottom + off[1]
        ys = (bottom, top) if br.side == "left" else (top, bottom)
        etree.SubElement(page, "graphic", {
            "id": self.ids.new(), "BoundingBox": pts(x, ys[0], x, ys[1]), "Z": self.ids.next_z(),
            "GraphicType": "Bracket", "BracketType": "Square", "LipSize": str(self.preset.cdxml.bracket_lip_size)})
        if br.ink is not None:
            return shift_box(br.ink, off)
        return square_bracket(x, top, bottom, br.side, self.preset).ink_bbox()

    # ------------------------------------------------------------------ polymers

    def _label_s(self, parent, runs: list[richtext.Run], size: float) -> None:
        for r in runs:
            attrs = {"font": self.caption_fonts["italic" if r.style == "italic" else "regular"], "size": f"{size:g}",
                     "color": self.root.get("color", "0")}
            if r.style == "italic":
                attrs["face"] = "2"
            etree.SubElement(parent, "s", attrs).text = r.text

    def polymer(self, page, mol: Molecule, dec: Decoration, off: Point) -> tuple[list[tuple], list[etree._Element]]:
        """A polymer's brackets as ChemDraw's (polymer_x1.0, style-spec.md §17): per pair, the
        ']' <graphic> with BracketUsage MultipleGroup, its repeat count in the "bracketusage" tag and
        the subscript in "parameterizedBracketLabel" (offset from the bar's top), then the '['; a
        <bracketedgroup> with the enclosed atoms and each crossing bond, returned to be written
        after the schemes; the ratio as a caption. Uses the ids of the fragment written last and
        the brackets its decoration drew (molecule coordinates)."""
        node_ids, bond_ids = self.frag_ids
        marks, size = mol.polymer, self.preset.polymer.label_size
        face = load_face("Regular")
        lip_size = str(self.preset.cdxml.bracket_lip_size)
        boxes, groups = [shift_box(g.ink_bbox(), off) for g in dec.brackets], []

        def labelled(p0: Point, p1: Point, kind: str, label: str, origin: Point) -> etree._Element:
            """A ']' (or a repeat's far bracket): BracketUsage MultipleGroup, the repeat count and the subscript."""
            count = label if label.isdigit() else "1"
            gr = etree.SubElement(page, "graphic", {
                "id": self.ids.new(), "BoundingBox": pts(*p0, *p1), "Z": self.ids.next_z(),
                "GraphicType": "Bracket", "BracketType": kind, "LipSize": lip_size, "BracketUsage": "MultipleGroup"})
            tag = etree.SubElement(gr, "objecttag", {"id": "1", "TagType": "Unknown", "Name": "bracketusage"})
            ink = face.text_ink_bounds(count, size)
            tt = etree.SubElement(tag, "t", {"p": "0 0", "BoundingBox": pts(ink[0], -ink[3], ink[2], -ink[1]),
                                             "IgnoreWarnings": "yes", "CaptionLineHeight": "variable"})
            self._label_s(tt, [richtext.Run(count)], size)
            ln = richtext.layout_line(subscript_runs(label), origin[0] - off[0], origin[1] - off[1], size, self.preset)
            tag = etree.SubElement(gr, "objecttag", {"id": "2", "TagType": "Unknown", "Visible": "no",
                                                     "PositioningType": "offset",
                                                     "PositioningOffset": pts(origin[0] - p0[0], origin[1] - p0[1]),
                                                     "Name": "parameterizedBracketLabel"})
            lbox = shift_box(ln.ink(), off)
            tt = etree.SubElement(tag, "t", {"p": pts(*origin), "BoundingBox": pts(*lbox), "Visible": "no",
                                             "CaptionLineHeight": "variable"})
            self._label_s(tt, subscript_runs(label), size)
            boxes.append(lbox)
            return gr

        def plain(p0: Point, p1: Point, kind: str) -> etree._Element:
            return etree.SubElement(page, "graphic", {
                "id": self.ids.new(), "BoundingBox": pts(*p0, *p1), "Z": self.ids.next_z(),
                "GraphicType": "Bracket", "BracketType": kind, "LipSize": lip_size})

        def group(atoms: list[int], label: str) -> etree._Element:
            return etree.Element("bracketedgroup", {"id": self.ids.new(),
                                                    "BracketedObjectIDs": " ".join(node_ids[i] for i in atoms),
                                                    "BracketUsage": "MultipleGroup",
                                                    "RepeatCount": label if label.isdigit() else "1"})

        def attach(bg: etree._Element, g: etree._Element, bi: int, inner: int) -> None:
            att = etree.SubElement(bg, "bracketattachment", {"id": self.ids.new(), "GraphicID": g.get("id")})
            etree.SubElement(att, "crossingbond", {"id": self.ids.new(), "BondID": bond_ids[bi],
                                                   "InnerAtomID": node_ids[inner]})

        by_pair: dict[int, etree._Element] = {}
        for k, pr in enumerate(marks.pairs):
            top, bottom = pr.top + off[1], pr.bottom + off[1]
            xl, xr = pr.x[0] + off[0], pr.x[1] + off[0]
            origin = (pr.label_origin[0] + off[0], pr.label_origin[1] + off[1])
            gr = labelled((xr, top), (xr, bottom), "Square", pr.label, origin)
            gl = plain((xl, bottom), (xl, top), "Square")
            if pr.group is None:
                bg = group(pr.atoms, pr.label)
                groups.append(bg)
            else:  # a crosslinked chain's pair in the first chain's group: four brackets (polymer_2_x1.0)
                bg = by_pair[pr.group]
                ids = bg.get("BracketedObjectIDs").split() + [node_ids[i] for i in pr.atoms]
                bg.set("BracketedObjectIDs", " ".join(ids))
            by_pair[k] = bg
            for g, (bi, inner) in zip((gl, gr), pr.crossing):
                attach(bg, g, bi, inner)
        for rp in marks.repeats:  # nested: inside the pair's group, after its attachments (the DTD's order); grafts alone
            kind = "Round" if rp.shape == "round" else "Square"
            (n0, n1), (f0, f1) = [(add(a, off), add(b, off)) for a, b in rp.bars]
            gf = labelled(f0, f1, kind, rp.label, add(rp.label_origin, off))
            gn = plain(n0, n1, kind)
            bg = group(rp.atoms, rp.label)
            for g, (bi, inner) in zip((gn, gf), rp.crossing):
                attach(bg, g, bi, inner)
            if rp.nested_in is None:
                groups.append(bg)
            else:
                by_pair[rp.nested_in].append(bg)
        if marks.ratio:
            _, b = self.caption(page, CdxText([ratio_line(marks, self.preset)]), off)
            boxes.append(b)
        for text, origin in marks.extra_ratios:
            ln = richtext.layout_line(text, origin[0], origin[1], self.preset.text.caption_size, self.preset)
            _, b = self.caption(page, CdxText([ln]), off)
            boxes.append(b)
        return boxes, groups

    # ------------------------------------------------------------------ transition states, bracketed ions

    def brackets(self, mol: Molecule, dec: Decoration, off: Point) -> tuple[list[tuple], list, list, list]:
        """A transition state's brackets and ‡ as ts_x1.0 holds them (style-spec.md §19.2): the ']'
        <graphic GraphicType="Bracket" BracketType="Square" LipSize> with an <objecttag Name="bracketusage">
        (BoundingBox top first), then the '[' (bottom first); ‡ a free <t> at polymer.label_size; a
        <bracketedgroup> with every node of the fragment and a <bracketattachment> per bracket ('[' first).
        A bracketed ion (§20.1) the same, with its charge for the ‡: a free <t> ("+", "2−",
        InterpretChemically="no", never a Symbol, which ChemDraw binds to the nearest atom), or a free
        CirclePlus / CircleMinus <graphic> with no <represent> for a circled ±1.
        Returns (ink boxes, texts, graphics, bracketed groups), written where the page order puts them.
        Uses the ids of the fragment written last, and the decoration's marks and brackets
        (molecule coordinates)."""
        node_ids, _ = self.frag_ids
        t: BracketMarks = dec.data
        top, bottom = t.top + off[1], t.bottom + off[1]
        xl, xr = t.x[0] + off[0], t.x[1] + off[0]
        texts, marks, dboxes = [], [], []
        if t.dagger is not None:
            face = load_face("Regular")
            size = self.preset.polymer.label_size
            ox, oy = t.dagger[0] + off[0], t.dagger[1] + off[1]
            ink = face.text_ink_bounds(DAGGER, size)
            dbox = (ox + ink[0], oy - ink[3], ox + ink[2], oy - ink[1])
            txt = etree.Element("t", {"id": self.ids.new(), "p": pts(ox, oy), "BoundingBox": pts(*dbox),
                                      "Z": self.ids.next_z(), "LineHeight": "auto"})
            etree.SubElement(txt, "s", {"font": self.s_attrs["font"], "size": f"{size:g}",
                                        "color": self.s_attrs["color"]}).text = DAGGER
            texts, dboxes = [txt], [dbox]
        elif t.charge is not None and t.charge.circled:  # a free ring symbol, bound to nothing
            segs, _ = t.charge.layout(t.charge_center)
            c = add(mul(add(*segs[0]), 0.5), off)
            g = etree.Element("graphic", {"id": self.ids.new(),
                                          "BoundingBox": pts(c[0], c[1], c[0] - self.preset.cdxml.circled_box_dx, c[1]),
                                          "Z": self.ids.next_z(), "GraphicType": "Symbol",
                                          "SymbolType": "CirclePlus" if t.charge.sign > 0 else "CircleMinus"})
            marks.append(g)
            hw = t.charge.half_size()
            dboxes.append(shift_box((t.charge_center[0] - hw[0], t.charge_center[1] - hw[1],
                                     t.charge_center[0] + hw[0], t.charge_center[1] + hw[1]), off))
        elif t.charge is not None:
            text, p, box = sign_text(t.charge, t.charge_center, off)
            texts.append(self.free_text(text, p, box, t.charge.size))
            dboxes.append(box)
        lip = str(self.preset.cdxml.bracket_lip_size)
        gr = etree.Element("graphic", {"id": self.ids.new(), "BoundingBox": pts(xr, top, xr, bottom), "Z": self.ids.next_z(),
                                       "GraphicType": "Bracket", "BracketType": "Square", "LipSize": lip})
        etree.SubElement(gr, "objecttag", {"id": "1", "TagType": "Unknown", "Name": "bracketusage"})
        gl = etree.Element("graphic", {"id": self.ids.new(), "BoundingBox": pts(xl, bottom, xl, top), "Z": self.ids.next_z(),
                                       "GraphicType": "Bracket", "BracketType": "Square", "LipSize": lip})
        bg = etree.Element("bracketedgroup", {"id": self.ids.new(),
                                              "BracketedObjectIDs": " ".join(node_ids[a.idx] for a in mol.atoms)})
        for g in (gl, gr):
            etree.SubElement(bg, "bracketattachment", {"id": self.ids.new(), "GraphicID": g.get("id")})
        boxes = [shift_box(g.ink_bbox(), off) for g in dec.brackets] + dboxes
        return boxes, texts, [gr, gl] + marks, [bg]

    # ------------------------------------------------------------------ curved arrows

    def curve(self, page, c: CdxCurve, off: Point) -> tuple:
        """A free <curve> on the page (§13.2); its ink box. CurvePoints: (in-handle, anchor,
        out-handle) per anchor, the end handles mirrored (2p0 - c1, 2p3 - c2). The last anchor
        is the stroke end (mech_basic_x*). A fishhook has the same six points: the references'
        third anchor (a repeat of the last, with its handles) is a zero-length loop that ChemDraw
        draws and edits as an extra node, as long as our end handle (gate 2026-10-28)."""
        p0, c1, c2, p3 = (add(p, off) for p in (c.p0, c.c1, c.c2, c.p3))
        cps = [sub(mul(p0, 2), c1), p0, c1, c2, p3, sub(mul(p3, 2), c2)]
        attrs = {"id": self.ids.new(), "Z": self.ids.next_z()}
        if self.color_id(c.color) is not None:  # highlight_x1.0: color after Z
            attrs["color"] = self.color_id(c.color)
        if c.kind == "two_electron":
            attrs.update({"CurveType": "8", "ArrowheadHead": "Full"})
        elif c.kind == "fishhook":
            side = fishhook_side(c1, c2, p3)
            attrs.update({"CurveType": "32", "ArrowheadHead": "HalfRight" if side > 0 else "HalfLeft"})
        else:
            raise ValueError(f"unknown curved arrow kind {c.kind!r}")
        attrs.update({"ArrowheadType": "Solid", "CurvePoints": pts(*(v for q in cps for v in q))})
        etree.SubElement(page, "curve", attrs)
        if c.ink is not None:
            return shift_box(c.ink, off)
        return curved_arrow(p0, c1, c2, p3, c.kind, self.preset).ink_bbox()


def _p3(p: Point) -> str:
    return f"{pts(*p)} 0"


def _angle(deg: float) -> str:
    """An AngularSize as ChemDraw writes it: one decimal, none when whole (59.9, -60, 120)."""
    s = f"{deg:.1f}".removesuffix(".0")
    return "0" if s == "-0" else s


def warn_stderr(msg: str) -> None:
    print(f"warning: {msg}", file=sys.stderr)


def _attrs_first(el: etree._Element, first: dict[str, str]) -> None:
    """Put `first` (set in that order) before el's other attributes. An attribute el already
    has keeps its place in `first` but its old value."""
    old = dict(el.attrib)
    el.attrib.clear()
    for k, v in first.items():
        el.set(k, v)
    for k, v in old.items():
        el.set(k, v)


def to_cdxml(scheme: CdxScheme | list[tuple[Molecule, Drawer, Point]], preset_name: str, name: str = "",
             warn: Callable[[str], None] = warn_stderr) -> str:
    """CDXML text for a CdxScheme, or for a list of species: (molecule, its Drawer, the offset
    added to its coordinates). The Drawer's labels must be in molecule coordinates (Drawer.draw
    leaves them so)."""
    if not isinstance(scheme, CdxScheme):
        scheme = CdxScheme(list(scheme))
    header = load_header(preset_name)
    w = _Writer(header, preset_name, warn)
    root = w.root
    page = root.find("page")
    page.set("id", w.ids.new())
    frag_ids, boxes, arrows, eta3_arcs = [], [], [], []
    polymer_graphics, bracketed, salts = [], [], []
    for mol, d, off in scheme.species:
        drawing = d.drawing(mol.name)
        boxes.append(w.fragment(page, mol, d, drawing, off))
        frag_ids.append(page[-1].get("id"))
        for dec in drawing.decorations:  # none is part of the fragment
            if dec.cdxml_kind == "polymer":  # brackets after the fragments and captions, as polymer_x1.0 has them
                holder = etree.Element("holder")
                b, groups = w.polymer(holder, mol, dec, off)
                boxes += b
                polymer_graphics += list(holder)
                bracketed += groups
            elif dec.cdxml_kind == "salt":  # Molecule.salt: a free caption beside the fragment, as a number is
                salts.append((dec.data, off))
            elif dec.cdxml_kind == "brackets":  # ts_x1.0: ‡ / charge with the free texts, brackets with the graphics
                b, texts, graphics, groups = w.brackets(mol, dec, off)
                boxes += b
                w.digit_texts += texts
                polymer_graphics += graphics
                bracketed += groups
            else:
                raise CdxmlUnsupported(f"{mol.name}: a {dec.cdxml_kind} decoration is not written to CDXML")
        eta3_arcs += haptic_arcs(mol, d, off)  # headless arc arrows on the page (haptic_x1.0), with the arcs
    page.extend(w.digit_texts)
    for line, off in salts:  # after every fragment: the references keep <t>s after the fragments
        boxes += [b for _, b in w.captions(page, CdxText([line], size=w.preset.text.label_size), off)]
    page.extend(el for el in polymer_graphics if el.tag == "t")  # ratio captions
    polymer_graphics = [el for el in polymer_graphics if el.tag != "t"]
    text_ids = []  # per CdxText, its <t> ids
    for t in scheme.texts:
        written = w.captions(page, t, scheme.offset)
        text_ids.append([tid for tid, _ in written])
        boxes += [b for _, b in written]
    graphic_ids = []
    for a in scheme.arrows:
        gid, _, b, el = w.arrow(page, a, scheme.offset)
        graphic_ids.append(gid)
        arrows.append(el)
        boxes.append(b)
    arc_ids = []
    for a in scheme.arcs:
        gid, b, el = w.arc(page, a, scheme.offset)
        arc_ids.append(gid)
        arrows.append(el)
        boxes.append(b)
    for arc in eta3_arcs:
        _, b, el = w.arc(page, arc, (0.0, 0.0))
        arrows.append(el)
        boxes.append(b)
    page.extend(polymer_graphics)
    for br in scheme.brackets:
        boxes.append(w.bracket(page, br, scheme.offset))
    for c in scheme.curves:
        boxes.append(w.curve(page, c, scheme.offset))
    for steps in scheme.schemes:
        sch = etree.SubElement(page, "scheme", {"id": w.ids.new()})
        for st in steps:
            attrs = {"id": w.ids.new()}
            for key, ids in (("ReactionStepReactants", [frag_ids[i] for i in st.reactants]),
                             ("ReactionStepProducts", [frag_ids[i] for i in st.products]),
                             ("ReactionStepArrows", ([] if st.arrow is None else [graphic_ids[st.arrow]])
                              + [arc_ids[i] for i in st.arcs]),
                             ("ReactionStepObjectsAboveArrow", [frag_ids[i] for i in st.above_species]
                              + [j for i in st.above for j in text_ids[i]]),
                             ("ReactionStepObjectsBelowArrow", [frag_ids[i] for i in st.below_species]
                              + [j for i in st.below for j in text_ids[i]])):
                if ids:
                    attrs[key] = " ".join(ids)
            etree.SubElement(sch, "step", attrs)
    page.extend(bracketed)
    page.extend(arrows)
    box = union_box(boxes) if boxes else (0.0, 0.0, 0.0, 0.0)
    # CreationProgram, Name and BoundingBox first, as ChemDraw orders them
    _attrs_first(root, {"CreationProgram": f"chem-svg-cdxml {version('chem-svg-cdxml')}", "Name": name,
                        "BoundingBox": pts(*box)})
    # Whole pages of the template's size, enough for the drawing: ChemDraw offers to expand a
    # page it doesn't fit in, and writes BoundingBox="0 0 1080 720" WidthPages="2" (re-save of
    # m1_smiles_x1.0, 2026-10-28).
    x0, y0, pw, ph = (float(v) for v in page.get("BoundingBox").split())
    pw, ph = (pw - x0) / int(page.get("WidthPages")), (ph - y0) / int(page.get("HeightPages"))
    wide, tall = max(1, math.ceil((box[2] - x0) / pw)), max(1, math.ceil((box[3] - y0) / ph))
    page.set("BoundingBox", f"{x0:g} {y0:g} {x0 + wide * pw:g} {y0 + tall * ph:g}")
    page.set("WidthPages", str(wide))
    page.set("HeightPages", str(tall))
    _attrs_first(page, {"id": page.get("id")})  # page id first, as in the references
    return etree.tostring(header, xml_declaration=True, encoding="UTF-8", doctype=header.docinfo.doctype,
                          pretty_print=True).decode()


def species_records(placed: list[Placed], svg_offset: Point = (0.0, 0.0)) -> CdxScheme:
    """The CdxScheme of laid-out species (each Placed's molecule, Drawer and offset), in the frame
    of the SVG that to_svg wrote with `svg_offset`."""
    out = CdxScheme([(p.mol, p.drawer, add(p.offset, svg_offset)) for p in placed], offset=svg_offset)
    for p in placed:  # a propagation loop: an arc arrow (§15.3) and a centered caption (style-spec.md §15.6)
        lp = p.loop
        if lp is not None:
            out.arcs.append(CdxArc(lp.center, lp.r, lp.a0, lp.a1, "forward", lp.variant, lp.group.children[0].ink_bbox()))
            if lp.lines:
                out.texts.append(CdxText(list(lp.lines), "Center"))
            if lp.monomer is not None:  # after every species, so step indices stay the species'
                m, d, o = lp.monomer
                out.species.append((m, d, add(o, svg_offset)))
    return out


def m1_records(m1: M1Layout, svg_offset: Point = (0.0, 0.0)) -> CdxScheme:
    """The CdxScheme of M1 species side by side (placed.m1_layout): species_records, then the
    numbers and captions under them."""
    out = species_records(m1.placed, svg_offset)
    out.texts += tag_texts(m1.tags)
    return out


def tag_texts(tags: dict[str, Tag]) -> list[CdxText]:
    """The text under each species (placed.Tag) as captions: the compound numbers first, as 1.0
    wrote them (a Left <t> each), then each caption (C18): one line Left, as a number; several one
    centered <t> (captions(): a <t> per line when one has a sub- or superscript)."""
    out = [CdxText([t.number]) for t in tags.values() if t.number is not None]
    out += [CdxText.block(t.caption) for t in tags.values() if t.caption]
    return out


def _plus_text(run: TextRun) -> CdxText:
    """A '+' the layout placed (row.plus), as a caption."""
    return CdxText([richtext.Line([run], run.advance(), False, "+", [richtext.Run("+")])])


def scheme_records(lay: SchemeLayout, spec: Spec, svg_offset: Point = (0.0, 0.0)) -> CdxScheme:
    """The CdxScheme of a laid-out scheme, in the frame of the SVG that to_svg wrote with
    `svg_offset`. No layout here: positions are the layout's records."""
    names = list(lay.species)
    out = species_records(list(lay.species.values()), svg_offset)
    out.texts += [_plus_text(run) for run in lay.pluses]
    out.texts += [CdxText([ln]) for ln in lay.coefficients]  # free captions, not in the step (polymer_x1.0's n)
    by_n = {st.n: st for st in lay.steps}
    by_res = {res.n: res for res in lay.resonance}
    for i, st in enumerate(spec.steps, 1):
        if i == 1 or getattr(st, "new_row", False):
            out.schemes.append([])
        if isinstance(st, ResonanceStep):  # a <step> per ↔, left to right; the brackets free
            res = by_res[i]
            for k, a in enumerate(res.arrows):
                out.arrows.append(CdxArrow(a.tail, a.head, "resonance", spec.arrow_head))
                out.schemes[-1].append(CdxStep([names.index(res.contributors[k])],
                                               [names.index(res.contributors[k + 1])], len(out.arrows) - 1))
            out.brackets += [CdxBracket(x, *res.bar_y, side, g.ink_bbox())
                             for x, side, g in zip(res.bar_x, ("left", "right"), res.group.children)]
            continue
        sl = by_n[i]
        out.arrows.append(CdxArrow(sl.tail, sl.head, sl.kind, sl.variant))
        sides = []
        for lines in (sl.above, sl.below):
            k0 = len(out.texts)
            if sl.staged:  # one Left caption per stage, as ChemDraw's "1. ..." / "2. ..."
                # (a wrapped stage's later lines: one each, at their hang, so the text lines up as drawn)
                out.texts += [CdxText([ln]) for ln in lines]
            elif lines:
                out.texts.append(CdxText(list(lines), "Center"))
            sides.append(list(range(k0, len(out.texts))))
        over = spec.over_names(i)  # drawn above the arrow: cited there, not as reactants (user decision 2026-10-28)
        src = [names.index(n) for n in st.sources if n in lay.species and n not in over]
        dst = [names.index(n) for n in st.drawn_products]
        if sl.kind == "equilibrium_reactants":  # Head3D on the left: ChemDraw reads the step right to left
            src, dst = dst, src
        out.schemes[-1].append(CdxStep(src, dst, len(out.arrows) - 1, *sides,
                                       above_species=[names.index(n) for n in over if n in lay.species]))
    out.texts += tag_texts(lay.numbers)
    out.texts += [CdxText(list(lines)) for lines in lay.row_labels.values()]  # row labels (C19): Left, as drawn
    out.curves = [CdxCurve(m.p0, m.c1, m.c2, m.p3, m.spec.type, m.spec.color, m.group.ink_bbox()) for m in lay.curved]
    return out


def cycles_records(lay: CyclesLayout, spec: Spec, svg_offset: Point = (0.0, 0.0)) -> CdxScheme:
    """The CdxScheme of a laid-out catalytic cycle or interacting cycles (cycles.single,
    cycles.build_cycles), in the frame of the SVG that to_svg wrote with `svg_offset`: per cycle
    (_cycle_into, its own <scheme>) arcs for its arrows (equilibrium ones too: ChemDraw's arc
    equilibrium arrow, arcs_eq_x*) and tails, captions for its labels, center text and tail texts;
    then the compound numbers."""
    species = lay.species
    names = list(species)
    out = species_records(list(species.values()), svg_offset)
    for cyc in lay.cycles.values():
        _cycle_into(out, names, cyc, spec)
    out.texts += tag_texts(lay.numbers)
    return out


def _cycle_into(out: CdxScheme, names: list[str], cyc: CycleLayout, spec: Spec) -> None:
    """Add one laid-out cycle's records to `out`, whose species are `names` in order: its '+'
    signs, an arc per arrow and tail, its labels and tail texts, its center text, and a <scheme>."""
    out.texts += [_plus_text(run) for run in cyc.pluses]
    steps = (cyc.cycle or spec.cycle).ordered_steps()
    out.schemes.append([])
    for st, arc in zip(steps, cyc.arcs):
        k0 = len(out.arcs)
        out.arcs.append(CdxArc(arc.center, arc.r, arc.a0, arc.a1, arc.kind, spec.arrow_head, arc.group.ink_bbox()))
        main = list(range(k0, len(out.arcs)))
        above = []
        if arc.n in cyc.labels:
            out.texts.append(CdxText.block(cyc.labels[arc.n]))
            above.append(len(out.texts) - 1)
        ins, outs = [], []
        for t in (t for t in cyc.tails if t.n == arc.n):
            o, b0, b1 = t.arc
            out.arcs.append(CdxArc(o, t.radius, b0, b1, "none" if t.side == "in" else "forward", spec.arrow_head,
                                   t.path.ink_bbox()))
            if t.species:
                (ins if t.side == "in" else outs).append(names.index(t.species))
            if t.line is not None:  # a species tail's "+ N2": the plus is among cyc.pluses
                out.texts.append(CdxText([t.line]))
                above.append(len(out.texts) - 1)
        src, dst = [names.index(n) for n in st.sources] + ins, [names.index(n) for n in st.targets] + outs
        if arc.kind == "equilibrium_reactants":  # Head3D at the start: ChemDraw reads the step backwards
            src, dst = dst, src
        out.schemes[-1].append(CdxStep(src, dst, None, above, arcs=main))
    for br in cyc.branches:  # straight arrows, a <step> each in the cycle's <scheme> (style-spec.md §15.5)
        for st in br.steps:
            out.arrows.append(CdxArrow(st.tail, st.head, st.kind, spec.arrow_head, st.group.children[0].ink_bbox()))
            sides = []
            for lines in (st.above, st.below):
                if lines:
                    out.texts.append(CdxText(list(lines), "Center"))
                sides.append([len(out.texts) - 1] if lines else [])
            src, dst = [names.index(n) for n in st.sources], [names.index(n) for n in st.targets]
            if st.kind == "equilibrium_reactants":
                src, dst = dst, src
            out.schemes[-1].append(CdxStep(src, dst, len(out.arrows) - 1, *sides))
    if cyc.center_text is not None:
        out.texts.append(CdxText([cyc.center_text]))


def _eta_behind(g) -> bool:
    """Is the η bond's Z below the fragment's bonds: all but a ring's below its metal (the line in front)."""
    return not (g.kind == "ring" and g.side == "below")


def haptic_arcs(mol, d, off: Point) -> list[CdxArc]:
    """A molecule's η³ arcs as headless arc arrows (haptic_x1.0's <arrow> with no head), `off` added."""
    from .haptic_draw import eta3_arc
    out = []
    for g in mol.haptic:
        if g.kind == "eta3":
            O, R, a0, a1, ink = eta3_arc(d, g)
            out.append(CdxArc(add(O, off), R, a0, a1, kind="none", ink=shift_box(ink, off)))
    return out


def ring_circle(d, ring: list[int]):
    from .haptic_draw import circle_geometry
    return circle_geometry(d, ring)


def z_order(mol, d) -> dict[int, int]:
    """Bond idx -> its rank in Z (style-spec.md §14.2): bond order, except that a bond drawn behind
    another where they cross (draw_mol.Drawer.crossings) comes before it, so ChemDraw, which cuts
    the lower-Z bond of a crossing (chair_x*), draws the same gap."""
    after: dict[int, set[int]] = {b.idx: set() for b in mol.bonds}  # rear -> fronts
    need = {b.idx: 0 for b in mol.bonds}
    for f, r in d.crossings():
        if f not in after[r]:
            after[r].add(f)
            need[f] += 1
    ready = sorted(i for i, n in need.items() if n == 0)
    out = []
    while ready:
        i = ready.pop(0)
        out.append(i)
        for f in sorted(after[i]):
            need[f] -= 1
            if need[f] == 0:
                ready.append(f)
                ready.sort()
    out += [i for i in sorted(need) if i not in out]  # cycles (can't happen with a strict order)
    return {i: k for k, i in enumerate(out)}
