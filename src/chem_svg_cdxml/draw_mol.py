"""ACS molecule renderer: Molecule -> scene Group (design.md §3.3, docs/style-spec.md).

Every rule cites its section of style-spec.md and the references it was measured on.
Unmeasured choices say so in their docstrings (style-spec.md §6 Open).

Frames: a bond runs from atom a to atom b. u is the distance along a->b, and v is
the offset along n = perp(u) (y-down frame). Lines are stored as (v, u0, u1).
"""

from __future__ import annotations

import itertools
import math
from dataclasses import dataclass, field, replace

from . import abbrev, richtext
from .charges import ChargePlacement
from .chem import METAL_SYMBOLS, Atom, Bond, Molecule
from .decorations import DECORATIONS, Decoration, wavy_ends
from .dots import SIDES, DotPlacement, DotSet
from .fontmetrics import FontFace, load_face
from .geometry import (Point, add, angle_deg, box_gap, boxes_overlap, dot, length, mul, perp, segment_box_dist, segments_cross,
                       sub, unit)
from .preset import Preset
from .scene import Circle, Group, Polygon, Polyline, TextRun
from .ts import dash_spans

COLLINEAR_DEG = 175.0  # a substituent this close to straight-through counts as collinear
STUB_FRACTION = 0.1  # a bond's drawn line shorter than this x its length is a stub (unmeasured; examples keep ≥ 0.19)
# §2.1: a bond this close to horizontal clips against the whole glyph outline, not the band.
# Unmeasured threshold: the references have 0° (whole outline) and 30° (band) only.
HORIZONTAL_CLIP_DEG = 15.0
# centered_label (metals_x*; the user, 2026-10-30 / 2026-11-25): two bonds 165-195° apart, at any orientation.
# The centered_label_probe re-save (2026-12-01): 160° apart is not centered, 170° and 190° are.
CENTER_PAIR_DEG = 165.0
SALT_BLOCK_COS = 0.5  # a bond within 60° of a label salt's direction runs through the salt text (add_salt)
# ion_spot: a hydrohalide's free X⁻ beside a protonated chain N (species.ion_pair; user, 2026-12-04)
ION_RADII = (1.0, 1.25, 1.5, 1.75, 2.0)  # counterion distances tried, in bond lengths (hand-placed, unmeasured)
ION_STEP = 15  # degrees between the directions tried
ION_BOX = (-0.35, -0.65, 1.25, 0.4)  # the X⁻ label and its sign (upper right) around its atom point, in bond lengths (x0, y0, x1, y1; y down)
ION_CLEAR = 0.15  # its least distance from a bond or another label's box, in bond lengths
LABEL_HALF = 0.4  # a label's half-size around its atom for the clearance, in bond lengths
# Sum of bond unit-vector x below which h_side calls a tie (numerical, not a style value): 0.01 is
# ~0.6° on one bond. A rotated RDKit layout leaves up to ~0.0045 on a vertical bond (C–Nu at rotate -120:
# 0.03 pt over 14.4, inbox 2026-12-05), which at 1e-3 right-justified a two-letter label (Nu) onto its
# last glyph; the smallest real lean in the gallery is 0.036 (m6_enamine_cycle).
H_SIDE_TIE = 0.01
# A lone atom with H drawn H-first: ChemDraw 26 re-justified our bondless OH2 to H2O (CDXML gate,
# m2_equilibrium_x1.0 re-save, 2026-10-28). Measured for O only; other elements keep the tie rule.
LONE_H_LEFT = {"O"}
# An NH with two bonds whose open side (opposite the bonds' sum) points within this of straight
# up or down takes its H above or below N (nh_x*: H above / below up to 15° off vertical, beside
# from 30°, all three presets; the cut between is unmeasured, halfway). Measured for neutral N
# with one H only; other atoms keep the left / right rule (style-spec.md §2).
H_VERTICAL_DEG = 22.5
H_VERTICAL = {"N"}
# flip_crowded_labels sets a terminal abbreviation the other way only on a bond this near vertical,
# where neither form runs along its own bond (a choice, unmeasured; inbox 2026-11-01)
ABBREV_FLIP_DEG = 15.0
# hash count step: 2 hashes at D/hash_spacing = 1.997 (m1_set_x0.8), 3 at 2.05 (m1_set_x1.0)
HASH_COUNT_SHIFT = 0.025


# --------------------------------------------------------------------------- labels (§2)


@dataclass
class Label:
    atom: int
    element: str
    num_h: int
    h_side: str  # "right" | "left"; also the justification (left = bonds point right); "center": centered_label; "top" | "bottom": vertical_h
    runs: list[TextRun]
    elem_origin: Point  # glyph origin of the element symbol (x, baseline)
    size: float
    face: FontFace
    outline: list[list[Point]] = field(default_factory=list)  # element glyph contours, relative to the atom
    # ChemDraw's own (CDXML, bond clip) x of the label minus where its SVG draws it: T of Ts centered by
    # its kerned advance (+0.55 at x1.0), N3's subscript 3 centered as drawn (-0.70); elem_origin and
    # outline are at ChemDraw's own place, the runs where it draws them (layout_abbreviation, §3.5)
    internal_dx: float = 0.0
    salt: str | None = None  # Atom.salt, drawn at the label's free end (add_salt); the CDXML label text ends "·HCl"

    def elem_ink_box(self):
        b = self.face.text_ink_bounds(self.element, self.size)
        x, base = self.elem_origin
        return (x + b[0], base - b[3], x + b[2], base - b[1])

    def shift(self, d: Point) -> None:
        """Move the whole label (runs, origin and outline) by d."""
        for run in self.runs:
            run.x, run.y = run.x + d[0], run.y + d[1]
        self.elem_origin = add(self.elem_origin, d)
        self.outline = [[add(p, d) for p in c] for c in self.outline]


def is_labeled(mol: Molecule, i: int) -> bool:
    """Heteroatoms and explicit H atoms get labels. Carbon is labeled when isolated or asked
    for (Atom.show_label: CH3 in stereo_x*). ChemDraw's ShowTerminalCarbonLabels is off, and
    charged carbons stay unlabeled with the charge on the bisector (resonance_x1.0). A carbon between two
    double bonds drawn in line (N=C=O, O=C=O, an allene's middle) is labeled too: unlabeled, its bonds read as
    one long double bond (user decision 2026-12-15; no reference)."""
    a = mol.atoms[i]
    return (a.element != "C" or a.show_label or a.abbrev is not None or mol.degree(i) == 0
            or cumulated_carbon(mol, i))


def cumulated_carbon(mol: Molecule, i: int) -> bool:
    """A carbon with exactly two bonds, both double, drawn within 10 deg of a straight line."""
    nb = mol.neighbors(i)
    if len(nb) != 2 or any(b.order != 2 or b.ts for _, b in nb):
        return False
    p = mol.atoms[i].p
    u, v = (sub(mol.atoms[j].p, p) for j, _ in nb)
    if length(u) < 1e-9 or length(v) < 1e-9:
        return False
    return dot(u, v) / (length(u) * length(v)) < math.cos(math.radians(170))


def salt_blocked(mol: Molecule, i: int, side: str | None = None) -> bool:
    """True when atom i's label has no free end for a salt (NH2·HCl): drawn centered between two bonds,
    with its H above / below, or with a bond leaving within 60° of the side the salt would run to
    (a tertiary amine N in a chain: R2N·HCl across a bond)."""
    side = side or ("center" if centered_label(mol, i) else h_side(mol, i))
    if side not in ("left", "right"):
        return True
    sign = 1.0 if side == "right" else -1.0
    return any(sign * unit(sub(mol.atoms[j].p, mol.atoms[i].p))[0] >= SALT_BLOCK_COS for j, _ in mol.neighbors(i))



def ion_spot(mol: Molecule, i: int, want: float, bl: float) -> Point | None:
    """Where a free counterion (X⁻) goes beside atom i: the first spot, by distance (ION_RADII) and
    then by angle from `want` (radians, y down), whose ion box (ION_BOX) keeps ION_CLEAR from every
    bond and every label's box (LABEL_HALF around a labeled atom); None when none is free."""
    a = mol.atoms[i]
    boxes = [(b.x - LABEL_HALF * bl, b.y - LABEL_HALF * bl, b.x + LABEL_HALF * bl, b.y + LABEL_HALF * bl)
             for b in mol.atoms if is_labeled(mol, b.idx)]
    segs = [(mol.atoms[b.a].p, mol.atoms[b.b].p) for b in mol.bonds]

    def free(x: float, y: float) -> bool:
        box = (x + ION_BOX[0] * bl, y + ION_BOX[1] * bl, x + ION_BOX[2] * bl, y + ION_BOX[3] * bl)
        return (all(segment_box_dist(p, q, box) >= ION_CLEAR * bl for p, q in segs)
                and all(box_gap(box, o) >= ION_CLEAR * bl for o in boxes))
    for r in ION_RADII:
        spots = sorted(range(0, 360, ION_STEP), key=lambda d: abs((math.radians(d) - want + math.pi) % (2 * math.pi)
                                                                   - math.pi))
        for d in spots:
            x, y = a.x + r * bl * math.cos(math.radians(d)), a.y + r * bl * math.sin(math.radians(d))
            if free(x, y):
                return x, y
    return None

def h_side(mol: Molecule, i: int) -> str:
    """H goes opposite the mean bond direction in x; right on a tie (§2, H₂N vs NH₂), but left on
    a lone O (H₂O, LONE_H_LEFT) and a free anion's composed label (TfO⁻; a neutral one reads
    forward, PPh₃); "top" or "bottom" for an NH whose two bonds leave it open
    upward or downward (vertical_h, nh_x*). A tie is
    within H_SIDE_TIE. A bare symbol of two or more letters (bare_symbol) with two or more bonds
    is never right-justified: ChemDraw keeps its first letter on the atom, Left, even with both
    bonds to the right (centered_label_probe re-save, 2026-12-01; a terminal -Cl is Right,
    clearance_x*). RDKit layouts leave ~1e-4 on vertical bonds (alanine's OH), which ChemDraw,
    holding coordinates to 0.01 pt, reads as vertical and draws OH (CDXML re-save, 2026-10-28).
    Drawer.flip_crowded_labels then swaps a shown CH₃ to the other side when this side runs into
    another label or bond: a deviation from ChemDraw's rule (a hand-placement choice, unmeasured)."""
    a = mol.atoms[i]
    if bare_symbol(a) and len(mol.neighbors(i)) >= 2:
        return "right"  # Ru with bonds at 0° and 90°: first letter on the atom, Left (centered_label_probe)
    if not mol.neighbors(i) and a.element in LONE_H_LEFT:
        return "left"  # H2O
    if not mol.neighbors(i) and a.abbrev is not None and label_info(a).kind == "composed" and a.charge:
        return "left"  # a free anion (TfO⁻, AcO⁻): right-justified (user rule, unmeasured; style-spec.md §3.5)
    vertical = vertical_h(mol, i)
    if vertical:
        return vertical
    sx = sum(unit(sub(mol.atoms[j].p, a.p))[0] for j, _ in mol.neighbors(i))
    return "left" if sx > H_SIDE_TIE else "right"


def vertical_h(mol: Molecule, i: int) -> str | None:
    """"top" / "bottom" when atom i is a neutral NH (H_VERTICAL, one H) with two bonds and its open
    side, opposite the sum of the bond directions, within H_VERTICAL_DEG of straight up / down
    (pyrrolidine with N at the top: H above, nh_x*); else None. A composed label with two bonds
    (ring NTs: Ts above / below N, abbrev_2_x*) follows the same rule (measured on N only)."""
    a = mol.atoms[i]
    nbs = mol.neighbors(i)
    if len(nbs) != 2 or a.charge:
        return None
    if a.abbrev is not None:  # a composed label with two bonds (ring NTs): its tail goes where an NH's H would
        info = label_info(a)
        if info.kind != "composed" or info.anchor("right") != a.element:
            return None
    elif a.element not in H_VERTICAL or a.num_h != 1:
        return None
    us = [unit(sub(mol.atoms[j].p, a.p)) for j, _ in nbs]
    ox, oy = -(us[0][0] + us[1][0]), -(us[0][1] + us[1][1])  # screen frame: y down
    if math.hypot(ox, oy) < 0.1:  # bonds (nearly) opposite: no open side
        return None
    off = math.degrees(math.atan2(abs(ox), abs(oy)))  # from vertical
    if off >= H_VERTICAL_DEG:
        return None
    return "top" if oy < 0 else "bottom"


def element_x(face: FontFace, element: str, size: float, side: str) -> float:
    """Glyph origin of the element symbol relative to the atom x (§2): the first letter is
    centered on the atom, or the last letter when the label is right-justified (bonds point
    right, H on the left): Cl -> C centered, but -Cl -> l centered (clearance_x*). "center"
    (centered_label: two bonds opposite each other, metals_x*): the whole symbol centered."""
    if side == "center":
        return -face.advance(element, size) / 2
    if side == "left":
        return -face.advance(element[:-1], size) - face.advance(element[-1], size) / 2
    return -face.advance(element[0], size) / 2


def element_outline(face: FontFace, element: str, size: float, x0: float, baseline: float) -> list[list[Point]]:
    """Glyph contours of the element symbol, y down, with its origin at (x0, baseline)."""
    out, x = [], x0
    for ch in element:
        out += [[(x + px, baseline - py) for px, py in c] for c in face.outline(ch, size)]
        x += face.advance(ch, size)
    return out


def bare_symbol(a: Atom) -> bool:
    """A label that is an element symbol of two or more letters and nothing else (Ru, Si, Cl):
    no H, not an abbreviation."""
    return len(a.element) >= 2 and a.abbrev is None and not a.num_h


def centered_label(mol: Molecule, i: int) -> bool:
    """ChemDraw centers a bare symbol of two or more letters (bare_symbol) on its atom when it has
    three or more bonds, whatever their directions (Ru at 90/210/330°, 0/120/240°, a skewed
    SiMe4 at 60/120/210/330°; abbrev_2_x1.0's Si at 30/120/180/270°), or two bonds opposite each
    other, 165-195° apart (CENTER_PAIR_DEG): Pd in a cross, Si in SiMe4 (metals_x*: advance
    center on the atom within 0.004 pt), a horizontal P–Pd–P (the user, 2026-10-30), at any
    orientation (the user, 2026-11-25). Measured on the centered_label_probe re-save (2026-12-01:
    20 Ru and Si stars, all as this rule). Otherwise the first letter is centered (§2): a terminal
    Cl below its bond, Ru with bonds at 90° and 210°, or 100° and 260°. A metal's η bonds count."""
    a = mol.atoms[i]
    if not bare_symbol(a):
        return False
    # a metal's η bonds count as bonds, toward their ligand's atoms (haptic_x1.0: Fe and Co centered;
    # gate phase 14, 2026-12-14: ChemDraw centered Fe and the η² / η³ Pd with two legs)
    eta = [g.atoms for g in mol.haptic if g.metal == i]
    if len(mol.neighbors(i)) + len(eta) >= 3:
        return True
    dirs = [unit(sub(mol.atoms[j].p, a.p)) for j, _ in mol.neighbors(i)]
    for atoms in eta:  # toward the bound atoms' centroid
        c = (sum(mol.atoms[k].x for k in atoms) / len(atoms), sum(mol.atoms[k].y for k in atoms) / len(atoms))
        dirs.append(unit(sub(c, a.p)))
    opposite = math.cos(math.radians(CENTER_PAIR_DEG))
    return any(dot(u, v) <= opposite for u, v in itertools.combinations(dirs, 2))


def layout_label(mol: Molecule, i: int, preset: Preset, face: FontFace, side: str | None = None) -> Label:
    """Text runs for one atom label (§2). The anchor letter of the element (element_x) is
    centered on the atom; baseline = atom y + 0.3585 x size; H count as a subscript (0.75 x
    size, dropped 0.23 x size). Left-hand forms are set right to left. Runs split at size changes."""
    atom = mol.atoms[i]
    r = preset.ratios
    size = preset.text.label_size
    sub_size = r.subscript_scale * size
    base = atom.y + r.label_baseline_per_size * size
    sub_base = base + r.subscript_drop_per_size * size
    side = side or ("center" if centered_label(mol, i) else h_side(mol, i))
    src = f"atom:{atom.id}"
    if atom.salt is not None and salt_blocked(mol, i, side):  # species.with_salt moves such a salt beside the structure
        raise ValueError(f"species {mol.name}: salt: atom {atom.id}'s label has no free end for '·{atom.salt}'")
    if atom.abbrev is not None:
        return add_salt(layout_abbreviation(mol, i, preset, face, side, base), atom, preset)
    ex = atom.x + element_x(face, atom.element, size, side)
    pieces = [(atom.element, size, base)]  # (text, size, baseline), in reading order
    if side in ("top", "bottom"):  # vertical_h: N, then H on the line above / below, same origin x (nh_x*)
        pitch = preset.lengths.label_h_line_pitch
        hb = base - pitch if side == "top" else base + pitch
        runs = [TextRun(ex, base, size, atom.element, face, source=src), TextRun(ex, hb, size, "H", face, source=src)]
        outline = element_outline(face, atom.element, size, ex - atom.x, base - atom.y)
        return Label(i, atom.element, atom.num_h, side, runs, (ex, base), size, face, outline)
    if atom.num_h:
        hs = [("H", size, base)] + ([(str(atom.num_h), sub_size, sub_base)] if atom.num_h > 1 else [])
        pieces = pieces + hs if side == "right" else hs + pieces
    # glyph origins: right-hand pieces follow the element; left-hand ones precede it
    xs, x = [], ex
    k = next(n for n, p in enumerate(pieces) if p[0] == atom.element)
    for text, sz, _ in pieces[k:]:
        xs.append(x)
        x += face.advance(text, sz)
    x = ex
    left = []
    for text, sz, _ in reversed(pieces[:k]):
        x -= face.advance(text, sz)
        left.append(x)
    xs = list(reversed(left)) + xs
    runs: list[TextRun] = []
    for (text, sz, b), x0 in zip(pieces, xs):
        prev = runs[-1] if runs else None
        if (prev and prev.size == sz and prev.y == b and abs(prev.x + prev.advance() - x0) < 1e-9
                and face.kerning(prev.text[-1], text[0], sz) == 0):
            prev.text += text  # same size, contiguous, unkerned: one run, as ChemDraw writes it
        else:
            runs.append(TextRun(x0, b, sz, text, face, source=src))
    outline = element_outline(face, atom.element, size, ex - atom.x, base - atom.y)
    return add_salt(Label(i, atom.element, atom.num_h, side, runs, (ex, base), size, face, outline), atom, preset)


def add_salt(lab: Label, atom: Atom, preset: Preset) -> Label:
    """Atom.salt in the label, on the end away from the bonds (style-spec.md §3.7, unmeasured):
    "·HCl" after the text read left to right (NH2·HCl, NMe2·TFA), "HCl·" before right-justified
    text (HCl·H2N). Set as richtext on the label baseline with no space, full size like the label
    (a leading 2 of 2HCl too). The element stays on the atom; the outline (bond clip) is the
    element's alone, so the bonds don't change."""
    if atom.salt is None:
        return lab
    size = preset.text.label_size
    base = atom.y + preset.ratios.label_baseline_per_size * size
    src = f"atom:{atom.id}"
    if lab.h_side == "right":
        last = max(lab.runs, key=lambda r: r.x + r.advance())
        line = richtext.layout_line("·" + atom.salt, last.x + last.advance(), base, size, preset, source=src)
        lab.runs = lab.runs + line.runs
    else:
        first = min(lab.runs, key=lambda r: r.x)
        line = richtext.layout_line(atom.salt + "·", 0.0, base, size, preset, source=src)
        line.shift(first.x - line.advance)
        lab.runs = line.runs + lab.runs
    lab.salt = atom.salt
    return lab


def anchor_symbol(text: str, element: str, side: str = "right") -> str:
    """Text-level anchor (measure_refs reads ChemDraw's glyphs with it): the element symbol when
    the text starts with it (OMe: O, CO2Me: C), else the first character (Ph, Bn). A
    right-justified label (side "left": MeO, MeO2C, TMS) is read from its end instead.
    Drawing uses abbrev.anchor (token-level, LabelInfo.anchor)."""
    if side == "left":
        return element if text.endswith(element) else text[-1:]
    return element if text.startswith(element) else text[:1]


def label_info(atom: Atom) -> abbrev.LabelInfo:
    """The atom's abbreviation label info: set by chem.condense, else the registry's by key."""
    return atom.abbrev_info or abbrev.info(atom.abbrev, element=atom.element)


def layout_abbreviation(mol: Molecule, i: int, preset: Preset, face: FontFace, side: str, base: float) -> Label:
    """Abbreviation label on the label baseline (style-spec.md §3.5; abbrev_x*, abbrev_2_x*,
    ligands_x*, metals_x*: about 75 labels, both forms, three presets). Bonds leaving to the left
    or vertically: the key text (OMe, CO2Me) left-justified, first glyph centered on the atom.
    Bonds leaving to the right (side "left"): the reversed text (abbrev.reverse: MeO, MeO2C, TMS)
    right-justified, last glyph centered on the atom, as element_x does for –Cl. The bond clips
    against the anchor glyphs (abbrev.anchor, at the centered end) by the §2.1 model.
    - A count subscript at the centered end (N₃, P(o-tol)₃ right-justified) is drawn as if it
      were full size: the text ends where the full-size digit centered on the atom would end
      (+0.70 at x1.0); ChemDraw's own place (clip, CDXML) has it centered. A letter subscript (Lₙ)
      is centered as drawn.
    - A first glyph kerned with the next (T|s in Ts) is drawn with its plain advance centered;
      ChemDraw's own place centers its kerned advance (0.55 right at x1.0): the clip and the
      CDXML use that (Label.internal_dx).
    - side "top" / "bottom" (vertical_h, a composed label with two bonds: ring NTs): the element
      on the atom, the tail on the line above / below at the element's origin x, pitch
      label_tail_above_pitch / label_h_line_pitch (abbrev_2_x*)."""
    atom = mol.atoms[i]
    info = label_info(atom)
    size = preset.text.label_size
    src = f"atom:{atom.id}"
    if side in ("top", "bottom"):
        ex = atom.x + element_x(face, atom.element, size, "right")
        pitch = preset.lengths.label_tail_above_pitch if side == "top" else preset.lengths.label_h_line_pitch
        head = richtext.layout_line(atom.element, ex, base, size, preset, source=src)
        tail = richtext.layout_line(info.text[len(atom.element):], ex, base - pitch if side == "top" else base + pitch,
                                    size, preset, source=src)
        outline = element_outline(face, atom.element, size, ex - atom.x, base - atom.y)
        return Label(i, atom.element, 0, side, head.runs + tail.runs, (ex, base), size, face, outline)
    parts = richtext.parse(info.markup(side))
    anchor = info.anchor(side)
    end = parts[-1] if side == "left" else parts[0]
    sz, dy = richtext.run_metrics(end, size, preset)
    aface = richtext.face_for(end.style)
    ex = atom.x + element_x(aface, anchor, sz, side)  # anchor glyph origin
    line = richtext.layout_line(parts, ex, base, size, preset, source=src)
    if side == "left":  # the text ends where the anchor does
        line.shift(ex + aface.advance(anchor, sz) - (line.x0 + line.advance))
    internal_dx = 0.0
    if end.script == "sub" and anchor.isdigit():  # a count at the centered end: drawn as if full size (N3)
        half = (aface.advance(anchor, size) - aface.advance(anchor, sz)) / 2
        line.shift(half if side == "left" else -half)
        internal_dx = -half if side == "left" else half
    elif side != "left" and len(end.text) > len(anchor):  # ChemDraw centers the anchor's kerned advance (Ts)
        internal_dx = -aface.kerning(anchor[-1], end.text[len(anchor)], sz) / 2
    ix = ex + (internal_dx if not (end.script == "sub" and anchor.isdigit()) else 0.0)
    outline = element_outline(aface, anchor, sz, ix - atom.x, base + dy - atom.y)
    return Label(i, anchor, 0, side, line.runs, (ix, base), sz, aface, outline, internal_dx)


# --------------------------------------------------------------------------- clearance (§2.1)


def band_extent(contours: list[list[Point]], direction: Point, band: float) -> float:
    """Furthest reach along `direction` (unit) of the outline parts within ±band of the axis
    through the origin. Edges are clipped to the band, so long straight sides count."""
    dx, dy = direction
    best = 0.0
    for c in contours:
        for p, q in zip(c, c[1:] + c[:1]):
            u0, v0 = p[0] * dx + p[1] * dy, p[0] * dy - p[1] * dx
            u1, v1 = q[0] * dx + q[1] * dy, q[0] * dy - q[1] * dx
            lo, hi, dv = 0.0, 1.0, v1 - v0
            if abs(dv) < 1e-12:
                if abs(v0) > band:
                    continue
            else:
                ta, tb = (band - v0) / dv, (-band - v0) / dv
                lo, hi = max(lo, min(ta, tb)), min(hi, max(ta, tb))
            if lo <= hi:
                best = max(best, u0 + lo * (u1 - u0), u0 + hi * (u1 - u0))
    return best


def clip_distance_band(contours: list[list[Point]], direction: Point, band: float, margin: float,
                       per_margin: float, offset: Point = (0.0, 0.0)) -> float:
    """§2.1: a bond stops per_margin x margin beyond the furthest point, along the bond, of the
    element outline lying within ±band of the bond axis; a horizontal bond (HORIZONTAL_CLIP_DEG)
    counts the whole outline (T, A, –F: abbrev_x*, clearance_x*). The outline is shifted by
    `offset` (fitted). `direction` is the unit vector out of the label toward the bonded atom."""
    if abs(direction[1]) < math.sin(math.radians(HORIZONTAL_CLIP_DEG)) - 1e-9:  # a bond at exactly 15° (a tetrahedral
        band = math.inf  # slot) is not horizontal, whatever its last bit (coord_geom_x1.0's Ni hash)
    shifted = [[(x + offset[0], y + offset[1]) for x, y in c] for c in contours]
    return band_extent(shifted, direction, band) + per_margin * margin


HULL_GAP_MIN = 0.5  # pt: clip_distance's hull rule moves a bond end only this much or more (a choice)


def clip_distance(label: Label, direction: Point, preset: Preset) -> float:
    """Where a bond leaving `label` along `direction` must stop, from the atom center. A bond whose band
    clip ends inside the element symbol's convex hull, in the gap between two letters (Pd's under P's bowl,
    left of the d, at 315°) of a metal's label, stops where its axis leaves the hull instead, plus the same clearance: ChemDraw
    draws it into the gap (haptic_x1.0's legs); ours doesn't (the user, 2026-12-12)."""
    L, r = preset.lengths, preset.ratios
    off = (L.label_outline_offset_x, L.label_outline_offset_y)
    d = clip_distance_band(label.outline, direction, r.label_band_per_size * preset.text.label_size, L.margin_width,
                           r.label_clearance_per_margin, off)
    if len(label.element) < 2 or not label.outline or label.element not in METAL_SYMBOLS:
        return d  # ChemDraw's own gaps elsewhere are exact geometry (clearance_x*: Cl, Br)
    from .geometry import convex_hull, point_in_polygon
    hull = convex_hull([(x + off[0], y + off[1]) for c in label.outline for x, y in c])
    clear = r.label_clearance_per_margin * L.margin_width
    if len(hull) < 3 or not point_in_polygon(mul(direction, d - clear), hull):
        return d
    exit_ = band_extent([hull], direction, 1e-9) + clear  # the hull's furthest point on the axis
    return exit_ if exit_ - d > HULL_GAP_MIN else d  # a real gap, not a glyph's rounding (Pd's straight down)


# --------------------------------------------------------------------------- bond geometry (§1)


@dataclass
class Frame:
    o: Point
    u: Point
    n: Point
    L: float

    def at(self, u: float, v: float) -> Point:
        return add(self.o, add(mul(self.u, u), mul(self.n, v)))


@dataclass
class BondGeometry:
    bond: int
    frame: Frame
    lines: list[tuple[float, float, float]] = field(default_factory=list)  # (v, u0, u1)
    main: tuple[float, float] | None = None  # (u0, u1) of the axis line, joinable at unlabeled atoms
    placement: str = ""  # double bonds: ring | centered | offset
    polygon: list[Point] | None = None  # wedge
    hashes: list[tuple[float, float]] = field(default_factory=list)  # (u center, half length)
    cuts: list[Cut] = field(default_factory=list)  # bonds drawn in front of this one (§14.2)
    # transition states (§19): a partial single bond's dashes on the axis (in place of main), a partial
    # double's dashed second line (v, dashes; in place of its entry in lines), a hydrogen bond (u0, u1)
    dashes: list[tuple[float, float]] = field(default_factory=list)
    dashed_lines: list[tuple[float, list[tuple[float, float]]]] = field(default_factory=list)
    hbond: tuple[float, float] | None = None

    def hbond_line(self) -> tuple[Point, Point]:
        """The hydrogen bond's stroke, from its u0 end to its u1 end on the bond axis."""
        return self.frame.at(self.hbond[0], 0), self.frame.at(self.hbond[1], 0)


Line2 = tuple[Point, Point]  # a line: point, direction


@dataclass
class Cut:
    """A front bond's clearance strip across a rear bond (style-spec.md §14.2, chair_x*): the rear
    bond's lines stop on the strip's two edges, each parallel to the front bond's outline on its
    side and crossing_clearance beyond the front's half-extent there."""
    front: int  # bond index
    edges: tuple[Line2, Line2]


@dataclass
class Piece:
    """One drawn piece of a line (v, u0, u1) that cuts split: stroke from u0 to u1; an end on a
    cut also has its two corners (u at v + w/2, u at v - w/2), the oblique end of the line."""
    u0: float
    u1: float
    cap0: tuple[float, float] | None = None
    cap1: tuple[float, float] | None = None


def _hit(fr: Frame, v: float, edge: Line2) -> float | None:
    """u where the line v = const of frame fr meets `edge` (None when parallel)."""
    p, d = edge
    den = fr.u[0] * d[1] - fr.u[1] * d[0]
    if abs(den) < 1e-12:
        return None
    w = sub(p, fr.at(0.0, v))
    return (w[0] * d[1] - w[1] * d[0]) / den


def cut_pieces(fr: Frame, v: float, u0: float, u1: float, cuts: list[Cut], width: float) -> list[Piece]:
    """The line (v, u0, u1) of a bond with frame fr, split where cuts cross it. A piece ends on
    a cut at its inner corner (the stroke's butt end) with both corners in its cap."""
    spans = []
    for c in cuts:
        ts = [_hit(fr, v, e) for e in c.edges]
        if None in ts:
            continue
        (lo, e_lo), (hi, e_hi) = sorted(zip(ts, c.edges), key=lambda te: te[0])
        if hi > u0 and lo < u1:
            spans.append((lo, hi, e_lo, e_hi))
    if not spans:
        return [Piece(u0, u1)]
    h = width / 2
    out, start, cap0 = [], u0, None
    for lo, hi, e_lo, e_hi in sorted(spans, key=lambda s: s[0]):
        if lo > start:
            corners = (_hit(fr, v + h, e_lo), _hit(fr, v - h, e_lo))
            out.append(Piece(start if cap0 is None else max(cap0), min(corners), cap0, corners))
        if hi > start:
            start, cap0 = hi, (_hit(fr, v + h, e_hi), _hit(fr, v - h, e_hi))
    if start < u1:
        out.append(Piece(max(cap0), u1, cap0, None))
    return out


def piece_outline(fr: Frame, v: float, pc: Piece, h: float) -> list[Point]:
    """The outline of a line piece of half width h, with its oblique ends at cuts."""
    a = pc.cap0 or (pc.u0, pc.u0)
    b = pc.cap1 or (pc.u1, pc.u1)
    return [fr.at(a[0], v + h), fr.at(b[0], v + h), fr.at(b[1], v - h), fr.at(a[1], v - h)]


def cap_polygons(fr: Frame, v: float, pc: Piece, h: float) -> list[list[Point]]:
    """The oblique end(s) of a stroked piece (Drawer.cut_polygons)."""
    out = []
    for cap, butt, sign in ((pc.cap0, pc.u0, 1), (pc.cap1, pc.u1, -1)):
        if cap is None or abs(cap[0] - cap[1]) < 1e-3:
            continue
        back = butt + sign * min(h, max(pc.u1 - pc.u0, 0.0))
        out.append([fr.at(back, v + h), fr.at(cap[0], v + h), fr.at(cap[1], v - h), fr.at(back, v - h)])
    return out


def _clip_half_plane(poly: list[Point], p: Point, n: Point) -> list[Point]:
    """Sutherland-Hodgman: the part of polygon `poly` where dot(x - p, n) >= 0."""
    out = []
    for a, b in zip(poly, poly[1:] + poly[:1]):
        da, db = dot(sub(a, p), n), dot(sub(b, p), n)
        if da >= 0:
            out.append(a)
        if (da >= 0) != (db >= 0):
            out.append(add(a, mul(sub(b, a), da / (da - db))))
    return out


# --------------------------------------------------------------------------- Drawer


@dataclass
class Drawing:
    """A drawn species (Drawer.drawing), in molecule coordinates until a layout moves `group`:
    species-<name> holds, in order, the bonds, labels, charges and dot groups that have ink, then
    each decoration's group (decorations.DECORATIONS). `bonds` and `charges` are the ink of the
    CDXML fragment's box; `color_joins` are the atoms where lines of two colours meet
    (Drawer.main_segments)."""
    group: Group
    bonds: Group
    charges: Group
    decorations: list[Decoration]
    color_joins: list[tuple]

    def fragment_ink_bbox(self):
        """The ink box of the bonds and charges: the CDXML fragment's drawn ink (labels and dots
        add boxes of their own; decorations are written apart)."""
        return Group("ink", [g for g in (self.bonds, self.charges) if g.children]).ink_bbox()

    def decoration(self, kind: str) -> Decoration | None:
        return next((d for d in self.decorations if d.cdxml_kind == kind), None)

    @property
    def salt_line(self) -> richtext.Line | None:
        """Molecule.salt as placed (decorations.place_salt)."""
        dec = self.decoration("salt")
        return dec.data if dec else None

    @property
    def marks(self):
        """A transition state's or bracketed ion's decorations.BracketMarks."""
        dec = self.decoration("brackets")
        return dec.data if dec else None


class Drawer(ChargePlacement, DotPlacement):
    """A molecule's drawing: its labels (made on construction), bond geometry and assembly
    (drawing); charge placement (charges.ChargePlacement) and lone pairs, radicals and Lewis bond
    electrons (dots.DotPlacement) are its mixins. It keeps no results of a drawing: Drawing does."""

    def __init__(self, mol: Molecule, preset: Preset, face: FontFace | None = None,
                 show_lone_pairs: set[int] | None = None,
                 tails: dict[int, dict[str, Point]] | None = None):
        self.mol, self.preset = mol, preset
        self.face = face or load_face("Regular")
        self.labels = {i: layout_label(mol, i, preset, self.face)
                       for i in range(len(mol.atoms)) if is_labeled(mol, i)}
        if mol.lewis is None:
            self.flip_crowded_labels()
            self.center_terminal_labels()
        else:  # Lewis structure: every atom labeled, every lone pair drawn
            show_lone_pairs = range(len(mol.atoms))
        self.show_lone_pairs = set(show_lone_pairs or ())  # atom indices whose lone pairs are drawn
        # atom index -> {"pair" | "radical": direction toward its arrow's target}: that set faces it
        self.tails = tails or {}
        self._dots: dict[int, list[DotSet]] | None = None
        self._bond_dots: list[DotSet] | None = None
        self._persp: dict[int, list[Point]] | None = None  # perspective ring bonds' outlines (haptic_draw)

    def label_hits(self, i: int, label: Label) -> bool:
        """Does atom i's label overlap another atom's label, or a bond not on atom i (its
        atom-to-atom segment, half a line width wide)?"""
        hw = self.preset.lengths.line_width / 2
        boxes = [b for b in (r.bbox() for r in label.runs) if b]
        others = [b for j, lab in self.labels.items() if j != i for b in (r.bbox() for r in lab.runs) if b]
        if any(boxes_overlap(a, b) for a in boxes for b in others):
            return True
        return any(segment_box_dist(self.mol.atoms[b.a].p, self.mol.atoms[b.b].p, box) < hw
                   for b in self.mol.bonds if i not in (b.a, b.b) for box in boxes)

    def flip_crowded_labels(self) -> None:
        """A shown terminal carbon label (CH₃), or a terminal abbreviation on a bond within
        ABBREV_FLIP_DEG of vertical (PMe₃ above a Pd beside a phenyl), whose h_side form runs into
        another label or a bond is set the other way (H₃C, Me₃P) when that side is clear;
        otherwise it stays, and geometry_checks reports the overlap. Unmeasured: ChemDraw keeps
        h_side's rule."""
        for i, lab in list(self.labels.items()):
            a = self.mol.atoms[i]
            if self.mol.degree(i) != 1 or lab.h_side not in ("left", "right"):
                continue
            if a.abbrev is not None:
                (j, _), = self.mol.neighbors(i)
                d = unit(sub(self.mol.atoms[j].p, a.p))
                if abs(d[0]) > math.sin(math.radians(ABBREV_FLIP_DEG)):
                    continue
            elif a.element != "C" or not a.show_label or not a.num_h:
                continue
            if self.label_hits(i, lab):
                alt = layout_label(self.mol, i, self.preset, self.face, "left" if lab.h_side == "right" else "right")
                if not self.label_hits(i, alt):
                    self.labels[i] = alt

    def center_terminal_labels(self) -> None:
        """A label on a degree-1 atom at the end of an offset double bond sits centered
        between the two lines: moved bond_spacing/2 toward the second line (double_bonds_2,
        acetaldehyde O, 1.30 pt at both orientations). The bond lines don't move. Not at an atom with a
        hydrogen bond: ChemDraw centers m1_hbond_x1.0's acceptor O between its C=O lines too (1.30 toward the
        ring), but ours stays on its atom (user decision 2026-12-03: it looks better; ChemDraw re-lays it)."""
        for b in self.mol.bonds:
            if b.order != 2 or b.ring or b.stereo:
                continue
            ends = [i for i in (b.a, b.b) if i in self.labels and self.mol.degree(i) == 1]
            if not ends:
                continue
            fr = self.frame(b)
            kind, side = self.double_placement(b, fr)
            if kind == "offset":
                for i in ends:
                    self.labels[i].shift(mul(fr.n, side * self.preset.lengths.bond_spacing / 2))

    # ---------------------------------------------------------------- helpers

    def frame(self, b: Bond) -> Frame:
        pa, pb = self.mol.atoms[b.a].p, self.mol.atoms[b.b].p
        u = unit(sub(pb, pa))
        return Frame(pa, u, perp(u), length(sub(pb, pa)))

    def end_clip(self, b: Bond, i: int) -> float:
        """Distance from atom i to where bond b's lines stop (0 at unlabeled atoms)."""
        if i not in self.labels:
            return 0.0
        d = unit(sub(self.mol.atoms[b.other(i)].p, self.mol.atoms[i].p))
        return clip_distance(self.labels[i], d, self.preset)

    def stub_bonds(self) -> list[tuple[Bond, float, float]]:
        """(bond, shown, length) of each bond whose drawn line between its two ends' clips is
        shorter than STUB_FRACTION of its length (label_checks.check_labels)."""
        out = []
        for b in self.mol.bonds:
            length = math.dist(self.mol.atoms[b.a].p, self.mol.atoms[b.b].p)
            shown = length - self.end_clip(b, b.a) - self.end_clip(b, b.b)
            if length > 0 and shown < STUB_FRACTION * length:
                out.append((b, shown, length))
        return out

    def bonds_through_own_h(self) -> list[tuple[Bond, int]]:
        """(bond, atom) of each bond that leaves a labeled atom through its own H count (an en NH₂
        whose N–C bond starts at the "H₂", inbox 2026-12-16): the atom-to-atom segment meets the
        box of the label's H part, beside the element symbol (label_checks.check_labels). Only
        left / right labels of plain atoms with H; a vertical H (nh_x*) sits off the bonds."""
        out = []
        tol = self.preset.lengths.line_width / 2
        for i, lab in self.labels.items():
            a = self.mol.atoms[i]
            if a.abbrev is not None or not lab.num_h or lab.h_side not in ("left", "right"):
                continue
            ex0, _, ex1, _ = lab.elem_ink_box()
            hboxes = []  # each run's ink beyond the element symbol: the H, then its subscript
            for r in lab.runs:
                bb = r.bbox()
                if bb:
                    hb = (max(bb[0], ex1 + tol), bb[1], bb[2], bb[3]) if lab.h_side == "right" else (bb[0], bb[1], min(bb[2], ex0 - tol), bb[3])
                    if hb[2] > hb[0]:
                        hboxes.append(hb)
            for j, b in self.mol.neighbors(i):
                if any(segment_box_dist(a.p, self.mol.atoms[j].p, hb) == 0.0 for hb in hboxes):  # enters it, not grazing
                    out.append((b, i))
        return out

    def substituents(self, b: Bond, i: int, fr: Frame, plain_only: bool = False) -> list[tuple[int, float]]:
        """(side, angle φ) of atom i's other bonds: side is the sign of v in fr; φ is the angle
        between the bond (from i toward the other end) and the substituent. `plain_only`
        skips wedge and hash bonds (they draw nothing at the atom center)."""
        pi = self.mol.atoms[i].p
        into = unit(sub(self.mol.atoms[b.other(i)].p, pi))
        out = []
        for j, nb in self.mol.neighbors(i):
            if j == b.other(i) or (plain_only and nb.stereo):
                continue
            w = unit(sub(self.mol.atoms[j].p, pi))
            phi = angle_deg(into, w)
            side = 0 if phi >= COLLINEAR_DEG or phi < 1e-6 else (1 if dot(w, fr.n) > 0 else -1)
            out.append((side, phi))
        return out

    def nearest_on_side(self, b: Bond, i: int, fr: Frame, side: int, plain_only: bool = False) -> float | None:
        phis = [phi for s, phi in self.substituents(b, i, fr, plain_only) if s == side]
        return min(phis) if phis else None

    def is_open(self, b: Bond, i: int, fr: Frame) -> bool:
        """Terminal, or with only collinear substituents."""
        return all(s == 0 for s, _ in self.substituents(b, i, fr))

    def ring_doubles(self, ring: list[int]) -> int:
        members = set(ring)
        return sum(1 for b in self.mol.bonds if b.order == 2 and b.a in members and b.b in members)

    def ring_side(self, b: Bond, fr: Frame) -> int:
        """Side of the ring the second line goes in. A bond shared by two rings uses the ring
        with more double bonds, then the larger ring (indene: the benzene ring), then the
        v < 0 side (naphthalene) (double_bonds_2)."""
        mid = fr.at(fr.L / 2, 0)

        def side(ring):
            c = (sum(self.mol.atoms[i].x for i in ring) / len(ring), sum(self.mol.atoms[i].y for i in ring) / len(ring))
            return 1 if dot(sub(c, mid), fr.n) > 0 else -1
        rings = [r for r in self.mol.rings if b.a in r and b.b in r]
        best = max(rings, key=lambda r: (self.ring_doubles(r), len(r), -side(r)))
        return side(best)

    def double_placement(self, b: Bond, fr: Frame, auto: bool = False) -> tuple[str, int]:
        """§1.1. In a ring: second line inside. Acyclic: centered when the terminal (or
        collinear) end faces a degree-3 atom or a label, or both ends are open; otherwise
        offset toward the substituents. `auto`: ChemDraw's own placement, the measured rule
        without our overrides (an η² C=C's side), for double_position."""
        if b.ring:
            return "ring", self.ring_side(b, fr)
        if self.mol.haptic and not auto:
            from .haptic_draw import eta2_side
            side = eta2_side(self, b, fr)
            if side is not None:  # an η² C=C: the second line away from the metal (haptic_x1.0)
                return "offset", side
        open_a, open_b = self.is_open(b, b.a, fr), self.is_open(b, b.b, fr)
        if open_a and open_b:
            return "centered", 0
        if open_a or open_b:
            facing = b.b if open_a else b.a
            n_sub = sum(1 for s, _ in self.substituents(b, facing, fr) if s != 0)
            if n_sub >= 2 or facing in self.labels:
                return "centered", 0
        count = sum(s for i in (b.a, b.b) for s, _ in self.substituents(b, i, fr))
        if count:
            return "offset", 1 if count > 0 else -1
        # tie (E-alkenes): the v < 0 side of a->b, at every rotation (double_bonds_2, four
        # orientations; double_bonds_x1.0). It follows the bond's drawn direction, not the screen.
        return "offset", -1

    def double_position(self, b: Bond) -> str | None:
        """The CDXML DoublePosition of a double bond whose drawn second line is not where ChemDraw
        places one by itself (double_placement with auto): Center, or Left / Right of B -> E (a -> b) in
        y-up terms: Left is side +1, below on the page for a left of b (phase 22 re-save 2, 2026-12-17:
        Zeise's "Left" drew the second line below). None when
        ChemDraw's placement is ours, as in every reference (inbox 2026-12-16, Zeise's salt; the user,
        2026-12-17: every double bond that differs, not only η² ones)."""
        if b.order != 2 or b.ts == "partial" or b.delocalized:
            return None
        fr = self.frame(b)
        drawn = self.double_placement(b, fr)
        if drawn == self.double_placement(b, fr, auto=True):
            return None
        kind, side = drawn
        return "Center" if kind == "centered" else ("Left" if side > 0 else "Right")

    def inner_inset(self, phi: float) -> float:
        """Inset of an offset line at an end with a substituent at angle φ on its side: the
        line stops on the angle bisector: ring_inner_inset at 120°, scaled by cot(φ/2)
        (measured at 108° too: 1.88 in indene's five-membered ring, double_bonds_2)."""
        return self.preset.lengths.ring_inner_inset * (1 / math.tan(math.radians(phi / 2))) / (1 / math.tan(math.radians(60)))

    # ---------------------------------------------------------------- per bond

    def bond_geometry(self, b: Bond) -> BondGeometry:
        L, r = self.preset.lengths, self.preset.ratios
        fr = self.frame(b)
        da, db = self.end_clip(b, b.a), self.end_clip(b, b.b)
        u0, u1 = da, fr.L - db
        g = BondGeometry(b.idx, fr)
        s = L.bond_spacing
        if b.persp:  # a perspective ring's bond (haptic_x1.0): a mitered strip, bold and wedged at the front
            if self._persp is None:
                from .haptic_draw import ring_polygons
                self._persp = ring_polygons(self)
            g.polygon = self._persp[b.idx]
            if b.order == 2:  # a Kekulé double in a marked ring (atrop_x1.0): its second line inside the ring,
                # a bold edge's at bond_spacing + (bold_width - line_width) / 2, trimmed in proportion (style-spec.md §24)
                side = self.ring_side(b, fr)
                off = s + ((L.bold_width - L.line_width) / 2 if b.persp == "bold" else 0.0)
                ends = []
                for i, d in ((b.a, da), (b.b, db)):
                    phi = self.nearest_on_side(b, i, fr, side)
                    ends.append(d if i in self.labels else (self.inner_inset(phi) * off / s if phi is not None else 0.0))
                g.placement = "ring"
                g.lines.append((side * off, ends[0], fr.L - ends[1]))
            return g
        if b.stereo == "wedge":
            g.polygon = self.wedge_polygon(b, fr, u0, u1)
            return g
        if b.stereo == "hash":
            g.hashes = self.hash_lines(u0 - self.hash_start_gap(b), u1 - self.hash_end_gap(b))
            return g
        if b.ts == "hbond":  # ChemDraw's hydrogen bond: one dotted stroke between the clipped ends (ts_x1.0)
            g.hbond = (u0, u1)
            return g
        if b.ts == "partial" and b.order == 1:  # dashed, dash first and last (ts_x1.0)
            g.dashes = dash_spans(u0, u1, self.preset.ts.dash_length)
            return g
        if b.order == 1:
            g.main = (u0 - self.behind_wedge(b, b.a), u1 + self.behind_wedge(b, b.b))
        elif b.order == 3:  # three lines at -s, 0, +s, all full length
            g.main = (u0, u1)
            g.lines = [(-s, u0, u1), (s, u0, u1)]
        elif b.order == 2:
            kind, side = self.double_placement(b, fr)
            if kind == "centered" and b.ts == "partial":
                # ChemDraw never centers an Order 1.5 bond: the solid line stays on the axis and the dashed one a
                # full spacing to the right of B -> E, untrimmed between unlabeled ends (style probe x1.0 / x0.8 /
                # x0.6 / presentation, 2026-12-03; one orientation measured, style-spec.md §19)
                kind, side = "partial_offset", 1
            g.placement = kind
            if kind == "centered":
                h = s / 2
                for sd in (1, -1):
                    ends = []
                    for i, d in ((b.a, da), (b.b, db)):
                        if i in self.labels:
                            ends.append(d)
                            continue
                        # runs on until it meets the neighbor bond's centerline on its side
                        phi = self.nearest_on_side(b, i, fr, sd)
                        ends.append(h / math.tan(math.radians(phi)) if phi is not None else 0.0)
                    g.lines.append((sd * h, ends[0], fr.L - ends[1]))
            else:
                g.main = (u0, u1)
                ends = []
                for i, d in ((b.a, da), (b.b, db)):
                    if i in self.labels:
                        ends.append(d)
                        continue
                    phi = self.nearest_on_side(b, i, fr, side)
                    ends.append(self.inner_inset(phi) if phi is not None else 0.0)
                g.lines.append((side * s, ends[0], fr.L - ends[1]))
        else:
            raise ValueError(f"bond order {b.order} not supported")
        if b.ts == "partial":  # a partial double (Order 1.5): the second line dashed (ts_x1.0, the style probe)
            v, l0, l1 = min(g.lines, key=lambda ln: ln[0])
            g.lines.remove((v, l0, l1))
            g.dashed_lines.append((v, dash_spans(l0, l1, self.preset.ts.dash_length)))
        return g

    def wedge_polygon(self, b: Bond, fr: Frame, u0: float, u1: float) -> list[Point]:
        """§1.2 wedge: sides run linearly from half-width line_width/2 at the stereocenter
        to wedge_wide_end/2 at the clipped end or the wide atom (measured, all presets).
        - Narrow end at an unlabeled stereocenter: cut along the bisector with the neighbor
          bond on each side (wedges and hashes ignored), meeting at the atom center
          (alanine: cut toward CH3, not toward the hashed NH2).
        - Wide end at a labeled or degree-1 atom: flat (stereo_x*).
        - Wide end at an unlabeled atom with other bonds: wedge_wide_end()."""
        L = self.preset.lengths
        h0, h1 = L.line_width / 2, L.wedge_wide_end / 2
        k = (h1 - h0) / (u1 - u0)
        sides = []
        for sd in (1, -1):
            phi = self.nearest_on_side(b, b.a, fr, sd, plain_only=True) if b.a not in self.labels else None
            t = None
            if phi is not None:
                c, s = math.cos(math.radians(phi / 2)), math.sin(math.radians(phi / 2))
                if s - k * c > 1e-9:
                    t = h0 / (s - k * c)  # bisector ray meets the side line
            u = u0 + (t * c if t is not None else 0.0)
            sides.append(fr.at(u, sd * (h0 + k * (u - u0))))
        wide = self.wedge_wide_end(b, fr, u0, h0, k) if b.b not in self.labels else None
        if wide is None:
            wide = [fr.at(u1, h1), fr.at(u1, -h1)]
        pts = [sides[0], *wide, sides[1]]
        return ([fr.at(u0, 0)] if b.a not in self.labels else []) + pts

    def wedge_wide_end(self, b: Bond, fr: Frame, u0: float, h0: float, k: float) -> list[Point] | None:
        """Wide end at an unlabeled atom with other bonds (stereo_x*, within 0.01 pt). The
        sides run past the atom until they meet the nearer edge of the neighbor bond's
        stroke on their side; the end is then cut back to the atom center (a V notch). A side
        with no neighbor stops on the line through the other corner and the center. Only single
        bonds count: a double bond's lines start on the cut. A neighbor nearly straight on (a nitrile off a metal) gives no corner; with none, the end is flat."""
        lw, h1 = self.preset.lengths.line_width, self.preset.lengths.wedge_wide_end / 2
        # single bonds only: a double bond gives no corner (ChemDraw, user's da_scheme_CD 2026-12-18: the anhydride
        # C's wedge end is one straight cut across the ring C–O bond, the C=O left out)
        nbrs = [j for j, nb in self.mol.neighbors(b.b) if j != b.a and not nb.stereo and nb.order == 1]
        if not nbrs:
            return None
        pb = self.mol.atoms[b.b].p
        corners = {}
        for sd in (1, -1):
            best = None
            for j in nbrs:
                w = unit(sub(self.mol.atoms[j].p, pb))
                wl = (dot(w, fr.u), dot(w, fr.n))
                if (wl[1] > 0) != (sd > 0) or abs(wl[1]) < 1e-9:
                    continue
                for off in (lw / 2, -lw / 2):
                    q = (fr.L - wl[1] * off, wl[0] * off)  # point on the edge line, local frame
                    # side line (u, sd*(h0 + k(u - u0))) meets q + t*wl:
                    #   u - t*wl0 = q0,  sd*k*u - t*wl1 = q1 - sd*(h0 - k*u0)
                    a11, a12, a21, a22 = 1.0, -wl[0], sd * k, -wl[1]
                    det = a11 * a22 - a12 * a21
                    if abs(det) < 1e-12:
                        continue
                    r1, r2 = q[0], q[1] - sd * (h0 - k * u0)
                    u = (r1 * a22 - a12 * r2) / det
                    pt = (u, sd * (h0 + k * (u - u0)))
                    if u < fr.L - 2 * h1:  # a neighbor nearly straight on (C≡N off a metal): its edge
                        continue           # meets the side back near the narrow end (M5 r7 ferricyanide)
                    dist = math.dist(pt, (fr.L, 0.0))
                    if best is None or dist < best[0]:
                        best = (dist, pt)
            if best:
                corners[sd] = best[1]
        if not corners:
            return None
        for sd in (1, -1):
            if sd not in corners:  # continue the cut from the other corner through the center
                cu, cv = corners[-sd]
                du, dv = fr.L - cu, -cv
                # side line v = sd*(h0 + k(u-u0)) meets (cu, cv) + t*(du, dv)
                t = (sd * (h0 + k * (cu - u0)) - cv) / (dv - sd * k * du)
                corners[sd] = (cu + t * du, cv + t * dv)
        return [fr.at(*corners[1]), fr.at(fr.L, 0.0), fr.at(*corners[-1])]

    def behind_wedge(self, b: Bond, i: int) -> float:
        """How far plain bond b's line starts behind unlabeled atom i when it is the only plain
        bond there and a wedge's wide end sits on i: back to the wedge corner on its far edge,
        so it fills the notch (stereo_x1.0 butane: ChemDraw's bond polygon starts 1.51 pt behind
        the atom, at the wedge end). Where a chain passes through (rings), the miter fills it."""
        if i in self.labels:
            return 0.0
        nbs = self.mol.neighbors(i)
        if any(nb.idx != b.idx and not nb.stereo for _, nb in nbs):
            return 0.0
        pi = self.mol.atoms[i].p
        out = unit(sub(self.mol.atoms[b.other(i)].p, pi))
        back = 0.0
        for _, wb in nbs:
            if wb.stereo == "wedge" and wb.b == i:
                fr = self.frame(wb)
                poly = self.wedge_polygon(wb, fr, self.end_clip(wb, wb.a), fr.L)
                wide = [p for p in poly if math.dist(p, pi) < fr.L / 2]  # corners at i, not the narrow end
                back = max(back, *(-dot(sub(p, pi), out) for p in wide))
        return back

    def hash_start_gap(self, b: Bond) -> float:
        """How much nearer its narrow-end atom b.a a hashed bond's first hash starts than the
        unlabeled rule (u0 + hash_spacing): hash_spacing at a label, so the first hash starts
        at the label clip (coord_geom_x1.0, haptic_x1.0: 15 hashes narrow at a metal; count,
        first length and pitch within 0.001 pt); 0 at an unlabeled stereocenter (stereo_x*)."""
        return self.preset.lengths.hash_spacing if b.a in self.labels else 0.0

    def hash_end_gap(self, b: Bond) -> float:
        """How far short of its wide-end atom b.b a hashed bond's drawn end stops: hash_spacing
        at an unlabeled atom with other bonds, as at the narrow end (hash_end_x*: 39 bonds,
        2 to 4 other bonds, 0.7-1.6 x bond length, within 0.01 pt), so no hash sits on the
        atom's other bonds; 0 at a label (clipped instead) or a degree-1 atom (stereo_x*)."""
        i = b.b
        if i in self.labels or len(self.mol.neighbors(i)) < 2:
            return 0.0
        return self.preset.lengths.hash_spacing

    def hash_lines(self, u0: float, u1: float) -> list[tuple[float, float]]:
        """§1.2 hashed wedge. The outline's half-width runs linearly from line_width/2 at
        u0 + hash_spacing to wedge_wide_end/2 at u1 (measured, all presets). The first
        hash starts at u0 + hash_spacing and the last ends flush with u1. Count:
        floor(D / hash_spacing - HASH_COUNT_SHIFT) + 1 evenly spaced hashes, with
        D = u1 - lw - (u0 + hash_spacing) (27 of 27 hashes in m1_set_x*, stereo_x*, lengths
        0.5-2.2 x bond length). The data bracket the step from 2 to 3 hashes between
        D / hash_spacing = 1.997 and 2.05, so the cut sits mid-bracket rather than at 2.0.
        At an unlabeled atom with other bonds the caller passes u1 = L - hash_spacing
        (hash_end_gap); the same count rule and outline then hold (hash_end_x*). At a labeled
        narrow end it passes u0 = clip - hash_spacing (hash_start_gap), so the first hash
        starts at the clip; the same rules hold (coord_geom_x1.0, haptic_x1.0)."""
        L = self.preset.lengths
        lw, hs = L.hash_line_width, L.hash_spacing
        first, last = u0 + hs, u1 - lw
        span = last - first
        if span <= 0:
            nears = [max(u0, last)]
        else:
            n = math.floor(span / hs - HASH_COUNT_SHIFT) + 1
            nears = [first + span * k / (n - 1) for k in range(n)] if n > 1 else [last]
        hw0, hw1 = lw / 2, L.wedge_wide_end / 2

        def half(u):
            return hw1 if span <= 0 else hw0 + (hw1 - hw0) * (u - first) / (u1 - first)
        return [(near + lw / 2, half(near + lw)) for near in nears]

    # ---------------------------------------------------------------- crossings (§14.2)

    def in_front(self, b1: Bond, b2: Bond) -> bool:
        """Is b1 drawn whole where it crosses b2? The nearer bond (mean atom depth z: chairs)
        is; at equal depth a bond in mol.front, then the later bond (ChemDraw puts what is drawn
        later on top: chair_x*'s Z order)."""
        z1, z2 = (sum(self.mol.atoms[i].z for i in (b.a, b.b)) / 2 for b in (b1, b2))
        if abs(z1 - z2) > 1e-9:
            return z1 > z2
        f1, f2 = b1.idx in self.mol.front, b2.idx in self.mol.front
        return f1 if f1 != f2 else b1.idx > b2.idx

    def crossings(self) -> list[tuple[int, int]]:
        """(front, rear) bond indices of bonds that cross away from their atoms: their axes
        (atom to atom) intersect and they share no atom."""
        out = []
        for b1, b2 in itertools.combinations(self.mol.bonds, 2):
            if {b1.a, b1.b} & {b2.a, b2.b}:
                continue
            p = [self.mol.atoms[i].p for i in (b1.a, b1.b, b2.a, b2.b)]
            if segments_cross(*p):
                out.append((b1.idx, b2.idx) if self.in_front(b1, b2) else (b2.idx, b1.idx))
        return out

    def strip_edges(self, g: BondGeometry) -> tuple[Line2, Line2]:
        """The edges of front bond g's clearance strip (§14.2, chair_x*): on each side, the
        drawn half-extent plus crossing_clearance (= margin_width). Lines: the outermost line
        center on that side, at least line_width/2 (a single bond's edge; a centered double's
        outer line center, measured; an offset double's or triple's, unmeasured). Wedges and
        hashes: their outline, so the edge runs parallel to the wedge's side (measured for wedges)."""
        L = self.preset.lengths
        c = self.preset.ratios.crossing_clearance_per_margin * L.margin_width
        fr = g.frame
        b = self.mol.bonds[g.bond]
        edges = []
        for sd in (1, -1):
            if g.polygon or g.hashes:
                da, db = self.end_clip(b, b.a), self.end_clip(b, b.b)
                u0, u1 = da, fr.L - db
                if g.hashes:
                    u0 += L.hash_spacing - self.hash_start_gap(b)
                    u1 -= self.hash_end_gap(b)
                h0, h1 = L.line_width / 2, L.wedge_wide_end / 2
                p, q = fr.at(u0, sd * (h0 + c)), fr.at(u1, sd * (h1 + c))
                edges.append((p, sub(q, p)))
            else:
                vs = [0.0] * (g.main is not None) + [v for v, _, _ in g.lines]
                half = max([L.line_width / 2] + [sd * v for v in vs if sd * v > 0])
                edges.append((fr.at(0.0, sd * (half + c)), fr.u))
        return edges[0], edges[1]

    def apply_crossings(self, geoms: dict[int, BondGeometry]) -> None:
        """Cut each rear bond where a front bond crosses it (§14.2), and where it passes behind a
        nearer atom's label (label_cut): an atom nearer than the bond (depth z), or on a bond drawn in
        front of it at a crossing (a molfile's `front`)."""
        cross = self.crossings()
        for f, r in cross:
            if f in geoms and r in geoms:
                geoms[r].cuts.append(Cut(f, self.strip_edges(geoms[f])))
        behind = {(i, r) for f, r in cross for i in (self.mol.bonds[f].a, self.mol.bonds[f].b)}
        for i, label in self.labels.items():
            zi = self.mol.atoms[i].z
            for bi, g in geoms.items():
                bd = self.mol.bonds[bi]
                nearer = (self.mol.atoms[bd.a].z + self.mol.atoms[bd.b].z) / 2 < zi - 1e-9
                if i in (bd.a, bd.b) or not (nearer or (i, bi) in behind):
                    continue
                span = self.label_cut(label, self.mol.atoms[i].p, g)
                if span is not None:
                    fr = g.frame
                    g.cuts.append(Cut(-2, ((fr.at(span[0], 0.0), fr.n), (fr.at(span[1], 0.0), fr.n))))

    def label_cut(self, label: Label, at: Point, g: BondGeometry) -> tuple[float, float] | None:
        """(u0, u1) along bond g where a label (atom at `at`) in front of it hides it, or None: the
        §2.1 clip on both sides (bicyclic_x1.0's quinuclidine: ChemDraw draws the rear bond through
        the N; we stop it, user 2026-12-15). Of the element outline, the parts within the clip band
        of one of the bond's lines; the cut runs clearance beyond them each way."""
        L, r = self.preset.lengths, self.preset.ratios
        band = r.label_band_per_size * self.preset.text.label_size
        clear = r.label_clearance_per_margin * L.margin_width
        off = (L.label_outline_offset_x, L.label_outline_offset_y)
        fr = g.frame
        vs = ([0.0] if g.main is not None or g.polygon or g.hashes else []) + [v for v, _, _ in g.lines]
        us = []
        for c in label.outline:
            pts = [(dot(sub(add(add(at, off), p), fr.o), fr.u), dot(sub(add(add(at, off), p), fr.o), fr.n)) for p in c]
            for (u0, w0), (u1, w1) in zip(pts, pts[1:] + pts[:1]):
                for v in vs:
                    lo, hi, dw = 0.0, 1.0, w1 - w0
                    if abs(dw) < 1e-12:
                        if abs(w0 - v) > band:
                            continue
                    else:
                        ta, tb = (v + band - w0) / dw, (v - band - w0) / dw
                        lo, hi = max(lo, min(ta, tb)), min(hi, max(ta, tb))
                    if lo <= hi:
                        us += [u0 + lo * (u1 - u0), u0 + hi * (u1 - u0)]
        if not us or max(us) + clear < 0 or min(us) - clear > fr.L:
            return None
        return min(us) - clear, max(us) + clear

    def cut_polygon(self, g: BondGeometry) -> list[list[Point]]:
        """A rear wedge's polygon minus its cuts' strips (unmeasured: clipped on the strip edges
        like lines are)."""
        polys = [g.polygon]
        for c in g.cuts:
            (p0, d0), (p1, d1) = c.edges
            n0, n1 = perp(d0), perp(d1)
            if dot(sub(p1, p0), n0) > 0:  # outside = away from the other edge
                n0 = mul(n0, -1)
            if dot(sub(p0, p1), n1) > 0:
                n1 = mul(n1, -1)
            polys = [q for poly in polys for q in (_clip_half_plane(poly, p0, n0), _clip_half_plane(poly, p1, n1))
                     if len(q) >= 3]
        return polys

    def cut_hashes(self, g: BondGeometry) -> list[tuple[float, float]]:
        """A rear hashed bond's hashes outside its cuts' strips (unmeasured: a hash any part of
        which falls inside a strip is dropped)."""
        hw = self.preset.lengths.hash_line_width / 2
        keep = []
        for uc, hl in g.hashes:
            ends = [(uc + du, dv) for du in (-hw, hw) for dv in (-hl, hl)]
            inside = False
            for c in g.cuts:
                for du, dv in ends:
                    ts = sorted(t for t in (_hit(g.frame, dv, e) for e in c.edges) if t is not None)
                    if len(ts) == 2 and ts[0] < du < ts[1]:
                        inside = True
            if not inside:
                keep.append((uc, hl))
        return keep

    # ---------------------------------------------------------------- chains

    def main_segments(self, geoms: dict[int, BondGeometry]):
        """The main lines as segments (bond idx, Piece, starts at atom a, ends at atom b), split
        where cuts cross them (§14.2), and how their ends pair up at unlabeled atoms: at each
        atom, most-collinear first; an odd end stops at the atom center. Only a cut line's first
        and last pieces reach its atoms, so the joins stay at the atoms. Also the colour joins:
        (atom, end, end) where two lines of different colours meet at an atom."""
        lw = self.preset.lengths.line_width
        segs: list[tuple[int, Piece, bool, bool]] = []
        for bi in sorted(geoms):
            g = geoms[bi]
            # a dashed bond's dashes: the first and last join at their atoms like a line (ts_x1.0: the
            # H···C dash shares its miter with C=C), the rest stand alone
            for k, (d0, d1) in enumerate(g.dashes):
                segs.append((bi, Piece(d0, d1), k == 0, k == len(g.dashes) - 1))
            if g.main is None:
                continue
            pieces = cut_pieces(g.frame, 0.0, g.main[0], g.main[1], g.cuts, lw)
            for k, pc in enumerate(pieces):
                segs.append((bi, pc, k == 0 and pc.cap0 is None, k == len(pieces) - 1 and pc.cap1 is None))
        ends: dict[int, list[tuple[int, int]]] = {}  # atom -> [(segment, which end 0/1)]
        for si, (bi, _, at_a, at_b) in enumerate(segs):
            b = self.mol.bonds[bi]
            for which, i, joins in ((0, b.a, at_a), (1, b.b, at_b)):
                if joins and i not in self.labels:
                    ends.setdefault(i, []).append((si, which))
        partner: dict[tuple[int, int], tuple[int, int]] = {}
        joins = []
        ink = {e: self.mol.bonds[segs[e[0]][0]].color for lst in ends.values() for e in lst}
        for i, lst in ends.items():
            pi = self.mol.atoms[i].p
            dirs = {e: unit(sub(self.mol.atoms[self.mol.bonds[segs[e[0]][0]].other(i)].p, pi)) for e in lst}
            free = list(lst)
            while len(free) >= 2:  # a highlighted line joins only lines of its own colour
                same = [(x, y) for k, x in enumerate(free) for y in free[k + 1:] if ink[x] == ink[y]]
                if not same:
                    break
                e1, e2 = max(same, key=lambda xy: angle_deg(dirs[xy[0]], dirs[xy[1]]))
                partner[e1], partner[e2] = e2, e1
                free.remove(e1)
                free.remove(e2)
            if len(lst) == 2 and len(free) == 2:
                joins.append((i, *free))
        return segs, partner, joins

    def color_join_polygons(self, geoms: dict[int, BondGeometry], ms=None) -> list[Polygon]:
        """Where two lines of different colours meet at an atom (a highlighted bond beside a plain
        one), each ends at the atom, and its half of the miter join (between its outer corner, the
        miter tip and the atom) is a polygon in its colour, as ChemDraw splits a coloured join
        (highlight_x1.0)."""
        h = self.preset.lengths.line_width / 2
        segs, _, joins = ms or self.main_segments(geoms)
        out = []
        for i, e1, e2 in joins:
            v = self.mol.atoms[i].p
            bonds = [self.mol.bonds[segs[e[0]][0]] for e in (e1, e2)]
            d1, d2 = (unit(sub(self.mol.atoms[b.other(i)].p, v)) for b in bonds)
            inner = add(d1, d2)
            if length(inner) < 1e-9:  # collinear: the butt ends meet flush
                continue
            b = unit(inner)
            half = math.acos(max(-1.0, min(1.0, dot(d1, d2)))) / 2
            tip = sub(v, mul(b, h / math.sin(half)))
            for bond, d in zip(bonds, (d1, d2)):
                n = perp(d)
                if dot(n, b) > 0:
                    n = mul(n, -1)
                out.append(Polygon([v, add(v, mul(n, h)), tip], source=f"bond:{bond.id}", color=bond.color))
        return out

    @staticmethod
    def _loose(segs, partner, si) -> bool:
        """A cut piece that joins no other line: drawn as one polygon with its oblique ends."""
        pc = segs[si][1]
        return (pc.cap0 is not None or pc.cap1 is not None) and (si, 0) not in partner and (si, 1) not in partner

    def chains(self, geoms: dict[int, BondGeometry], ms=None) -> list[tuple[list[Point], bool, list[int]]]:
        """Join main lines into polylines through unlabeled atoms (miter joins; main_segments, or
        `ms` as it returned them). Loose cut pieces (loose_pieces) are left out."""
        segs, partner, _ = ms or self.main_segments(geoms)

        def pts(si, start_end):
            bi, pc, _, _ = segs[si]
            fr = geoms[bi].frame
            p0, p1 = fr.at(pc.u0, 0), fr.at(pc.u1, 0)
            return (p0, p1) if start_end == 0 else (p1, p0)

        seen, out = set(), []
        order = [si for si in range(len(segs)) if not self._loose(segs, partner, si)]
        starts = [(si, w) for si in order for w in (0, 1) if (si, w) not in partner]
        for si, w in starts + [(si, 0) for si in order]:
            if si in seen:
                continue
            cur, which = si, w
            p0, p1 = pts(cur, which)
            line, bonds, closed = [p0, p1], [segs[cur][0]], False
            seen.add(cur)
            while True:
                nxt = partner.get((cur, 1 - which))
                if nxt is None:
                    break
                if nxt[0] in seen:
                    closed = nxt[0] == si
                    break
                cur, which = nxt
                seen.add(cur)
                bonds.append(segs[cur][0])
                line.append(pts(cur, which)[1])
            if closed:
                line.pop()
            out.append((line, closed, list(dict.fromkeys(bonds))))
        return out

    def cut_polygons(self, geoms: dict[int, BondGeometry], ms=None) -> list[tuple[int, list[Point]]]:
        """(bond idx, polygon) for the cut lines' oblique ends (§14.2). A piece that stands
        alone (a double bond's second line, a main line piece joining nothing) is one polygon
        with both ends. A piece in a chain is stroked to its inner corner, and a cap polygon
        (overlapping the stroke by up to half a line width, so no seam shows) carries it on to
        the outer corner; none at a perpendicular cut."""
        h = self.preset.lengths.line_width / 2
        segs, partner, _ = ms or self.main_segments(geoms)
        out = []
        for si, (bi, pc, _, _) in enumerate(segs):
            fr = geoms[bi].frame
            if self._loose(segs, partner, si):
                out.append((bi, piece_outline(fr, 0.0, pc, h)))
            else:
                out += [(bi, cap) for cap in cap_polygons(fr, 0.0, pc, h)]
        for bi in sorted(geoms):
            g = geoms[bi]
            for v, u0, u1 in g.lines:
                for pc in cut_pieces(g.frame, v, u0, u1, g.cuts, 2 * h):
                    if pc.cap0 is not None or pc.cap1 is not None:
                        out.append((bi, piece_outline(g.frame, v, pc, h)))
        return out

    def bond_angles(self, i: int) -> list[float]:
        """atan2 angles (radians, y down) from atom i to each neighbor, in neighbor order."""
        a = self.mol.atoms[i]
        return [math.atan2(self.mol.atoms[j].y - a.y, self.mol.atoms[j].x - a.x) for j, _ in self.mol.neighbors(i)]

    def bond_lines(self, i: int) -> list[tuple[Point, Point, float]]:
        """(a, b, half width) of the lines drawn for atom i's bonds (none in a Lewis structure
        with dots for bonds)."""
        return [ln for _, b in self.mol.neighbors(i) for ln in self._bond_lines(b)]

    def _bond_lines(self, b: Bond) -> list[tuple[Point, Point, float]]:
        """(a, b, half width) of the lines drawn for bond b (bond_lines)."""
        if self.mol.lewis and not self.mol.lewis_lines:
            return []
        lw, out = self.preset.lengths.line_width, []
        g = self.bond_geometry(b)
        if g.main:
            out.append((g.frame.at(g.main[0], 0), g.frame.at(g.main[1], 0), lw / 2))
        out += [(g.frame.at(u0, v), g.frame.at(u1, v), lw / 2) for v, u0, u1 in g.lines]
        # dashed and dotted lines (transition states) count whole: nothing should sit in their gaps
        out += [(g.frame.at(s[0][0], v), g.frame.at(s[-1][1], v), lw / 2) for v, s in g.dashed_lines if s]
        if g.dashes:
            out.append((g.frame.at(g.dashes[0][0], 0), g.frame.at(g.dashes[-1][1], 0), lw / 2))
        if g.hbond is not None:
            out.append((*g.hbond_line(), self.preset.ts.hbond_width / 2))
        if g.polygon:
            pts = g.polygon + g.polygon[:1]
            out += [(p, q, 0.0) for p, q in zip(pts, pts[1:])]
        out += [(g.frame.at(uc, hl), g.frame.at(uc, -hl), self.preset.lengths.hash_line_width / 2)
                for uc, hl in g.hashes]
        return out

    def label_tail(self, i: int) -> list[Point]:
        """The direction of an abbreviation label's text beyond its anchor (TfO⁻: left, toward
        "Tf"), or of a label's salt (NH2·HCl: right), blocked for a charge corner and lone pairs as
        a bond is; [] for other atoms."""
        a = self.mol.atoms[i]
        lab = self.labels.get(i)
        if a.salt is not None and lab is not None:  # NH2·HCl: the salt's side, as a tail
            return [SIDES[lab.h_side]]
        if a.abbrev is None or lab is None or label_info(a).kind == "text":
            return []
        if lab.h_side in ("top", "bottom"):
            return [SIDES[lab.h_side]]
        text = "".join(r.text for r in richtext.parse(label_info(a).markup(lab.h_side)))
        if len(text) <= len(lab.element):
            return []
        return [SIDES["left"] if lab.h_side == "left" else SIDES["right"]]

    # ---------------------------------------------------------------- assemble

    def draw(self, name: str) -> Group:
        """The species' group (drawing)."""
        return self.drawing(name).group

    def drawing(self, name: str) -> Drawing:
        """Draw the species as group species-<name> (Drawing): bonds, labels, charges, dots, then
        the decorations (decorations.DECORATIONS), each placed round the ink before it."""
        lw = self.preset.lengths.line_width
        geoms = {} if self.mol.lewis and not self.mol.lewis_lines else {b.idx: self.bond_geometry(b) for b in self.mol.bonds}
        self.apply_crossings(geoms)
        haptic_ink = []
        if self.mol.haptic or self.mol.circles:  # η lines, arcs, ellipses, aromatic circles (style-spec.md §21)
            from .haptic_draw import parts
            haptic_ink = parts(self, geoms)
        bonds = Group(f"species-{name}-bonds")
        ink = [b.color for b in self.mol.bonds]  # spec highlight (None: black)
        atom_ink = [a.color for a in self.mol.atoms]
        ms = self.main_segments(geoms)
        for line, closed, bis in self.chains(geoms, ms):
            src = "bond:" + ",".join(self.mol.bonds[bi].id for bi in bis)
            bonds.children.append(Polyline(line, lw, closed=closed, source=src, color=ink[bis[0]]))
        if any(g.cuts for g in geoms.values()):
            bonds.children += [Polygon(poly, source=f"bond:{self.mol.bonds[bi].id}", color=ink[bi])
                               for bi, poly in self.cut_polygons(geoms, ms)]
        if ms[2]:
            bonds.children += self.color_join_polygons(geoms, ms)
        for bi, g in geoms.items():
            src = f"bond:{self.mol.bonds[bi].id}"
            for v, u0, u1 in g.lines:
                for pc in cut_pieces(g.frame, v, u0, u1, g.cuts, lw):
                    if pc.cap0 is None and pc.cap1 is None:
                        bonds.children.append(Polyline([g.frame.at(pc.u0, v), g.frame.at(pc.u1, v)], lw, source=src,
                                                       color=ink[bi]))
            for v, spans in g.dashed_lines:
                bonds.children += [Polyline([g.frame.at(d0, v), g.frame.at(d1, v)], lw, source=src, color=ink[bi])
                                   for d0, d1 in spans]
            if g.hbond is not None:  # from the H end, as ChemDraw strokes it (its dash pattern starts there)
                b = self.mol.bonds[bi]
                ends = list(g.hbond_line())
                if self.mol.atoms[b.b].element == "H" and self.mol.atoms[b.a].element != "H":
                    ends.reverse()
                t = self.preset.ts
                bonds.children.append(Polyline(ends, t.hbond_width, source=src, dash=t.hbond_dash, color=ink[bi]))
            if g.polygon:
                bonds.children += [Polygon(p, source=src, color=ink[bi])
                                   for p in (self.cut_polygon(g) if g.cuts else [g.polygon])]
            for uc, hl in (self.cut_hashes(g) if g.cuts else g.hashes):
                bonds.children.append(Polyline([g.frame.at(uc, hl), g.frame.at(uc, -hl)],
                                                self.preset.lengths.hash_line_width, source=src, color=ink[bi]))
        # copies, so moving the group (layout) leaves self.labels in molecule coordinates
        labels = Group(f"species-{name}-labels", [replace(r, color=atom_ink[i]) for i in sorted(self.labels)
                                                  for r in self.labels[i].runs])
        charges = Group(f"species-{name}-charges", [replace(p, color=atom_ink[i]) for i in range(len(self.mol.atoms))
                                                    if self.charge_sign(i) for p in self.charge_parts(i)])
        r = self.preset.lone_pair.dot_radius
        sets = [ds for i in sorted(self.dot_sets()) for ds in self.dot_sets()[i]]
        dots = [Group(f"species-{name}-{kind}", [Circle(p, r, source=f"atom:{self.mol.atoms[ds.atom].id}",
                                                        color=atom_ink[ds.atom])
                                                 for ds in sets if ds.kind == k for p in ds.dots])
                for k, kind in (("pair", "lone-pairs"), ("radical", "radicals"))]
        lewis = self.lewis_dot_sets()
        dots += [Group(f"species-{name}-{kind}", [Circle(p, r, source=src(ds), color=paint(ds))
                                                  for ds in lewis if ds.kind == k for p in ds.dots])
                 for k, kind, src, paint in (
                     ("shared", "bonding-pairs", lambda ds: f"bond:{self.mol.bonds[ds.bond].id}", lambda ds: ink[ds.bond]),
                     ("assigned", "bond-electrons", lambda ds: f"atom:{self.mol.atoms[ds.atom].id}",
                      lambda ds: atom_ink[ds.atom]))]
        bonds.children += haptic_ink
        if any(a.end == "wavy" for a in self.mol.atoms):  # wavy chain ends (polymer_x1.0, style-spec.md §17)
            bonds.children += wavy_ends(self.mol, self.preset)
        groups = [g for g in (bonds, labels, charges, *dots) if g.children]
        decorations = []
        for decorate in DECORATIONS:
            dec = decorate(self.mol, self.preset, self.face, name, lambda: Group("ink", groups).ink_bbox())
            if dec is not None:
                decorations.append(dec)
                if dec.group.children:
                    groups.append(dec.group)
        return Drawing(Group(f"species-{name}", groups), bonds, charges, decorations, ms[2])


def draw_molecule(mol: Molecule, preset: Preset, name: str | None = None, face: FontFace | None = None) -> Group:
    return Drawer(mol, preset, face).draw(name or mol.name)

