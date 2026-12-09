"""ACS molecule renderer: Molecule -> scene Group (design.md §3.3, references/style-spec.md).

Every rule cites its section of style-spec.md and the references it was measured on.
Unmeasured choices say so in their docstrings (style-spec.md §6 Open).

Frames: a bond runs from atom a to atom b. u is the distance along a->b, and v is
the offset along n = perp(u) (y-down frame). Lines are stored as (v, u0, u1).
"""

from __future__ import annotations

import itertools
import math
import re
from dataclasses import dataclass, field, replace

from . import abbrev, richtext
from .brackets import square_bracket
from .chem import ELECTRONEGATIVITY, Atom, Bond, Molecule, lewis_shape_domains
from .fontmetrics import FontFace, load_face
from .geometry import (Point, add, angle_deg, box_gap, boxes_overlap, dot, length, mul, perp, ray_box_exit, seg_point_dist, segment_box_dist,
                       segments_cross,
                       segment_distance, sub, unit)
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
    charged carbons stay unlabeled with the charge on the bisector (resonance_x1.0)."""
    a = mol.atoms[i]
    return a.element != "C" or a.show_label or a.abbrev is not None or mol.degree(i) == 0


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
    a lone O (H₂O, LONE_H_LEFT) and a free anion's composed label (TfO⁻); "top" or "bottom" for an NH whose two bonds leave it open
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
    if not mol.neighbors(i) and a.abbrev is not None and label_info(a).kind == "composed":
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
    Cl below its bond, Ru with bonds at 90° and 210°, or 100° and 260°."""
    a = mol.atoms[i]
    if not bare_symbol(a):
        return False
    if len(mol.neighbors(i)) >= 3:
        return True
    dirs = [unit(sub(mol.atoms[j].p, a.p)) for j, _ in mol.neighbors(i)]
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
    if abs(direction[1]) < math.sin(math.radians(HORIZONTAL_CLIP_DEG)):
        band = math.inf
    shifted = [[(x + offset[0], y + offset[1]) for x, y in c] for c in contours]
    return band_extent(shifted, direction, band) + per_margin * margin


def clip_distance(label: Label, direction: Point, preset: Preset) -> float:
    """Where a bond leaving `label` along `direction` must stop, from the atom center."""
    L, r = preset.lengths, preset.ratios
    return clip_distance_band(label.outline, direction, r.label_band_per_size * preset.text.label_size, L.margin_width,
                              r.label_clearance_per_margin, (L.label_outline_offset_x, L.label_outline_offset_y))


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


# --------------------------------------------------------------------------- dots (§4, M3)

SIDES = {"top": (0.0, -1.0), "right": (1.0, 0.0), "bottom": (0.0, 1.0), "left": (-1.0, 0.0)}
SIDE_BLOCK_DEG = 45.0  # a bond (or the H run) within this angle of a side's direction takes the side
CHARGE_CORNER_DEG = 60.0  # a bond within this angle of a corner's diagonal moves a labeled charge on: upper right, upper left, lower right, lower left
CHARGE_CORNER_MIN_DEG = 45.0  # ... unless every corner has one: then the first corner with none within this (m1_set_x*: N⁺ with bonds at 0° and 180° keeps the upper right), else the largest gap
CHARGE_DOT_CLEARANCE = 1.0  # unmeasured rule: a charge beside dots (or a circled / 2+ sign on an unlabeled atom) keeps its ink this far (pt) from the dots and bonds
CHARGE_INK_CLEARANCE = 0.5  # unmeasured rule (user review 2026-12-02): a plain sign on a ranked spot keeps its ink this far (pt) from other labels and other atoms' bonds; digits (+1) keep CHARGE_DOT_CLEARANCE
CHARGE_SUP_GAP = 0.5  # unmeasured rule (user review 2026-12-02, round 2): a digit charge's ink starts this far (pt) beyond the element symbol's ink, as a superscript
DELTA_GAP = 1.0  # unmeasured rule (user review 2026-12-02, m2_ts_e2 / m2_ts_sn2): a δ+ / δ− ink starts this far (pt) beyond its element symbol's ink, beside, over or below it (CHARGE_SUP_GAP read as touching)
CHARGE_SUP_STEP_PT = 0.25  # unmeasured: ... raised this much at a time while a bond or a label is in the way
CHARGE_SUP_EXTRA_PT = 4.0  # unmeasured: ... up to this much above the superscript height
CHARGE_SUP_CLEARANCE = 0.5  # unmeasured: ... its ink this far from the atom's own bonds and dots and from other ink
CHARGE_SUP_OWNER_MARGIN = 0.25  # unmeasured (inbox 2026-12-02, CrCl4's +4 level with a Cl): ... and this much nearer its own symbol's ink than any other label's
DELTA_CLEARANCE = 1.0  # unmeasured rule (user decision 2026-12-02, m2_ts_sn2 review): a δ+ / δ− keeps its ink this far (pt) from its atom's own bonds and dots, and takes each ranked spot as it is (no stepping out): a crowded spot passes to the next, over the symbol as ts_x1.0
CHARGE_DOT_STEP_DEG = 5.0  # unmeasured: directions tried around the atom, this far apart
CHARGE_DOT_STEP_PT = 0.5  # unmeasured: ... at the first position, then this much farther each round
CHARGE_DOT_EXTRA_PT = 2.0  # unmeasured: ... up to this much beyond it
ACS_BOND_LENGTH = 14.4  # acs1996's: _charge_room scales the clearance rule by the bond length past this
LEWIS_SPREAD_STEP = 0.05  # pt: Drawer._spread moves clashing sets of a Lewis center out this much at a time


@dataclass
class DotSet:
    """A lone pair (two dots) or a radical (one dot) on atom `atom`: `center` is the pair
    midpoint or the dot, `direction` points out from the atom, `side` names it (top / right /
    bottom / left; the nearest one on unlabeled atoms). Lewis structures add a bond's shared
    pairs ("shared": `atom` is the bond's a end, `bond` its index) and the electrons of a bond
    assigned to one atom ("assigned": `atom` owns them)."""
    atom: int
    kind: str  # "pair" | "radical" | "shared" | "assigned"
    center: Point
    direction: Point
    side: str
    dots: list[Point]
    bond: int | None = None


def _side_name(d: Point) -> str:
    return max(SIDES, key=lambda k: dot(SIDES[k], d))


class Drawer:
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
        self.salt_line: richtext.Line | None = None  # Molecule.salt as placed by the last draw() (place_salt)
        self.color_joins: list[tuple] = []  # set by main_segments
        # a transition state's or bracketed ion's brackets and mark as placed by the last draw() (place_brackets)
        self.ts_marks: BracketMarks | None = None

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

    def double_placement(self, b: Bond, fr: Frame) -> tuple[str, int]:
        """§1.1. In a ring: second line inside. Acyclic: centered when the terminal (or
        collinear) end faces a degree-3 atom or a label, or both ends are open; otherwise
        offset toward the substituents."""
        if b.ring:
            return "ring", self.ring_side(b, fr)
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
        if b.stereo == "wedge":
            g.polygon = self.wedge_polygon(b, fr, u0, u1)
            return g
        if b.stereo == "hash":
            g.hashes = self.hash_lines(u0, u1 - self.hash_end_gap(b))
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
        with no neighbor stops on the line through the other corner and the center."""
        lw = self.preset.lengths.line_width
        nbrs = [j for j, nb in self.mol.neighbors(b.b) if j != b.a and not nb.stereo]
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
        (hash_end_gap); the same count rule and outline then hold (hash_end_x*)."""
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
                    u0 += L.hash_spacing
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
        """Cut each rear bond where a front bond crosses it (§14.2)."""
        for f, r in self.crossings():
            if f in geoms and r in geoms:
                geoms[r].cuts.append(Cut(f, self.strip_edges(geoms[f])))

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
        and last pieces reach its atoms, so the joins stay at the atoms."""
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
        self.color_joins = []  # (atom, end, end): two lines of different colours meeting at an atom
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
                self.color_joins.append((i, *free))
        return segs, partner

    def color_join_polygons(self, geoms: dict[int, BondGeometry]) -> list[Polygon]:
        """Where two lines of different colours meet at an atom (a highlighted bond beside a plain
        one), each ends at the atom, and its half of the miter join (between its outer corner, the
        miter tip and the atom) is a polygon in its colour, as ChemDraw splits a coloured join
        (highlight_x1.0)."""
        h = self.preset.lengths.line_width / 2
        segs, _ = self.main_segments(geoms)
        out = []
        for i, e1, e2 in self.color_joins:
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

    def chains(self, geoms: dict[int, BondGeometry]) -> list[tuple[list[Point], bool, list[int]]]:
        """Join main lines into polylines through unlabeled atoms (miter joins; main_segments).
        Loose cut pieces (loose_pieces) are left out."""
        segs, partner = self.main_segments(geoms)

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

    def cut_polygons(self, geoms: dict[int, BondGeometry]) -> list[tuple[int, list[Point]]]:
        """(bond idx, polygon) for the cut lines' oblique ends (§14.2). A piece that stands
        alone (a double bond's second line, a main line piece joining nothing) is one polygon
        with both ends. A piece in a chain is stroked to its inner corner, and a cap polygon
        (overlapping the stroke by up to half a line width, so no seam shows) carries it on to
        the outer corner; none at a perpendicular cut."""
        h = self.preset.lengths.line_width / 2
        segs, partner = self.main_segments(geoms)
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

    # ---------------------------------------------------------------- charges (§2.2)

    def charge_sign(self, i: int) -> ChargeSign | None:
        """Atom i's drawn charge: its charge_label text (spec charge_labels), else its formal
        charge (2+ for [Fe+2]); None when it draws none. Only a plain ±1 sign is circled. Inside a
        bracket (Molecule.hide_atom_charges, style-spec.md §20) only a charge_label text is drawn."""
        a = self.mol.atoms[i]
        if self.mol.hide_atom_charges and a.charge_label is None and a.partial_charge is None:
            return None
        c = self.preset.charge
        size = c.digit_scale * self.preset.text.label_size
        if a.partial_charge is not None:  # δ+ / δ− (transition states, §19): text at the digits' size, placed as they are
            sign = 1 if a.partial_charge == "+" else -1
            return ChargeSign(sign, "", False, False, c, self.face, size, text="δ" + ("+" if sign > 0 else "−"))
        if a.charge_label is not None:
            sign, digits, first = parse_charge_text(a.charge_label)
            return ChargeSign(sign, digits, first, False, c, self.face, size)
        if not a.charge:
            return None
        digits = str(abs(a.charge)) if abs(a.charge) > 1 else ""
        return ChargeSign(1 if a.charge > 0 else -1, digits, True,
                          self.mol.circled_charges and not digits, c, self.face, size)

    def charge_center(self, i: int) -> Point:
        """Center of atom i's charge (§2.2). On a labeled atom outside a Lewis structure, a sign
        with digits (a charge_labels text such as +1, an oxidation state, 2+) takes the first
        clear place of the ranked superscript-like spots (_ranked_charge_spot: upper right, then
        upper left, then below); a plain or circled sign keeps the corner rules of
        _rule_charge_center unless its ink runs into a label (an H run beside the element,
        another atom's label) or another atom's bond, when it takes the ranked spots too (user
        review 2026-12-02: m2_rows' Mn⁺², m3_silver_sn1's oxonium ⊕)."""
        sign = self.charge_sign(i)
        if i not in self.labels or self.mol.lewis:
            return self._rule_charge_center(i)
        if sign.superscript:
            p = self._ranked_charge_spot(i, sign, need_own=False)
            if p is not None:
                return p
            return self._rule_charge_center(i)
        p = self._rule_charge_center(i)
        if self.charge_ink_gap(i, sign, p) < 0.0:
            # nearest its own atom if any spot allows it; else visual first (m3_silver_sn1's
            # oxonium ⊕: the H, the H run and two methyls leave the O no clear spot of its own,
            # and ChemDraw then binds the sign to a neighbor: the drawing stays, the charge moves)
            q = self._ranked_charge_spot(i, sign, need_own=True) or self._ranked_charge_spot(i, sign, need_own=False)
            if q is not None:
                return q
        return p

    def _label_charge_spots(self, i: int, sign: ChargeSign) -> list[tuple[Point, Point]]:
        """(outward direction, starting center) of a labeled atom's ranked charge spots: the
        upper right and upper left corners (the §2.2 corner offsets from the element ink box, the
        sign's extra extent beyond a plain ±1 added), then centered below the element, then the
        lower right and lower left corners (user rule 2026-12-02; placement defaults, unmeasured).
        A sign with digits starts as a superscript instead: snug right of the symbol at the
        superscript height, then over the symbol's right half, then over the symbol moved right
        off an upper bond (a digit charge, not δ±), then the same on the left."""
        c = self.preset.charge
        ex, ey = sign.extent((1.0, 0.0)), sign.extent((0.0, 1.0))
        x0, y0, x1, y1 = self.labels[i].elem_ink_box()
        if sign.superscript:
            # a superscript (user review 2026-12-02, round 2: +1 floated off toward the next
            # label): the ink CHARGE_SUP_GAP beyond the symbol's, the digits' baseline raised as
            # richtext raises a superscript (ratios.superscript_raise_per_size, measured), and
            # raised further while something is in the way
            gap = DELTA_GAP if sign.text else CHARGE_SUP_GAP
            segs, run = sign.layout((0.0, 0.0))
            ink = [x for a, b, hw in sign.clash_segments((0.0, 0.0)) for x in (a[0] - hw, b[0] + hw)]
            base = self.labels[i].elem_origin[1] - self.preset.ratios.superscript_raise_per_size * self.preset.text.label_size
            cy = base - (run[1] if run else 0.0)
            top = [y for a, b, hw in sign.clash_segments((0.0, 0.0)) for y in (a[1] + hw, b[1] + hw)]
            over = y0 - gap - max(top)  # ink bottom just above the symbol's ink
            right = [((0.0, -1.0), (x1 + gap - min(ink), cy)),  # superscript
                     ((0.0, -1.0), ((x0 + x1) / 2 - min(ink), over))]  # over the symbol's right half: a neighbor's label beside it
            left = [((0.0, -1.0), (x0 - gap - max(ink), cy)),  # mirrored
                    ((0.0, -1.0), ((x0 + x1) / 2 - max(ink), over))]
            up = right + left
            if not sign.text:
                # a crowded centre (bonds up and to both sides: chromate's Cr, CrCl4): over the
                # symbol, moved aside off the upper bond, where it stays nearer its own symbol
                # than the side labels; the right before the left side's spots (inbox 2026-12-02:
                # raised or diagonal it read as the O's, and on the left it sat level with a Cl)
                up = (right + [((1.0, 0.0), ((x0 + x1) / 2 - min(ink), over))]
                      + left + [((-1.0, 0.0), ((x0 + x1) / 2 - max(ink), over))])
            if sign.text:  # δ±: below too with its ink DELTA_GAP from the symbol's
                under = y1 + gap - min(a[1] - hw for a, b, hw in sign.clash_segments((0.0, 0.0)))
                mid = (x0 + x1) / 2 - (min(ink) + max(ink)) / 2
                return up + [((0.0, 1.0), (mid, under)),
                             ((1.0, 1.0), (x1 + gap - min(ink), under)),
                             ((-1.0, 1.0), (x0 - gap - max(ink), under))]
            return up + [((0.0, 1.0), ((x0 + x1) / 2, y1 - c.labeled_offset_y + ey)),
                         ((1.0, 1.0), (x1 + c.labeled_offset_x + ex, y1 - c.labeled_offset_y + ey)),
                         ((-1.0, 1.0), (x0 - c.labeled_offset_x - ex, y1 - c.labeled_offset_y + ey))]
        return [((1.0, -1.0), (x1 + c.labeled_offset_x + ex, y0 + c.labeled_offset_y - ey)),
                ((-1.0, -1.0), (x0 - c.labeled_offset_x - ex, y0 + c.labeled_offset_y - ey)),
                ((0.0, 1.0), ((x0 + x1) / 2, y1 - c.labeled_offset_y + ey)),
                ((1.0, 1.0), (x1 + c.labeled_offset_x + ex, y1 - c.labeled_offset_y + ey)),
                ((-1.0, 1.0), (x0 - c.labeled_offset_x - ex, y1 - c.labeled_offset_y + ey))]

    def _ranked_charge_spot(self, i: int, sign: ChargeSign, need_own: bool) -> Point | None:
        """The first of _label_charge_spots, each moved out along its direction in
        CHARGE_DOT_STEP_PT steps up to CHARGE_DOT_EXTRA_PT before the next is tried, where the
        sign's ink clears atom i's dots and bonds (charge_clearance) by CHARGE_DOT_CLEARANCE and
        every other label and bond (charge_ink_gap) by CHARGE_INK_CLEARANCE (a sign with
        digits: CHARGE_DOT_CLEARANCE, text needs the room); with need_own, only where the sign stays
        nearest atom i (a symbol ChemDraw binds, _nearest_atom; digits are free text there).
        None when no spot clears (unmeasured rule, user review 2026-12-02: a multi-character
        charge reads as a superscript, so the upper right comes first)."""
        room = self._charge_room()
        if sign.superscript:  # snug, a superscript: small steps, small clearances, nearest its own symbol
            clear = ink = CHARGE_SUP_CLEARANCE * room
            step, steps = CHARGE_SUP_STEP_PT * room, round(CHARGE_SUP_EXTRA_PT / CHARGE_SUP_STEP_PT)
            if sign.text:  # δ±: more room from its own bonds than a digit charge, each spot as it is
                clear, steps = DELTA_CLEARANCE * room, 0
        else:
            clear, ink = CHARGE_DOT_CLEARANCE * room, CHARGE_INK_CLEARANCE * room
            step, steps = CHARGE_DOT_STEP_PT, round(CHARGE_DOT_EXTRA_PT * room / CHARGE_DOT_STEP_PT)
        for d, p in self._label_charge_spots(i, sign):
            d = unit(d)
            for k in range(steps + 1):
                q = add(p, mul(d, k * step))
                if need_own and self._nearest_atom(q) != i:
                    continue
                segs = sign.clash_segments(q)
                if (self.charge_clearance(i, segs) >= clear - 1e-9
                        and self.charge_ink_gap(i, sign, q) >= ink - 1e-9
                        and (not sign.superscript or self.charge_label_owner(i, sign, q, CHARGE_SUP_OWNER_MARGIN) == i)):
                    return q
        return None

    def charge_label_owner(self, i: int, sign: ChargeSign, p: Point, margin: float = 0.0) -> int:
        """The atom whose label ink is nearest the ink of atom i's sign centered at p (atom i's
        element symbol; another atom's whole label): a digit charge must read as its own atom's
        (user review 2026-12-02, round 2: m6_atrp_cycle's +1 looked like the Br's). With a
        margin, atom i's symbol counts as that much farther (a tie is another atom's)."""
        segs = sign.clash_segments(p)

        def gap(box) -> float:
            return min(self.segment_box_gap(a, b, box) - hw for a, b, hw in segs)
        best = (gap(self.labels[i].elem_ink_box()) + margin, i)
        for j, lab in self.labels.items():
            if j != i:
                for run in lab.runs:
                    if run.bbox() is not None:
                        best = min(best, (gap(run.bbox()), j))
        return best[1]

    def charge_ink_gap(self, i: int, sign: ChargeSign, p: Point) -> float:
        """Least gap (pt) between atom i's sign centered at p and the ink it must not touch
        besides its own bonds and dots: every other atom's label, the parts of atom i's own label
        beyond its element symbol (an H run, a count, a tail), and the bonds of other atoms
        (negative: overlap)."""
        boxes = []
        for j, lab in self.labels.items():
            if j == i:
                ex0, _, ex1, _ = lab.elem_ink_box()
            for run in lab.runs:
                b = run.bbox()
                if b is None:
                    continue
                if j != i:
                    boxes.append(b)
                    continue
                if b[0] < ex0 - 0.5:
                    boxes.append((b[0], b[1], min(b[2], ex0 - 0.5), b[3]))
                if b[2] > ex1 + 0.5:
                    boxes.append((max(b[0], ex1 + 0.5), b[1], b[2], b[3]))
        lines = [ln for b in self.mol.bonds if i not in (b.a, b.b) for ln in self._bond_lines(b)]
        segs = sign.clash_segments(p)
        gaps = [self.segment_box_gap(s, e, box) - hw for s, e, hw in segs for box in boxes]
        gaps += [segment_distance(s, e, a, b) - w - hw for a, b, w in lines for s, e, hw in segs]
        return min(gaps, default=math.inf)

    @staticmethod
    def segment_box_gap(s: Point, e: Point, box) -> float:
        """Distance from segment se to a box, negative (the depth) when the segment's middle is
        inside it."""
        d = segment_box_dist(s, e, box)
        if d > 0.0:
            return d
        m = mul(add(s, e), 0.5)
        return -max(0.0, min(m[0] - box[0], box[2] - m[0], m[1] - box[1], box[3] - m[1]))

    def _rule_charge_center(self, i: int) -> Point:
        """Center of atom i's charge by the §2.2 corner rules: a free corner of a label; on an unlabeled atom,
        the largest gap's bisector at unlabeled_distance. A sign bigger than a plain ±1
        (ChargeSign.extent: circled, 2+) starts that much farther out. With dots or a bigger sign,
        a labeled atom then moves its sign out along the corner's diagonal (straight up above
        NH₃⁺, and only for dots) until it clears the dots and bonds (_charge_clear), and an
        unlabeled atom searches its largest gap."""
        a = self.mol.atoms[i]
        c = self.preset.charge
        sign = self.charge_sign(i)
        ex, ey = sign.extent((1.0, 0.0)), sign.extent((0.0, 1.0))
        if i in self.labels:
            lab = self.labels[i]
            if lab.num_h and lab.h_side == "right":  # NH₃⁺: centered above the element
                p = (a.x, a.y - c.above_label - ey)
                if not self.dot_sets().get(i):  # [OH-] with its pairs: one is forced onto the top
                    return p
                return self._charge_clear(i, sign, lambda k: [(p[0], p[1] - k * CHARGE_DOT_STEP_PT)])
            x0, y0, x1, y1 = lab.elem_ink_box()
            bonds = [unit(sub(self.mol.atoms[j].p, a.p)) for j, _ in self.mol.neighbors(i)] + self.label_tail(i)

            def spare(corner: Point) -> float:  # angle to the nearest bond or label tail
                return min((angle_deg(corner, b) for b in bonds), default=180.0)

            def own(p: Point) -> bool:  # nearer atom i than any other atom
                return self._nearest_atom(p) == i
            corners = [((1.0, -1.0), (x1 + c.labeled_offset_x + ex, y0 + c.labeled_offset_y - ey)),  # upper right
                       ((-1.0, -1.0), (x0 - c.labeled_offset_x - ex, y0 + c.labeled_offset_y - ey)),  # HO⁻ drawn O-H: upper left
                       ((1.0, 1.0), (x1 + c.labeled_offset_x + ex, y1 - c.labeled_offset_y + ey)),  # nitro N⁺: a lower corner
                       ((-1.0, 1.0), (x0 - c.labeled_offset_x - ex, y1 - c.labeled_offset_y + ey))]
            chosen = None

            def in_gap(d: Point | None = None) -> tuple[Point, Point]:
                # no usable corner (nitro N⁺): on the largest gap's bisector, the center as far from
                # the element ink box as at a corner, sign extent included (unmeasured rule,
                # style-spec.md §2.2; user review 2026-10-29: measured along the ray, the ring
                # nearly touched the N)
                ctr = ((x0 + x1) / 2, (y0 + y1) / 2)
                d = self._charge_gap_direction(i) if d is None else d
                want = math.hypot(abs(c.labeled_offset_x) + ex, abs(c.labeled_offset_y) + ey)

                def box_dist(q: Point) -> float:
                    return math.hypot(max(x0 - q[0], 0.0, q[0] - x1), max(y0 - q[1], 0.0, q[1] - y1))
                t = ray_box_exit(ctr, d, (x0, y0, x1, y1))
                while box_dist(add(ctr, mul(d, t))) < want - 1e-9:
                    t += 0.01
                return (d, add(ctr, mul(d, t)))
            def ink_gap(q: Point) -> float:  # the sign's ink at center q to the element ink box
                def box_dist(r: Point) -> float:
                    return math.hypot(max(x0 - r[0], 0.0, r[0] - x1), max(y0 - r[1], 0.0, r[1] - y1))
                return min(box_dist(add(s0, mul(sub(s1, s0), k / 10))) - hw
                           for s0, s1, hw in sign.clash_segments(q) for k in range(11))

            def off_lattice(d: Point) -> tuple[Point, Point]:
                # out along d until the sign's ink is as far from the element ink box as at the
                # upper right corner (a sign beside the label keeps the corner's room)
                ctr = ((x0 + x1) / 2, (y0 + y1) / 2)
                want = ink_gap(corners[0][1])
                t = ray_box_exit(ctr, d, (x0, y0, x1, y1))
                while ink_gap(add(ctr, mul(d, t))) < want - 1e-9:
                    t += 0.01
                return (d, add(ctr, mul(d, t)))
            if self.mol.lewis:
                # off the lattice (a VSEPR shape, or an outer atom's turned pairs): between two
                # neighboring domains, as a lattice corner sits between two sides (user review
                # 2026-12-01: the sign turns with the pairs, on the outside of the structure)
                chosen = next((g for g in (off_lattice(d) for d in self._lewis_charge_dirs(i)) if own(g[1])), None)
            # a Lewis lattice puts every bond 45° from each corner: the upper right, as the user
            # placed every sign in charges_lewis_x* (user review 2026-10-28: consistent placement)
            limits = (CHARGE_CORNER_MIN_DEG,) if self.mol.lewis else (CHARGE_CORNER_DEG, CHARGE_CORNER_MIN_DEG)
            for limit in limits:
                if chosen:
                    break
                chosen = next(((d, p) for d, p in corners if spare(unit(d)) >= limit - 1e-9 and own(p)), None)
            if chosen is None:
                chosen = in_gap()
            d, p = chosen
            if not (self.dot_sets().get(i) or sign.bigger or self._plain_sign_crowded(i, sign, p)):
                return p
            d = unit(d)
            if self._charge_room() > 1.0:  # a larger style: any free corner or the gap, as long as the sign stays this atom's
                if own(p) and self.charge_clearance(i, sign.clash_segments(p)) >= CHARGE_DOT_CLEARANCE * self._charge_room():
                    return p  # already clear: a sign moves only when it must
                starts = [(unit(d), p)] + [(unit(q), r) for q, r in corners if spare(unit(q)) >= CHARGE_CORNER_MIN_DEG - 1e-9]
                gd, gp = in_gap()
                starts.append((gd, gp))

                def anywhere(k: int) -> list[Point]:
                    pts = [add(r, mul(q, k * CHARGE_DOT_STEP_PT)) for q, r in starts]
                    return [r for r in pts if own(r)] or pts[:1]
                q = self._charge_clear(i, sign, anywhere)
            else:
                q = self._charge_clear(i, sign, lambda k: [add(p, mul(d, k * CHARGE_DOT_STEP_PT))])
            if self.mol.lewis and self.charge_clearance(i, sign.clash_segments(q)) < 0.0:
                # its ink still on a dot (ICl4⁻: the sign between the top pair and a bond 30° off it,
                # sliding along the pair as it moves out): the other bisectors too, in their order
                starts = [(unit(g), r) for g, r in (off_lattice(g) for g in self._lewis_charge_dirs(i)) if own(r)]
                if starts:
                    q = self._charge_clear(i, sign, lambda k: [add(r, mul(g, k * CHARGE_DOT_STEP_PT)) for g, r in starts])
            return q
        if self.dot_sets().get(i) or sign.bigger:
            gap, g = self._largest_gap(i)
            t0 = math.atan2(g[1], g[0])
            half = int(math.degrees(gap) / 2 // CHARGE_DOT_STEP_DEG)  # inside the gap: off a ring's interior
            dirs = [(math.cos(t), math.sin(t)) for t in (t0 + math.radians(m * CHARGE_DOT_STEP_DEG) for m in
                    sorted(range(-half, half + 1), key=lambda m: (abs(m), -m)))]  # nearest the bisector first
            return self._charge_clear(i, sign, lambda k: [
                add(a.p, mul(d, c.unlabeled_distance + sign.extent(d) + k * CHARGE_DOT_STEP_PT)) for d in dirs])
        d = self._largest_gap_direction(i)
        return (a.x + c.unlabeled_distance * d[0], a.y + c.unlabeled_distance * d[1])

    def _lewis_charge_dirs(self, i: int) -> list[Point]:
        """Lewis structures: the bisectors between angularly neighboring domains of atom i (its
        bonds and its drawn pairs and radical), when some domain is off the axes: first the one
        nearest the direction away from the bonds (the outside of the structure; none on a
        balanced center), then nearest straight up, then the right one (mirror images keep
        mirrored signs); [] on the lattice (the measured corners stay) or with under two domains."""
        a = self.mol.atoms[i]
        doms = [unit(sub(self.mol.atoms[j].p, a.p)) for j, _ in self.mol.neighbors(i)]
        doms += [unit(ds.direction) for ds in self.dot_sets().get(i, [])]
        if len(doms) < 2 or all(min(abs(d[0]), abs(d[1])) < 1e-6 for d in doms):
            return []
        angs = sorted(math.atan2(d[1], d[0]) for d in doms)
        out = []
        for k, t in enumerate(angs):
            g = (angs[(k + 1) % len(angs)] - t) % (2 * math.pi)
            if g > math.radians(1.0):
                out.append((math.cos(t + g / 2), math.sin(t + g / 2)))
        bonds = doms[:len(self.mol.neighbors(i))]
        sx, sy = -sum(b[0] for b in bonds), -sum(b[1] for b in bonds)
        away = (sx / math.hypot(sx, sy), sy / math.hypot(sx, sy)) if math.hypot(sx, sy) > 1e-6 else None
        return sorted(out, key=lambda d: (round(angle_deg(d, away)) if away else 0,
                                          round(angle_deg(d, (0.0, -1.0)), 6), -d[0]))

    def _nearest_atom(self, p: Point) -> int:
        """The atom whose position is nearest p. ChemDraw binds a sign to it on open and resets
        that atom's charge (cdxml_gate.py --phase 4b gate, 2026-10-28: nitromethane's corner ⊕
        sat 9.66 pt from the =O, 10.04 from the N, and became the O's); a reader pairs them the
        same way, so a sign keeps its own atom nearest."""
        return min(range(len(self.mol.atoms)), key=lambda j: math.dist(p, self.mol.atoms[j].p))

    def _charge_clear(self, i: int, sign: ChargeSign, candidates) -> Point:
        """Clearance search for atom i's charge (unmeasured rule, style-spec.md §2.2): the dots
        keep their places, and the sign takes the candidate center whose clash segments clear
        the atom's dots and drawn bonds the most. `candidates(k)` lists the centers at step k
        (each CHARGE_DOT_STEP_PT farther out), in preference order: a labeled atom's corner on
        its diagonal, or an unlabeled atom's directions inside the largest bond gap (every
        CHARGE_DOT_STEP_DEG, so never into a ring). The first step where some candidate clears
        by CHARGE_DOT_CLEARANCE wins, ties to the earlier candidate; if none does by
        CHARGE_DOT_EXTRA_PT, the best candidate at the farthest step. The label's own ink needs no
        check: a corner only moves away from it."""
        best = None
        clear = CHARGE_DOT_CLEARANCE * self._charge_room()
        for k in range(round(CHARGE_DOT_EXTRA_PT * self._charge_room() / CHARGE_DOT_STEP_PT) + 1):
            best = None
            for ctr in candidates(k):
                score = round(self.charge_clearance(i, sign.clash_segments(ctr)), 6)
                if best is None or score > best[0]:
                    best = (score, ctr)
            if best[0] >= clear:
                break
        return best[1]

    def _charge_room(self) -> float:
        """How far the clearance rule's distances grow: they were set at the ACS sizes (acs1996 and smaller keep
        them), and a larger style's signs and bonds need them in proportion (presentation_x1.0, unmeasured)."""
        return max(1.0, self.preset.lengths.bond_length / ACS_BOND_LENGTH)

    def _plain_sign_crowded(self, i: int, sign: ChargeSign, p: Point) -> bool:
        """A plain sign at p too near a bond's lines. Only a style larger than acs1996 tests it: the ACS presets'
        plain signs keep their measured corners."""
        return self._charge_room() > 1.0 and self.charge_clearance(i, sign.clash_segments(p)) < CHARGE_DOT_CLEARANCE * self._charge_room()

    def charge_clearance(self, i: int, segs: list[tuple[Point, Point, float]]) -> float:
        """Least gap (pt) between a sign's clash segments and atom i's drawn dots (a Lewis
        structure's bond electrons too) and the lines of its bonds as drawn (a double bond's
        second line, a wedge's edges, hashes)."""
        r = self.preset.lone_pair.dot_radius
        dots = [p for ds in self.dot_sets().get(i, []) for p in ds.dots]
        dots += [p for ds in self.lewis_dot_sets() if i in (self.mol.bonds[ds.bond].a, self.mol.bonds[ds.bond].b)
                 for p in ds.dots]
        return min([seg_point_dist(p, s, e) - r - hw for p in dots for s, e, hw in segs] +
                   [segment_distance(s, e, p, q) - w - hw for p, q, w in self.bond_lines(i) for s, e, hw in segs],
                   default=math.inf)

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
            out.append((g.frame.at(g.hbond[0], 0), g.frame.at(g.hbond[1], 0), self.preset.ts.hbond_width / 2))
        if g.polygon:
            pts = g.polygon + g.polygon[:1]
            out += [(p, q, 0.0) for p, q in zip(pts, pts[1:])]
        out += [(g.frame.at(uc, hl), g.frame.at(uc, -hl), self.preset.lengths.hash_line_width / 2)
                for uc, hl in g.hashes]
        return out

    def _largest_gap_direction(self, i: int) -> Point:
        """Unit vector along the bisector of the largest angular gap between atom i's bonds
        (+x for an atom without bonds)."""
        return self._largest_gap(i)[1]

    def _charge_gap_direction(self, i: int) -> Point:
        """A labeled atom's charge with no usable corner: the largest bond gap's bisector; of
        equal gaps (within 1°; nitro N: three of 120°), the one nearest the upper right, where the user put
        nitromethane's ⊕ in charges_lewis_x* (unmeasured rule, 2026-10-28)."""
        a = self.mol.atoms[i]
        angs = sorted(math.atan2(self.mol.atoms[j].y - a.y, self.mol.atoms[j].x - a.x) for j, _ in self.mol.neighbors(i))
        if len(angs) < 2:
            return self._largest_gap_direction(i)
        gaps = [((angs[(k + 1) % len(angs)] - angs[k]) % (2 * math.pi) or 2 * math.pi, angs[k]) for k in range(len(angs))]
        top = max(g for g, _ in gaps)
        dirs = [(math.cos(t + g / 2), math.sin(t + g / 2)) for g, t in gaps if g > top - math.radians(1.0)]
        return min(dirs, key=lambda d: angle_deg(d, unit((1.0, -1.0))))

    def _largest_gap(self, i: int) -> tuple[float, Point]:
        """(width in radians, bisector unit vector) of the largest angular gap between atom i's
        bonds (2π and +x for an atom without bonds)."""
        a = self.mol.atoms[i]
        angs = sorted(math.atan2(self.mol.atoms[j].y - a.y, self.mol.atoms[j].x - a.x) for j, _ in self.mol.neighbors(i))
        if not angs:
            return 2 * math.pi, (1.0, 0.0)
        gaps = [((angs[(k + 1) % len(angs)] - angs[k]) % (2 * math.pi) or 2 * math.pi, angs[k]) for k in range(len(angs))]
        gap, start = max(gaps)
        t = start + gap / 2
        return gap, (math.cos(t), math.sin(t))

    def charge_parts(self, i: int) -> list:
        """Atom i's charge leaves (the -charges group): bars, ring and digits."""
        return self.charge_sign(i).parts(self.charge_center(i), f"atom:{self.mol.atoms[i].id}")

    # ---------------------------------------------------------------- lone pairs and radicals (§4)

    def dot_sets(self) -> dict[int, list[DotSet]]:
        """atom index -> its drawn lone pairs and radicals. Radicals are always drawn, and so is
        a singlet carbene's or nitrene's pair (Atom.singlet); lone pairs on the atoms in
        show_lone_pairs (all of the atom's pairs)."""
        if self._dots is None:
            self._dots = {}
            for i, a in enumerate(self.mol.atoms):
                pairs = a.lone_pairs if i in self.show_lone_pairs else (1 if a.singlet else 0)
                if pairs or a.radicals:
                    sets = (self.label_dots(i, pairs, a.radicals) if i in self.labels
                            else self.bisector_dots(i, pairs, a.radicals))
                    self._dots[i] = sets
        return self._dots

    def label_dots(self, i: int, pairs: int, radicals: int) -> list[DotSet]:
        """Labeled atom (§4.2, mech_basic_x*: O⁻, Br⁻, Cl·): each lone pair takes a side of
        the element ink box (top / right / bottom / left), its dots lone_pair.gap from the box
        and dot_spacing apart along it, centered on the box. A side is blocked by a bond or the
        H run within 45° of it, and by the charge when it sits above the label (NH₃⁺). A set
        an arrow starts from (`tails`) takes the free side facing the arrow's target. Arrowheads
        never move dots: the arrows work around them (mechanism.Planner). The other
        pairs take the free sides that keep the most clearance from bonds, then spread out,
        then top, right, bottom, left (O⁻ with its bond on the left: top, right, bottom, as in
        ChemDraw). Radicals take the next free sides (Cl·: left), a single dot at the side
        center.

        Lewis structures: a center with a shape (Atom.lewis_shape, 2 or more bonds) puts its
        sets in the shape's free directions (lewis_pair_dirs); an outer atom whose bond is
        off-axis turns its candidates with the bond: the bond direction +90 / +180 / +270
        degrees (user decision 2026-12-01, over the sides: no clashes between 60 degree
        neighbors). Off-axis sets sit as far out as a side's (_dot_mid)."""
        a, lab = self.mol.atoms[i], self.labels[i]
        lp = self.preset.lone_pair
        x0, y0, x1, y1 = box = lab.elem_ink_box()
        shaped = self.lewis_pair_dirs(i)
        if shaped is not None and len(shaped) >= pairs + radicals:
            out = []
            for kind, d in [("pair", d) for d in shaped[:pairs]] + [("radical", d) for d in shaped[pairs:pairs + radicals]]:
                out.append(self._dot_set(i, kind, d, _side_name(d), box))
            return self._spread(out)
        cands = SIDES
        nb = self.mol.neighbors(i)
        if self.mol.lewis is not None and len(nb) == 1:
            u = unit(sub(self.mol.atoms[nb[0][0]].p, a.p))
            if min(abs(u[0]), abs(u[1])) > 1e-6:  # off-axis bond: the pairs turn with it
                cands = {"bond+90": perp(u), "bond+180": mul(u, -1.0), "bond+270": mul(perp(u), -1.0)}
        blocked = [unit(sub(self.mol.atoms[j].p, a.p)) for j, _ in nb]
        blocked += self.lewis_facing(i) + self.label_tail(i)
        if lab.num_h:
            blocked.append(SIDES[lab.h_side])
            if a.charge and lab.h_side == "right" and self.charge_sign(i) is not None:
                blocked.append(SIDES["top"])  # NH₃⁺: the sign sits above the element
        clearance = {k: min((angle_deg(d, b) for b in blocked), default=180.0) for k, d in cands.items()}
        free = [k for k in cands if clearance[k] > SIDE_BLOCK_DEG]
        order = list(cands)
        slots = len(cands)

        def choose(n: int, avail: list[str]) -> list[str]:
            if n <= 0:
                return []
            if len(avail) < n:  # not enough free sides: the least blocked others too (checks report clashes)
                avail = avail + sorted((k for k in order if k not in avail), key=lambda k: -clearance[k])[:n - len(avail)]
            best = max(itertools.combinations(avail, n), key=lambda ks: (
                round(min(clearance[k] for k in ks)),
                min((angle_deg(cands[x], cands[y]) for x, y in itertools.combinations(ks, 2)), default=0),
                [-order.index(k) for k in sorted(ks, key=order.index)]))
            return sorted(best, key=order.index)
        # an arrow's tail set first: the free side facing its target (Br· abstracting an H to its right)
        first: dict[str, str] = {}
        for kind, n in (("radical", radicals), ("pair", pairs)):
            d = self.tails.get(i, {}).get(kind)
            avail = [k for k in free if k not in first.values()]
            if d is not None and n and avail:
                first[kind] = max(avail, key=lambda k: dot(cands[k], d))
        rest = [k for k in free if k not in first.values()]
        pair_sides = ([first["pair"]] if "pair" in first else []) + choose(min(pairs, slots) - ("pair" in first), rest)
        rest = [k for k in rest if k not in pair_sides]
        rad_sides = ([first["radical"]] if "radical" in first else []) + choose(
            min(radicals, slots - len(pair_sides)) - ("radical" in first), rest)
        pair_sides.sort(key=order.index)
        out = []
        for kind, sides in (("pair", pair_sides), ("radical", rad_sides)):
            for k in sides:
                out.append(self._dot_set(i, kind, cands[k], k if k in SIDES else _side_name(cands[k]), box))
        return out

    def _spread(self, sets: list[DotSet]) -> list[DotSet]:
        """Sets 60 degrees apart on a narrow label (I₃⁻'s equatorial pairs at 30 and 330 degrees)
        can come closer than dot_spacing: both move out along their directions, LEWIS_SPREAD_STEP
        at a time, until every two sets' dots are dot_spacing apart (unmeasured rule, 2026-11-30)."""
        need = self.preset.lone_pair.dot_spacing
        sets = list(sets)
        for _ in range(400):
            clash = {k for x, y in itertools.combinations(range(len(sets)), 2)
                     if min(math.dist(p, q) for p in sets[x].dots for q in sets[y].dots) < need - 1e-9 for k in (x, y)}
            if not clash:
                break
            for k in clash:
                v = mul(sets[k].direction, LEWIS_SPREAD_STEP)
                sets[k] = replace(sets[k], center=add(sets[k].center, v), dots=[add(p, v) for p in sets[k].dots])
        return sets

    def _dot_set(self, i: int, kind: str, d: Point, side: str, box: tuple) -> DotSet:
        """A pair or radical of labeled atom i out along d (_dot_mid); a pair's dots run across d,
        and slide along it clear of the bonds (_clear_of_bonds)."""
        lp = self.preset.lone_pair
        mid = self._dot_mid(box, d, kind)
        along = perp(d)
        if kind == "pair":
            mid = self._clear_of_bonds(i, mid, along, box)
        dots = ([add(mid, mul(along, lp.dot_spacing / 2)), add(mid, mul(along, -lp.dot_spacing / 2))]
                if kind == "pair" else [mid])
        return DotSet(i, kind, mid, d, side, dots)

    def _dot_mid(self, box: tuple, d: Point, kind: str) -> Point:
        """Where a set along unit d from the ink box center sits: on a side (d on an axis),
        lone_pair.gap + dot_radius out from it, centered; otherwise slid out along d until the
        nearer dot (a pair's two run across d, dot_spacing apart) is that far from the box."""
        lp = self.preset.lone_pair
        x0, y0, x1, y1 = box
        cx, cy = (x0 + x1) / 2, (y0 + y1) / 2
        off = lp.gap + lp.dot_radius
        for k, sd in SIDES.items():
            if abs(d[0] - sd[0]) < 1e-9 and abs(d[1] - sd[1]) < 1e-9:
                return {"top": (cx, y0 - off), "bottom": (cx, y1 + off),
                        "left": (x0 - off, cy), "right": (x1 + off, cy)}[k]
        h = lp.dot_spacing / 2 if kind == "pair" else 0.0
        along = perp(d)

        def box_dist(q: Point) -> float:
            return math.hypot(max(x0 - q[0], 0.0, q[0] - x1), max(y0 - q[1], 0.0, q[1] - y1))

        def near(t: float) -> float:  # nondecreasing in t: the box is convex and holds the start
            m = (cx + d[0] * t, cy + d[1] * t)
            return min(box_dist(add(m, mul(along, s * h))) for s in (1, -1))
        lo, hi = 0.0, math.hypot(x1 - x0, y1 - y0) + off + h + 1.0
        for _ in range(60):
            mid = (lo + hi) / 2
            lo, hi = (mid, hi) if near(mid) < off else (lo, mid)
        t = (lo + hi) / 2
        return (cx + d[0] * t, cy + d[1] * t)

    def lewis_pair_dirs(self, i: int) -> list[Point] | None:
        """Lewis structures: the directions (unit vectors, y down) of atom i's lone pairs and
        radical, from its shape (Atom.lewis_shape; chem.lewis_shape_domains): the shape is fitted
        to the atom's bond directions (12 turns of 30 degrees, mirrored or not, so rotate and
        flip keep it), and its free domains are the pair directions, then any bond domains no
        bond takes (square), up first. None for atoms without a shape or fewer than 2 bonds."""
        a = self.mol.atoms[i]
        nb = self.mol.neighbors(i)
        if self.mol.lewis is None or a.lewis_shape is None or len(nb) < 2:
            return None
        free = a.lone_pairs + (1 if a.radicals else 0)
        angs = [math.degrees(math.atan2(-(self.mol.atoms[j].y - a.y), self.mol.atoms[j].x - a.x)) % 360 for j, _ in nb]
        try:
            bond_dom, free_dom = lewis_shape_domains(a.lewis_shape, len(nb), free)
        except KeyError:
            return None

        def diff(x: float, y: float) -> float:
            return abs((x - y + 180.0) % 360.0 - 180.0)
        for sgn in (1.0, -1.0):
            for r in range(0, 360, 30):
                dom = [(sgn * t + r) % 360 for t in bond_dom]
                if not all(any(diff(x, t) < 0.5 for t in dom) for x in angs):
                    continue
                left = [t for t in dom if not any(diff(x, t) < 0.5 for x in angs)]
                left.sort(key=lambda t: (round(-math.sin(math.radians(t)), 9), round(-math.cos(math.radians(t)), 9)))
                dirs = [(sgn * t + r) % 360 for t in free_dom] + left
                return [(round(math.cos(math.radians(t)), 12) + 0.0, -round(math.sin(math.radians(t)), 12) + 0.0)
                        for t in dirs[:free]]
        return None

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

    def lewis_facing(self, i: int) -> list[Point]:
        """Lewis structures: directions to atoms one bond length away (within 5%) that are not
        bonded to atom i (chem.lewis_layout keeps these few; 60 degree neighbors round a tbp or
        octahedral center). A lone pair between them would read as a bond, so any lone-pair
        direction within 45 degrees of one stays free where the atom has a choice."""
        if self.mol.lewis is None:
            return []
        a, step = self.mol.atoms[i], self.preset.lewis.bond_length
        bonded = {j for j, _ in self.mol.neighbors(i)} | {i}
        return [unit(sub(o.p, a.p)) for o in self.mol.atoms
                if o.idx not in bonded and abs(math.dist(o.p, a.p) - step) < 0.05 * step]

    # ---------------------------------------------------------------- Lewis bond electrons

    def lewis_dot_sets(self) -> list[DotSet]:
        """Each bond's electrons in a Lewis structure (mol.lewis), in bond order; none when its
        bonds are lines (mol.lewis_lines)."""
        if self.mol.lewis is None or self.mol.lewis_lines:
            return []
        if self._bond_dots is None:
            self._bond_dots = [ds for b in self.mol.bonds for ds in self.bond_dots(b)]
        return self._bond_dots

    def bond_gap(self, b: Bond) -> tuple[Frame, float, float]:
        """(frame, u0, u1): the gap between the two element ink boxes along bond b."""
        fr = self.frame(b)

        def proj(i):
            x0, y0, x1, y1 = self.labels[i].elem_ink_box()
            return [dot(sub(c, fr.o), fr.u) for c in ((x0, y0), (x1, y0), (x0, y1), (x1, y1))]
        return fr, max(proj(b.a)), min(proj(b.b))

    def bond_dots(self, b: Bond) -> list[DotSet]:
        """A Lewis bond's electrons (unmeasured placement, user decision 2026-10-26), on the
        bond axis between the two element ink boxes (gap g):
        - shared: one column per bond order, dot_spacing apart along the bond and centered in
          g; each column is two dots dot_spacing apart across the bond, like a lone pair.
        - formal_charge: each atom gets `order` electrons; oxidation_state: the more
          electronegative atom (chem.ELECTRONEGATIVITY) gets all 2·order, equal atoms split.
          Assigned electrons are packed from the owner's ink box outward: the first column
          lone_pair.gap from the box, then every dot_spacing; a pair is two dots across the
          bond, an odd last electron one dot on the axis. Two electrons look like a lone pair."""
        lp, mode = self.preset.lone_pair, self.mol.lewis
        fr, u0, u1 = self.bond_gap(b)
        h = lp.dot_spacing / 2
        if mode == "shared":
            mid = (u0 + u1) / 2
            us = [mid + (k - (b.order - 1) / 2) * lp.dot_spacing for k in range(b.order)]
            dots = [fr.at(u, v) for u in us for v in (h, -h)]
            return [DotSet(b.a, "shared", fr.at(mid, 0), fr.n, _side_name(fr.n), dots, b.idx)]
        counts = {b.a: b.order, b.b: b.order}
        if mode == "oxidation_state":
            en = {}
            for i in (b.a, b.b):
                el = self.mol.atoms[i].element
                if el not in ELECTRONEGATIVITY:
                    raise ValueError(f"lewis oxidation_state: no electronegativity for {el} (atom {self.mol.atoms[i].id}); "
                                     f"known: {', '.join(ELECTRONEGATIVITY)}")
                en[i] = ELECTRONEGATIVITY[el]
            if en[b.a] != en[b.b]:
                hi = max((b.a, b.b), key=en.get)
                counts = {hi: 2 * b.order, b.other(hi): 0}
        out = []
        for i, n in counts.items():
            if not n:
                continue
            sgn, edge = (1, u0) if i == b.a else (-1, u1)
            dots, k = [], 0
            while n > 0:
                u = edge + sgn * (lp.gap + lp.dot_radius + k * lp.dot_spacing)
                dots += [fr.at(u, h), fr.at(u, -h)] if n >= 2 else [fr.at(u, 0)]
                n, k = n - 2, k + 1
            d = mul(fr.u, sgn)
            out.append(DotSet(i, "assigned", fr.at(edge + sgn * (lp.gap + lp.dot_radius), 0), d, _side_name(d),
                              dots, b.idx))
        return out

    def _clear_of_bonds(self, i: int, mid: Point, along: Point, box: tuple) -> Point:
        """A pair on a crowded side (×0.6: a bond 50° off the side) slides along it, at most
        half the side, until neither dot touches a bond (the bond line beyond the element ink
        box); otherwise it stays centered."""
        a, lp = self.mol.atoms[i], self.preset.lone_pair
        reach = lp.dot_radius + self.preset.lengths.line_width / 2
        segs = []
        for j, _ in self.mol.neighbors(i):
            u = unit(sub(self.mol.atoms[j].p, a.p))
            segs.append((add(a.p, mul(u, ray_box_exit(a.p, u, box))), self.mol.atoms[j].p))

        def clear(m: Point) -> bool:
            return all(seg_point_dist(add(m, mul(along, sgn * lp.dot_spacing / 2)), p, q) >= reach
                       for sgn in (1, -1) for p, q in segs)
        if clear(mid):
            return mid
        half = abs(dot(along, (box[2] - box[0], box[3] - box[1]))) / 2
        for k in range(1, int(half / 0.1) + 1):
            for t in (0.1 * k, -0.1 * k):
                if clear(add(mid, mul(along, t))):
                    return add(mid, mul(along, t))
        return mid

    def bisector_dots(self, i: int, pairs: int, radicals: int) -> list[DotSet]:
        """Unlabeled atom (§4.2, mech_basic_x*: tert-butyl radical): each dot set goes on the
        bisector of the largest angular gap between the bonds and the sets already placed, as
        charges do; ties go the way charge_center breaks them. The charge does not count: it is
        placed around the dots (charge_center, _charge_clear). A set
        an arrow starts from (`tails`) goes first, into the widest gap facing its target.
        A radical sits radical.distance from the atom; a lone pair's midpoint does too
        (unmeasured: no reference has one), its dots dot_spacing apart across the bisector.
        A triplet's second dot goes on the bisector of the bond gap opposite the first (Ph₂C:
        one dot below the bonds, one between them), or straight opposite when there is only
        one gap, so the two never read as a pair (unmeasured, user decision 2026-10-29)."""
        a = self.mol.atoms[i]
        lp, dist = self.preset.lone_pair, self.preset.radical.distance
        angs = [math.atan2(self.mol.atoms[j].y - a.y, self.mol.atoms[j].x - a.x) for j, _ in self.mol.neighbors(i)]
        out = []
        kinds = ["pair"] * pairs + ["radical"] * radicals
        hint = self.tails.get(i, {})
        kinds.sort(key=lambda k: k not in hint)  # an arrow's tail set is placed first
        bond_angs = sorted(angs)
        for n, kind in enumerate(kinds):
            srt = sorted(angs)
            if kinds == ["radical", "radical"] and n == 1:
                t = self._opposite_gap(bond_angs, angs[-1])
            elif srt:
                gaps = [((srt[(k + 1) % len(srt)] - srt[k]) % (2 * math.pi) or 2 * math.pi, srt[k])
                        for k in range(len(srt))]
                gap, start = max(gaps)
                if n == 0 and kind in hint:  # among the widest gaps (within 1°), the one facing the target
                    wide = [g for g in gaps if g[0] > gap - math.radians(1)]
                    d = hint[kind]
                    gap, start = max(wide, key=lambda g: math.cos(g[1] + g[0] / 2 - math.atan2(d[1], d[0])))
                t = start + gap / 2
            else:
                t = math.atan2(hint[kind][1], hint[kind][0]) if kind in hint else 0.0
            angs.append(t)
            d = (math.cos(t), math.sin(t))
            mid = add(a.p, mul(d, dist))
            along = perp(d)
            dots = ([add(mid, mul(along, lp.dot_spacing / 2)), add(mid, mul(along, -lp.dot_spacing / 2))]
                    if kind == "pair" else [mid])
            out.append(DotSet(i, kind, mid, d, _side_name(d), dots))
        return out

    @staticmethod
    def _opposite_gap(bond_angs: list[float], t0: float) -> float:
        """The bisector of the gap between bonds (sorted angles) that holds t0 + 180°; t0 +
        180° itself when that is t0's gap too (one bond or none)."""
        opp = t0 + math.pi
        if len(bond_angs) < 2:
            return opp
        tau = 2 * math.pi
        for k, start in enumerate(bond_angs):
            width = (bond_angs[(k + 1) % len(bond_angs)] - start) % tau or tau
            if (opp - start) % tau < width:
                return opp if (t0 - start) % tau < width else start + width / 2
        return opp

    # ---------------------------------------------------------------- assemble

    def draw(self, name: str) -> Group:
        lw = self.preset.lengths.line_width
        geoms = {} if self.mol.lewis and not self.mol.lewis_lines else {b.idx: self.bond_geometry(b) for b in self.mol.bonds}
        self.apply_crossings(geoms)
        bonds = Group(f"species-{name}-bonds")
        ink = [b.color for b in self.mol.bonds]  # spec highlight (None: black)
        atom_ink = [a.color for a in self.mol.atoms]
        for line, closed, bis in self.chains(geoms):
            src = "bond:" + ",".join(self.mol.bonds[bi].id for bi in bis)
            bonds.children.append(Polyline(line, lw, closed=closed, source=src, color=ink[bis[0]]))
        if any(g.cuts for g in geoms.values()):
            bonds.children += [Polygon(poly, source=f"bond:{self.mol.bonds[bi].id}", color=ink[bi])
                               for bi, poly in self.cut_polygons(geoms)]
        if self.color_joins:
            bonds.children += self.color_join_polygons(geoms)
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
                ends = [g.frame.at(g.hbond[0], 0), g.frame.at(g.hbond[1], 0)]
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
        if any(a.end == "wavy" for a in self.mol.atoms):  # wavy chain ends (polymer_x1.0, style-spec.md §17)
            from .polymer import wavy_ends
            bonds.children += wavy_ends(self.mol, self.preset)
        extra = []
        if self.mol.polymer is not None:  # brackets, subscripts, slashes (polymer.py)
            from .polymer import draw_marks
            extra.append(draw_marks(self.mol, self.preset, name))
        groups = [g for g in (bonds, labels, charges, *dots, *extra) if g.children]
        self.salt_line = self.place_salt(Group("ink", groups).ink_bbox())
        if self.salt_line is not None:
            groups.append(Group(f"species-{name}-salt", [replace(r) for r in self.salt_line.runs]))
        self.ts_marks = None
        if self.mol.transition_state or self.mol.bracket:
            self.ts_marks = self.place_brackets(Group("ink", groups).ink_bbox())
            groups.append(self.bracket_group(name))
        return Group(f"species-{name}", groups)

    def bracket_charge_sign(self) -> ChargeSign | None:
        """A bracketed ion's charge (Molecule.bracket_charge) drawn as an atom's charge is: bars,
        digits at charge.digit_scale x the label size, a ±1 circled when the species circles its
        charges (style-spec.md §20)."""
        if not self.mol.bracket or self.mol.bracket_charge is None:
            return None
        sign, digits, first = parse_charge_text(self.mol.bracket_charge)
        c = self.preset.charge
        return ChargeSign(sign, digits, first, self.mol.circled_charges and not digits, c, self.face,
                          c.digit_scale * self.preset.text.label_size)

    def place_brackets(self, box) -> "BracketMarks":
        """A transition state's or bracketed ion's brackets round the ink box (style-spec.md §19, §20): bars bracket.gap_x
        beyond it, lips bracket.gap_above / gap_below (stroke centers), lips polymer.lip_per_height x
        the bar (ChemDraw's LipSize 60); ‡ at polymer.label_size, its origin polymer.label_dx right of
        the ']' bar and its baseline polymer.label_drop below the top, as a polymer's subscript is
        below the bottom (user decision 2026-12-02; ts_x1.0 by eye: 1.75 / 2.0 right, 1.75 / 2.25 down)."""
        b, pol = self.preset.bracket, self.preset.polymer
        top, bottom = box[1] - b.gap_above, box[3] + b.gap_below
        x = (box[0] - b.gap_x, box[2] + b.gap_x)
        mark = (x[1] + pol.label_dx, top + pol.label_drop)
        if self.mol.transition_state:
            return BracketMarks(x, top, bottom, pol.lip_per_height * (bottom - top), mark)
        # a bracketed ion (§20, placement default, unmeasured): the sign's ink left edge where the
        # ‡'s would be, its ink vertical center on the ‡'s
        sign = self.bracket_charge_sign()
        center = None
        if sign is not None:
            ink = self.face.text_ink_bounds(DAGGER, pol.label_size)
            center = (mark[0] + ink[0] + sign.half_size()[0], mark[1] - (ink[1] + ink[3]) / 2)
        return BracketMarks(x, top, bottom, pol.lip_per_height * (bottom - top), None, sign, center)

    def bracket_group(self, name: str) -> Group:
        """The brackets and their mark: species-<name>-ts (‡) or species-<name>-bracket (the charge)."""
        t = self.ts_marks
        kind = "ts" if t.dagger is not None else "bracket"
        out = Group(f"species-{name}-{kind}")
        for x, side in zip(t.x, ("left", "right")):
            br = square_bracket(x, t.top, t.bottom, side, self.preset, f"species-{name}-{kind}-bracket-{side}", lip=t.lip)
            for leaf in br.children:
                leaf.source = f"{kind}-bracket" if kind == "ts" else "bracket"
            out.children.append(br)
        if t.dagger is not None:
            out.children.append(TextRun(t.dagger[0], t.dagger[1], self.preset.polymer.label_size, DAGGER, self.face,
                                        source="ts-dagger"))
        elif t.charge is not None:
            out.children += t.charge.parts(t.charge_center, "bracket-charge")
        return out

    def place_salt(self, box) -> richtext.Line | None:
        """Molecule.salt as "·" + its text right of the structure (style-spec.md §3.7, unmeasured):
        label size, its ink left edge salt.gap right of the structure's ink box (`box`), its ink
        centered on the box's vertical center. In molecule coordinates (the CDXML caption)."""
        if self.mol.salt is None or box is None:
            return None
        if self.mol.salt_at is not None:  # beside the structure on the protonated atom's side, on its baseline
            a = self.mol.atoms[self.mol.salt_at]
            size = self.preset.text.label_size
            right = a.x >= (box[0] + box[2]) / 2
            text = "·" + self.mol.salt if right else self.mol.salt + "·"
            line = richtext.layout_line(text, 0.0, a.y + self.preset.ratios.label_baseline_per_size * size, size,
                                        self.preset, source="salt")
            ink = line.ink()
            line.shift(box[2] + self.preset.salt.gap - ink[0] if right else box[0] - self.preset.salt.gap - ink[2], 0.0)
            return line
        line = richtext.layout_line("·" + self.mol.salt, 0.0, 0.0, self.preset.text.label_size, self.preset,
                                    source="salt")
        ink = line.ink()
        line.shift(box[2] + self.preset.salt.gap - ink[0], (box[1] + box[3]) / 2 - (ink[1] + ink[3]) / 2)
        return line


DAGGER = "‡"  # ‡


@dataclass
class BracketMarks:
    """A transition state's or bracketed ion's brackets and top-right mark as placed by
    Drawer.place_brackets (molecule coordinates)."""
    x: tuple[float, float]  # '[' and ']' bar stroke centers
    top: float  # lips' stroke centers
    bottom: float
    lip: float
    dagger: Point | None  # ‡ origin (x, baseline); None for a bracketed ion
    charge: "ChargeSign | None" = None  # a bracketed ion's charge (None: a TS, or neutral)
    charge_center: Point | None = None


CHARGE_TEXT = re.compile(r"^([+−-]?)(\d*)([+−-]?)$")


def parse_charge_text(text: str) -> tuple[int, str, bool]:
    """(sign, digits, digits first) of a charge text: "+", "2+", "+3", "3-" (- is drawn as the
    minus bar)."""
    m = CHARGE_TEXT.match(text.strip())
    if not m or bool(m[1]) == bool(m[3]):
        raise ValueError(f"charge text {text!r} must be digits with one sign before or after them (+, 2+, +3, 2−)")
    return (-1 if (m[1] or m[3]) in "−-" else 1), m[2], bool(m[3])


@dataclass
class ChargeSign:
    """A drawn charge (§2.2) around a center point: the plain ±1 bars (minus bar, plus the
    upright for ⊕; bar_length long, bar_thickness wide); circled, the same bars in a ring of
    circle_radius stroked at bar_thickness; with digits (2+, +3), a digit run at `size` in the
    label font and the bars, digit_gap apart, in the written order, the whole centered on the
    point. Circled signs and digits are unmeasured (style-spec.md §2.2, Open)."""
    sign: int  # +1 | -1
    digits: str  # "" for a plain sign
    digits_first: bool  # 2+ (True) vs +3
    circled: bool
    c: object  # preset.Charge
    face: FontFace
    size: float  # digit size
    text: str = ""  # the whole sign as text, no bars: δ+ / δ− (transition states, style-spec.md §19)

    @property
    def superscript(self) -> bool:
        """Placed as a superscript (Drawer._ranked_charge_spot): digits, or a text (δ−)."""
        return bool(self.digits or self.text)

    def _digit_ink(self):
        t = self.text or self.digits
        return self.face.text_ink_bounds(t, self.size) if t else None

    def half_size(self) -> Point:
        """Half width and half height of the sign's ink."""
        h = self.c.bar_length / 2
        if self.circled:
            return (self.c.circle_radius + self.c.bar_thickness / 2,) * 2
        b = self._digit_ink()
        if b is None:
            return (h, h)
        if self.text:
            return ((b[2] - b[0]) / 2, (b[3] - b[1]) / 2)
        return ((b[2] - b[0] + self.c.digit_gap) / 2 + h, max((b[3] - b[1]) / 2, h))

    @property
    def bigger(self) -> bool:
        return self.circled or bool(self.digits) or bool(self.text)

    def extent(self, d: Point) -> float:
        """How much farther the sign reaches along unit direction d than a plain ±1 sign (taken as
        bar_length/2 in every direction): initial positions move out by it."""
        if not self.bigger:
            return 0.0
        h = self.c.bar_length / 2
        if self.circled:
            return self.c.circle_radius + self.c.bar_thickness / 2 - h
        hw, hh = self.half_size()
        return abs(d[0]) * (hw - h) + abs(d[1]) * (hh - h)

    def layout(self, center: Point):
        """(bar segments, digit TextRun args (x, y) or None) at center."""
        cx, cy = center
        h = self.c.bar_length / 2
        b = self._digit_ink()
        if self.text:  # the text's ink centered on the point
            return [], (cx - (b[0] + b[2]) / 2, cy + (b[1] + b[3]) / 2)
        sx, run = cx, None
        if b is not None:
            hw = self.half_size()[0]
            dw = b[2] - b[0]
            if self.digits_first:
                ink_x, sx = cx - hw, cx + hw - h
            else:
                sx, ink_x = cx - hw + h, cx + hw - dw
            run = (ink_x - b[0], cy + (b[1] + b[3]) / 2)
        segs = [((sx - h, cy), (sx + h, cy))]
        if self.sign > 0:
            segs.append(((sx, cy - h), (sx, cy + h)))
        return segs, run

    def parts(self, center: Point, source: str = "") -> list:
        segs, run = self.layout(center)
        out = [Polyline([p, q], self.c.bar_thickness, source=source) for p, q in segs]
        if self.circled:
            out.append(Circle(center, self.c.circle_radius, source=source, stroke=self.c.bar_thickness))
        if run is not None:
            out.append(TextRun(run[0], run[1], self.size, self.text or self.digits, self.face, source=source))
        return out

    def clash_segments(self, center: Point) -> list[tuple[Point, Point, float]]:
        """(a, b, half width) that cover the sign's ink: the bars; the ring as a disc (a
        zero-length segment); the digits' ink box as the stadium along its longer side."""
        segs, run = self.layout(center)
        hw = self.c.bar_thickness / 2
        out = [(p, q, hw) for p, q in segs]
        if self.circled:
            out.append((center, center, self.c.circle_radius + hw))
        if run is not None:
            b = self._digit_ink()
            x0, y0, x1, y1 = run[0] + b[0], run[1] - b[3], run[0] + b[2], run[1] - b[1]
            mx, my = (x0 + x1) / 2, (y0 + y1) / 2
            if self.text:  # δ− fills its box's corners (the δ's foot): the box's edges as well
                corners = [(x0, y0), (x1, y0), (x1, y1), (x0, y1)]
                out += [(p, q, 0.0) for p, q in zip(corners, corners[1:] + corners[:1])]
            if x1 - x0 >= y1 - y0:
                r = (y1 - y0) / 2
                out.append(((x0 + r, my), (x1 - r, my), r))
            else:
                r = (x1 - x0) / 2
                out.append(((mx, y0 + r), (mx, y1 - r), r))
        return out


def draw_molecule(mol: Molecule, preset: Preset, name: str | None = None, face: FontFace | None = None) -> Group:
    return Drawer(mol, preset, face).draw(name or mol.name)

