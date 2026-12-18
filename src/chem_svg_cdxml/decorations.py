"""What a species draws around its atoms and bonds: a polymer's brackets, subscripts, slashes and
ratio (style-spec.md §17, polymer_x1.0) with its wavy chain ends, a salt beside the structure (§3.7),
and a transition state's or bracketed ion's brackets and mark (§19, §20).

Wavy chain ends are bond ink: Drawer.drawing adds them to the bonds group. The rest are
DECORATIONS, applied in that order after the bonds, labels, charges and dots; each is
fn(mol, preset, face, name, ink_box) -> Decoration | None, ink_box() giving the ink box of
everything drawn before it. A Decoration's cdxml_kind says how cdxml_writer writes it (none is
part of the fragment's ink box): "polymer" (brackets and a bracketed group, from Molecule.polymer),
"salt" (a free caption, its data the placed richtext.Line) or "brackets" (brackets, ‡ or charge, a
bracketed group, its data the BracketMarks)."""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass, field, replace
from typing import TYPE_CHECKING

from . import chem, richtext
from .brackets import bar_bracket, square_bracket
from .charges import ChargeSign, parse_charge_text
from .fontmetrics import FontFace
from .geometry import Point, add, mul, sub, unit
from .preset import Preset
from .scene import Group, Path, Polyline, TextRun

if TYPE_CHECKING:
    from .polymer_marks import BracketPair, PolymerMarks

KAPPA = 0.5523  # cubic handle of a quarter ellipse


DAGGER = "‡"  # ‡


@dataclass
class BracketMarks:
    """A transition state's or bracketed ion's brackets and top-right mark as placed by
    place_brackets (molecule coordinates)."""
    x: tuple[float, float]  # '[' and ']' bar stroke centers
    top: float  # lips' stroke centers
    bottom: float
    lip: float
    dagger: Point | None  # ‡ origin (x, baseline); None for a bracketed ion
    charge: ChargeSign | None = None  # a bracketed ion's charge (None: a TS, or neutral)
    charge_center: Point | None = None


@dataclass
class Decoration:
    """One applied decoration: its group (species-<name>-<kind>) and what cdxml_writer needs."""
    cdxml_kind: str  # "polymer" | "salt" | "brackets"
    group: Group
    data: object = None  # salt: its richtext.Line; brackets: their BracketMarks
    brackets: list[Group] = field(default_factory=list)  # its square brackets, in the group: '[' then ']' per pair


# --------------------------------------------------------------------------- polymers (§17)


def subscript_runs(text: str) -> list[richtext.Run]:
    """A subscript as ChemDraw sets it (polymer_x1.0): letters italic, digits and signs regular;
    an ASCII hyphen becomes a minus (n-1 -> n−1)."""
    text = text.replace("-", "−")
    runs: list[richtext.Run] = []
    for ch in text:
        style = "italic" if ch.isalpha() else "regular"
        if runs and runs[-1].style == style:
            runs[-1] = richtext.Run(runs[-1].text + ch, style)
        else:
            runs.append(richtext.Run(ch, style))
    return runs


def bracket_lip(top: float, bottom: float, preset: Preset) -> float:
    return preset.polymer.lip_per_height * (bottom - top)


def subscript_line(pr: BracketPair, preset: Preset, source: str = "") -> richtext.Line:
    return richtext.layout_line(subscript_runs(pr.label), pr.label_origin[0], pr.label_origin[1],
                                preset.polymer.label_size, preset, source)


def ratio_line(marks: PolymerMarks, preset: Preset, source: str = "") -> richtext.Line:
    return richtext.layout_line(marks.ratio, marks.ratio_origin[0], marks.ratio_origin[1],
                                preset.text.caption_size, preset, source)


def draw_marks(m: chem.Molecule, preset: Preset, name: str) -> tuple[Group, list[Group]]:
    """`species-<name>-polymer`: the brackets (sources polymer-bracket:<crossing bond ids>), the
    subscripts, the slashes (polymer-slash:<bond id>) and the ratio; and its brackets."""

    marks = m.polymer
    out = Group(f"species-{name}-polymer")
    brackets = []
    lw = preset.lengths.line_width
    for k, pr in enumerate(marks.pairs, 1):
        src = "polymer-bracket:" + ",".join(m.bonds[bi].id for bi, _ in pr.crossing)
        lip = bracket_lip(pr.top, pr.bottom, preset)
        for x, side in zip(pr.x, ("left", "right")):
            br = square_bracket(x, pr.top, pr.bottom, side, preset, f"species-{name}-bracket-{k}-{side}", lip=lip)
            for leaf in br.children:
                leaf.source = src
            out.children.append(br)
            brackets.append(br)
        out.children.append(Group(f"species-{name}-subscript-{k}", subscript_line(pr, preset, f"polymer-label:{k}").runs))
    for k, rp in enumerate(marks.repeats, 1):  # repeats inside units: nested and grafts (style-spec.md §17.2)
        src = "polymer-repeat:" + ",".join(m.bonds[bi].id for bi, _ in rp.crossing)
        for (p0, p1), side in zip(rp.bars, ("near", "far")):
            br = bar_bracket(p0, p1, rp.shape, preset, f"species-{name}-repeat-{k}-{side}")
            for leaf in br.children:
                leaf.source = src
            out.children.append(br)
            brackets.append(br)
        ln = richtext.layout_line(subscript_runs(rp.label), rp.label_origin[0], rp.label_origin[1],
                                  preset.polymer.label_size, preset, f"polymer-repeat-label:{k}")
        out.children.append(Group(f"species-{name}-repeat-subscript-{k}", ln.runs))
    for bi, a, b in marks.slashes:
        out.children.append(Polyline([a, b], lw, source=f"polymer-slash:{m.bonds[bi].id}"))
    if marks.ratio:
        out.children.append(Group(f"species-{name}-ratio", ratio_line(marks, preset, "polymer-ratio").runs))
    for k, (text, origin) in enumerate(marks.extra_ratios, 2):  # a crosslinked chain's ratio
        ln = richtext.layout_line(text, origin[0], origin[1], preset.text.caption_size, preset, "polymer-ratio")
        out.children.append(Group(f"species-{name}-ratio-{k}", ln.runs))
    return out, brackets


def wave(center: Point, along_dir: Point, preset: Preset, source: str = "") -> Path:
    """A wavy chain end (polymer_x1.0, ChemDraw's ExternalConnectionType Wavy): half-ellipses
    wave_half_period long and wave_amplitude high, alternating sides, across the bond end,
    wave_length long and centered on it. `along_dir`: the squiggle's direction."""
    pp = preset.polymer
    u = unit(along_dir)
    nv = (-u[1], u[0])
    q = max(2, round(2 * pp.wave_length / pp.wave_half_period))  # quarter arcs
    hp, amp = pp.wave_half_period, pp.wave_amplitude
    total = q * hp / 2

    def at(s: float, v: float) -> Point:
        return add(center, add(mul(u, s - total / 2), mul(nv, v)))
    segs: list[tuple] = [("M", at(0.0, 0.0))]
    s, side = 0.0, 1
    for k in range(q):
        if k % 2 == 0:  # axis -> peak
            p0, p1 = (s, 0.0), (s + hp / 2, side * amp)
            c1, c2 = (s, side * amp * KAPPA), (s + hp / 2 * (1 - KAPPA), side * amp)
        else:  # peak -> axis
            p0, p1 = (s, side * amp), (s + hp / 2, 0.0)
            c1, c2 = (s + hp / 2 * KAPPA, side * amp), (s + hp / 2, side * amp * KAPPA)
            side = -side
        segs.append(("C", at(*c1), at(*c2), at(*p1)))
        s = p1[0]
    return Path(segs, fill=False, stroke=preset.lengths.line_width, closed=False, source=source)


def wavy_ends(m: chem.Molecule, preset: Preset) -> list[Path]:
    out = []
    for a in m.atoms:
        if a.end != "wavy":
            continue
        nbs = m.neighbors(a.idx)
        if len(nbs) != 1:
            raise ValueError(f"chain_ends: atom {a.id} must have exactly one bond")
        d = unit(sub(a.p, m.atoms[nbs[0][0]].p))
        out.append(wave(a.p, (-d[1], d[0]), preset, f"atom:{a.id}"))
    return out


def polymer_marks(mol: chem.Molecule, preset: Preset, face: FontFace, name: str,
                  ink_box: Callable[[], tuple | None]) -> Decoration | None:
    """A polymer's brackets, subscripts, slashes and ratio (draw_marks)."""
    if mol.polymer is None:
        return None
    group, brackets = draw_marks(mol, preset, name)
    return Decoration("polymer", group, brackets=brackets)


# --------------------------------------------------------------------------- salts (§3.7)


def place_salt(mol: chem.Molecule, preset: Preset, box) -> richtext.Line | None:
    """Molecule.salt as "·" + its text right of the structure (style-spec.md §3.7, unmeasured):
    label size, its ink left edge salt.gap right of the structure's ink box (`box`), its ink
    centered on the box's vertical center. In molecule coordinates (the CDXML caption)."""
    if mol.salt is None or box is None:
        return None
    if mol.salt_at is not None:  # beside the structure on the protonated atom's side, on its baseline
        a = mol.atoms[mol.salt_at]
        size = preset.text.label_size
        right = a.x >= (box[0] + box[2]) / 2
        text = "·" + mol.salt if right else mol.salt + "·"
        line = richtext.layout_line(text, 0.0, a.y + preset.ratios.label_baseline_per_size * size, size,
                                    preset, source="salt")
        ink = line.ink()
        line.shift(box[2] + preset.salt.gap - ink[0] if right else box[0] - preset.salt.gap - ink[2], 0.0)
        return line
    line = richtext.layout_line("·" + mol.salt, 0.0, 0.0, preset.text.label_size, preset,
                                source="salt")
    ink = line.ink()
    line.shift(box[2] + preset.salt.gap - ink[0], (box[1] + box[3]) / 2 - (ink[1] + ink[3]) / 2)
    return line


def salt(mol: chem.Molecule, preset: Preset, face: FontFace, name: str,
         ink_box: Callable[[], tuple | None]) -> Decoration | None:
    """Molecule.salt beside the structure (place_salt)."""
    if mol.salt is None:
        return None
    line = place_salt(mol, preset, ink_box())
    if line is None:
        return None
    return Decoration("salt", Group(f"species-{name}-salt", [replace(r) for r in line.runs]), line)


# --------------------------------------------------------------------------- transition states, bracketed ions (§19, §20)


def bracket_charge_sign(mol: chem.Molecule, preset: Preset, face: FontFace) -> ChargeSign | None:
    """A bracketed ion's charge (Molecule.bracket_charge) drawn as an atom's charge is: bars,
    digits at charge.digit_scale x the label size, a ±1 circled when the species circles its
    charges (style-spec.md §20)."""
    if not mol.bracket or mol.bracket_charge is None:
        return None
    sign, digits, first = parse_charge_text(mol.bracket_charge)
    c = preset.charge
    return ChargeSign(sign, digits, first, mol.circled_charges and not digits, c, face,
                      c.digit_scale * preset.text.label_size)


def place_brackets(mol: chem.Molecule, preset: Preset, face: FontFace, box) -> BracketMarks:
    """A transition state's or bracketed ion's brackets round the ink box (style-spec.md §19, §20): bars bracket.gap_x
    beyond it, lips bracket.gap_above / gap_below (stroke centers), lips polymer.lip_per_height x
    the bar (ChemDraw's LipSize 60); ‡ at polymer.label_size, its origin polymer.label_dx right of
    the ']' bar and its baseline polymer.label_drop below the top, as a polymer's subscript is
    below the bottom (user decision 2026-12-02; ts_x1.0 by eye: 1.75 / 2.0 right, 1.75 / 2.25 down)."""
    b, pol = preset.bracket, preset.polymer
    top, bottom = box[1] - b.gap_above, box[3] + b.gap_below
    x = (box[0] - b.gap_x, box[2] + b.gap_x)
    mark = (x[1] + pol.label_dx, top + pol.label_drop)
    if mol.transition_state:
        return BracketMarks(x, top, bottom, pol.lip_per_height * (bottom - top), mark)
    # a bracketed ion (§20, placement default, unmeasured): the sign's ink left edge where the
    # ‡'s would be, its ink vertical center on the ‡'s
    sign = bracket_charge_sign(mol, preset, face)
    center = None
    if sign is not None:
        ink = face.text_ink_bounds(DAGGER, pol.label_size)
        center = (mark[0] + ink[0] + sign.half_size()[0], mark[1] - (ink[1] + ink[3]) / 2)
    return BracketMarks(x, top, bottom, pol.lip_per_height * (bottom - top), None, sign, center)


def bracket_group(t: BracketMarks, preset: Preset, face: FontFace, name: str) -> tuple[Group, list[Group]]:
    """The brackets and their mark: species-<name>-ts (‡) or species-<name>-bracket (the
    charge); and the brackets, '[' first."""
    kind = "ts" if t.dagger is not None else "bracket"
    out = Group(f"species-{name}-{kind}")
    brackets = []
    for x, side in zip(t.x, ("left", "right")):
        br = square_bracket(x, t.top, t.bottom, side, preset, f"species-{name}-{kind}-bracket-{side}", lip=t.lip)
        for leaf in br.children:
            leaf.source = f"{kind}-bracket" if kind == "ts" else "bracket"
        out.children.append(br)
        brackets.append(br)
    if t.dagger is not None:
        out.children.append(TextRun(t.dagger[0], t.dagger[1], preset.polymer.label_size, DAGGER, face,
                                    source="ts-dagger"))
    elif t.charge is not None:
        out.children += t.charge.parts(t.charge_center, "bracket-charge")
    return out, brackets


def brackets(mol: chem.Molecule, preset: Preset, face: FontFace, name: str,
             ink_box: Callable[[], tuple | None]) -> Decoration | None:
    """A transition state's or bracketed ion's brackets round everything drawn so far, with ‡ or
    the ion's charge (place_brackets)."""
    if not (mol.transition_state or mol.bracket):
        return None
    marks = place_brackets(mol, preset, face, ink_box())
    group, brackets = bracket_group(marks, preset, face, name)
    return Decoration("brackets", group, marks, brackets)


DECORATIONS: list[Callable[[chem.Molecule, Preset, FontFace, str, Callable[[], tuple | None]], Decoration | None]] = [
    polymer_marks, salt, brackets]
