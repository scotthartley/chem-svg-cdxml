"""Charges (style-spec.md §2.2): ChargeSign, a drawn sign (bars, ring, digits, δ±), and
ChargePlacement, the Drawer's rules for where an atom's sign goes (the §2.2 corners, the ranked
superscript spots, the clearance searches round dots and bonds). ChargePlacement is a mixin of
draw_mol.Drawer: it uses the Drawer's molecule, preset, face and labels, its dots (dots.DotPlacement)
and its drawn bond lines (Drawer.bond_lines, Drawer.label_tail)."""

from __future__ import annotations

import math
import re
from dataclasses import dataclass

from .fontmetrics import FontFace
from .geometry import (Point, add, angle_deg, angular_gaps, mul, ray_box_exit, seg_point_dist, segment_box_dist,
                       segment_distance, sub, unit)
from .scene import Circle, Polyline, TextRun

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


class ChargePlacement:
    """Drawer's charge placement (a mixin; draw_mol.Drawer)."""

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
        same way, so a sign keeps its own atom nearest. An η-bound atom (style-spec.md §21) doesn't count: its
        charge is hidden, and the η³ allyl's terminus would push the metal's sign off its upper right
        (user review 2026-12-12, the Tsuji–Trost Pd⁺; whether ChemDraw rebinds it: gate phase 14)."""
        atoms = [a for a in self.mol.atoms if not a.haptic] or self.mol.atoms
        return min(atoms, key=lambda a: math.dist(p, a.p)).idx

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

    def _largest_gap_direction(self, i: int) -> Point:
        """Unit vector along the bisector of the largest angular gap between atom i's bonds
        (+x for an atom without bonds)."""
        return self._largest_gap(i)[1]

    def _charge_gap_direction(self, i: int) -> Point:
        """A labeled atom's charge with no usable corner: the largest bond gap's bisector; of
        equal gaps (within 1°; nitro N: three of 120°), the one nearest the upper right, where the user put
        nitromethane's ⊕ in charges_lewis_x* (unmeasured rule, 2026-10-28)."""
        angs = sorted(self.bond_angles(i))
        if len(angs) < 2:
            return self._largest_gap_direction(i)
        gaps = angular_gaps(angs)
        top = max(g for g, _ in gaps)
        dirs = [(math.cos(t + g / 2), math.sin(t + g / 2)) for g, t in gaps if g > top - math.radians(1.0)]
        return min(dirs, key=lambda d: angle_deg(d, unit((1.0, -1.0))))

    def _largest_gap(self, i: int) -> tuple[float, Point]:
        """(width in radians, bisector unit vector) of the largest angular gap between atom i's
        bonds (2π and +x for an atom without bonds)."""
        angs = sorted(self.bond_angles(i))
        if not angs:
            return 2 * math.pi, (1.0, 0.0)
        gaps = angular_gaps(angs)
        gap, start = max(gaps)
        t = start + gap / 2
        return gap, (math.cos(t), math.sin(t))

    def charge_parts(self, i: int) -> list:
        """Atom i's charge leaves (the -charges group): bars, ring and digits."""
        return self.charge_sign(i).parts(self.charge_center(i), f"atom:{self.mol.atoms[i].id}")
