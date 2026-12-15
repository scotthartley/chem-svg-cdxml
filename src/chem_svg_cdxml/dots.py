"""Lone pairs, radicals and a Lewis structure's bond electrons (style-spec.md §4, §4.2;
mech_basic_x*, charges_lewis_x*): DotSet, one drawn set, and DotPlacement, the Drawer's rules for
where the sets go (sides of a label, gaps between an unlabeled atom's bonds, a Lewis shape's free
directions, along a Lewis bond). DotPlacement is a mixin of draw_mol.Drawer: it uses the Drawer's
molecule, preset, labels, frames, tails and charge sign (charges.ChargePlacement)."""

from __future__ import annotations

import itertools
import math
from dataclasses import dataclass, replace
from typing import TYPE_CHECKING

from .chem import ELECTRONEGATIVITY, Bond, lewis_shape_domains
from .geometry import Point, add, angle_deg, angular_gaps, dot, mul, perp, ray_box_exit, seg_point_dist, sub, unit

if TYPE_CHECKING:
    from .draw_mol import Frame

SIDES = {"top": (0.0, -1.0), "right": (1.0, 0.0), "bottom": (0.0, 1.0), "left": (-1.0, 0.0)}
SIDE_BLOCK_DEG = 45.0  # a bond (or the H run) within this angle of a side's direction takes the side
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


class DotPlacement:
    """Drawer's lone pairs, radicals and Lewis bond electrons (a mixin; draw_mol.Drawer)."""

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
        if a.pair_dir is not None and pairs == 1 and not radicals:  # a cage bridgehead (bicyclic.py): out along its axis
            return [self._dot_set(i, "pair", a.pair_dir, _side_name(a.pair_dir), box)]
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
        angs = self.bond_angles(i)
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
                gaps = angular_gaps(srt)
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
