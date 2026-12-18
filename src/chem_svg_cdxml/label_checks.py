"""Checks on one drawn species (design.md §6.4), for every kind of figure: M1 rows, scheme and
mechanism species, catalytic cycles. geometry_checks.py has the checks of a whole scheme,
mechanism or cycle, and calls these for each species.

- check_labels: an atom label must not overlap another atom's label or a bond that isn't on
  that atom (draw_mol flips a crowded CH₃ to H₃C first), and drawn bond lines of bonds that share
  no atom must not touch: a crossing ChemDraw-style, with the rear bond cut (draw_mol,
  style-spec.md §14.2), leaves a gap and passes. But a flat species (no depth, no `front`) must
  not cross at all, and no two atoms may sit on top of each other (check_overlaid: the layout
  laid one group over another). A bond between two labels must keep at least
  draw_mol.STUB_FRACTION of its length visible: a Cu–Br bond at 30° between two wide labels
  clipped to a 0.4 pt stub reads as no bond (the shortest in the examples, N–O at x0.6, keeps 19%).
- check_line_end_dots: dots are not drawn on an unlabeled atom with at most one bond (a bare line
  end, like ⁻:C≡N drawn without its C): show_carbons labels it.
- check_lewis (M1 Lewis structures):
  - a shared pair's dots keep at least 2 × lone_pair.gap from both element ink boxes, so they
    read as farther out than lone pairs (a wide `labels:` symbol such as R' can break this);
  - an atom's assigned bond electrons stay on its half of the gap between the ink boxes;
  - dots of different sets (lone pairs, radicals, bond electrons) are at least dot_spacing apart.
"""

from __future__ import annotations

import itertools
import math
import re

from .chem import OVERLAID_PER_BOND, Molecule
from .draw_mol import Drawer
from .geometry import boxes_overlap, segment_box_dist, segment_distance, segments_cross
from .parts import species_parts
from .scene import Group


LABEL_TOL = 0.05  # pt; boxes that only touch, or a bond end grazing a label, don't count


def check_labels(name: str, group: Group, mol: Molecule, d: Drawer | None = None) -> list[str]:
    """Labels of one drawn species that overlap another atom's label, or a bond not on their atom;
    with its Drawer, also bonds clipped to a stub between their labels (Drawer.stub_bonds), bonds that
    leave an atom through its own H count (Drawer.bonds_through_own_h) and charges whose ink runs into a label (another atom's, or the H run of
    their own) or another atom's bond (Drawer.charge_ink_gap)."""
    pt = species_parts(group)
    problems = []
    if d is not None:
        for b, shown, length in d.stub_bonds():
            problems.append(f"species-{name}: bond {b.id} ({d.mol.atoms[b.a].element}–{d.mol.atoms[b.b].element}) "
                            f"shows {max(shown, 0.0):.2f} of its {length:.2f} pt between the labels (a stub; "
                            "try orientation: {rotate: ...}, long_bonds: auto or 1.5, or a molfile)")
        for b, i in d.bonds_through_own_h():
            a, o = d.mol.atoms[i], d.mol.atoms[b.other(i)]
            problems.append(f"species-{name}: bond {b.id} ({a.element}–{o.element}) leaves atom:{a.id} through its own "
                            f"label's H (try orientation: {{rotate: ...}}, or another slot or layout)")
        for a in mol.atoms:
            sign = d.charge_sign(a.idx)
            if sign is not None and d.charge_ink_gap(a.idx, sign, d.charge_center(a.idx)) < -LABEL_TOL:
                problems.append(f"species-{name}: atom:{a.id} charge overlaps a label or a bond")
            if sign is not None and sign.superscript and a.idx in d.labels:
                j = d.charge_label_owner(a.idx, sign, d.charge_center(a.idx))
                if j != a.idx:
                    problems.append(f"species-{name}: atom:{a.id} charge {a.charge_label or sign.text or sign.digits} is nearer "
                                    f"the label of atom:{d.mol.atoms[j].id} than its own")
    for k, (box, _, src) in enumerate(pt.labels):
        atom_id = src.split(":", 1)[-1]
        i = next((a.idx for a in mol.atoms if a.id == atom_id), None)
        own = {b.id for _, b in mol.neighbors(i)} if i is not None else set()
        for obox, _, osrc in pt.labels[k + 1:]:
            if osrc != src and boxes_overlap(box, obox, LABEL_TOL):
                problems.append(f"species-{name}: {src} label overlaps {osrc} label"
                                f"{_drawn_h_hint(mol, src) or _drawn_h_hint(mol, osrc)}")
        for a, b, hw, bsrc in pt.bonds:
            if own.isdisjoint(bsrc.split(":", 1)[-1].split(",")) and segment_box_dist(a, b, box) < hw - LABEL_TOL:
                problems.append(f"species-{name}: {src} label overlaps {bsrc}{_drawn_h_hint(mol, src)}")
    atoms_of = {b.id: {b.a, b.b} for b in mol.bonds}

    def atoms(src):
        return set().union(*(atoms_of.get(i, set()) for i in src.split(":", 1)[-1].split(",")))
    segs = [(a, b, hw, src, atoms(src)) for a, b, hw, src in pt.bonds]
    for k, (a, b, hw, src, at) in enumerate(segs):
        for c, d, hw2, src2, at2 in segs[k + 1:]:
            if _polymer_crossing(src, src2) or _polymer_crossing(src2, src):
                continue
            if src2 != src and at.isdisjoint(at2) and segment_distance(a, b, c, d) < hw + hw2 - LABEL_TOL:
                problems.append(f"species-{name}: {src} crosses {src2} without a gap")
    problems = list(dict.fromkeys(problems + check_overlaid(name, mol)))
    return problems + _bridged_hint(name, mol, problems)


def _polymer_crossing(mark: str, bond: str) -> bool:
    """A polymer bracket on one of its crossing bonds, a slash on its bond, or two pieces of one
    bracket (decorations.draw_marks sources: polymer-bracket:<bond ids>, polymer-slash:<bond id>).
    Anything else a bracket or slash touches is a clash (style-spec.md §17)."""
    if not mark.startswith(("polymer-bracket:", "polymer-slash:")):
        return False
    if bond == mark:
        return True
    allowed = set(mark.split(":", 1)[1].split(","))
    return bond.startswith("bond:") and set(bond.split(":", 1)[1].split(",")) <= allowed


def check_overlaid(name: str, mol: Molecule) -> list[str]:
    """A layout that lays one group over another: two atoms nearer than OVERLAID_PER_BOND x the
    median bond, or, in a flat species (no depth, no `front` bonds: a chair's crossings are
    drawn on purpose), two bonds that cross. draw_mol cuts the rear bond of a crossing, so
    check_labels passes it."""
    if not mol.bonds:
        return []
    lengths = sorted(math.dist(mol.atoms[b.a].p, mol.atoms[b.b].p) for b in mol.bonds)
    lim = OVERLAID_PER_BOND * lengths[len(lengths) // 2]
    bonded = {frozenset((b.a, b.b)) for b in mol.bonds}
    out = [f"species-{name}: atoms {a.id} and {c.id} are drawn on top of each other (the layout overlays two "
           "groups; try orientation, align: false, or a molfile)"
           for a, c in itertools.combinations(mol.atoms, 2)
           if frozenset((a.idx, c.idx)) not in bonded and math.dist(a.p, c.p) < lim]
    if mol.front or any(a.z for a in mol.atoms):
        return out

    def ends(b) -> str:
        return f"{mol.atoms[b.a].id}-{mol.atoms[b.b].id}"
    for b1, b2 in itertools.combinations(mol.bonds, 2):
        if not {b1.a, b1.b} & {b2.a, b2.b} and segments_cross(*(mol.atoms[i].p for i in (b1.a, b1.b, b2.a, b2.b))):
            out.append(f"species-{name}: bonds {b1.id} (atoms {ends(b1)}) and {b2.id} (atoms {ends(b2)}) cross "
                       "(the layout lays one group over another; try orientation, align: false, or a molfile; "
                       f'if the crossing is meant, as for a bridge drawn in perspective, name the bond drawn whole: front: ["{ends(b2)}"])')
    return out


_CROSSING = re.compile(r"species-[^:]+: bonds \d+ \(atoms [^)]*\) and \d+ \(atoms [^)]*\) cross ")


def _bridged_hint(name: str, mol: Molecule, problems: list[str]) -> list[str]:
    """One more line when a SMILES species with a bridged ring system (Molecule.bridged) has
    geometry problems: CoordGen can't draw most cages readably, and no orientation fixes that
    (inbox 2026-12-04, reserpine lactone; camphor, cocaine, morphine fail the same way). A crossing
    alone doesn't count: adamantane's is CoordGen's perspective drawing, and front: accepts it."""
    if not mol.bridged or not any(p.startswith(f"species-{name}:") and not _CROSSING.match(p) for p in problems):
        return []
    return [f"species-{name}: bridged ring system (atoms {', '.join(mol.atoms[i].id for i in mol.bridged)}): RDKit's "
            "layout can't draw this cage readably. Bicyclo[2.2.1], [2.2.2], [3.2.1] and [3.3.1] cages are drawn on "
            "ChemDraw's templates unless the species has bicyclic: false; for any other cage give the species as "
            "a molfile, the bridge drawn in perspective across its ring, and name the bridge bond in front: for the "
            "crossing it makes"]


def check_lewis(name: str, d: Drawer) -> list[str]:
    """Problems with a Lewis structure's dots (module docstring); empty for other species."""
    if d.mol.lewis is None:
        return []
    lp = d.preset.lone_pair
    problems = []
    bond_sets = d.lewis_dot_sets()
    for ds in bond_sets:
        b = d.mol.bonds[ds.bond]
        fr, u0, u1 = d.bond_gap(b)
        ids = f"{d.mol.atoms[b.a].id}-{d.mol.atoms[b.b].id}"
        for p in ds.dots:
            u = (p[0] - fr.o[0]) * fr.u[0] + (p[1] - fr.o[1]) * fr.u[1]
            if ds.kind == "shared":
                near = min(u - u0, u1 - u) - lp.dot_radius
                if near < 2 * lp.gap - LABEL_TOL:
                    problems.append(f"species-{name}: a shared pair of bond {ids} is {near:.2f} pt from a label "
                                    f"(at least {2 * lp.gap:.2f}, 2 × lone_pair.gap, so it reads as a bond)")
                    break
            else:
                mid = (u0 + u1) / 2
                past = (u + lp.dot_radius - mid) if ds.atom == b.a else (mid - (u - lp.dot_radius))
                if past > LABEL_TOL:
                    problems.append(f"species-{name}: the electrons of bond {ids} assigned to atom "
                                    f"{d.mol.atoms[ds.atom].id} cross the middle of the bond by {past:.2f} pt")
                    break
    sets = [ds for i in sorted(d.dot_sets()) for ds in d.dot_sets()[i]] + bond_sets
    for k, s1 in enumerate(sets):
        for s2 in sets[k + 1:]:
            gap = min(math.dist(p, q) for p in s1.dots for q in s2.dots)
            if gap < lp.dot_spacing - LABEL_TOL:
                problems.append(f"species-{name}: dots of atom {d.mol.atoms[s1.atom].id} ({s1.kind}) and atom "
                                f"{d.mol.atoms[s2.atom].id} ({s2.kind}) are {gap:.2f} pt apart (at least {lp.dot_spacing:.2f})")
    return list(dict.fromkeys(problems))


def check_line_end_dots(name: str, d) -> list[str]:
    """Dots (a radical, a carbene's pair) on an unlabeled terminal atom: a bare line end reads as no atom."""
    return [f"dots on atom {d.mol.atoms[i].id} of {name} sit on a line end with no label: "
            f"add show_carbons: [{d.mol.atoms[i].id}] to {name}"
            for i in sorted(d.dot_sets()) if i not in d.labels and len(d.mol.neighbors(i)) <= 1]


def _drawn_h_hint(mol: Molecule, src: str) -> str:
    """For a label clash of a drawn H on a stereocenter (show_h, [H] in the SMILES): CoordGen puts
    it in its center's free gap, and when a label fills that gap there is no better spot (inbox
    2026-12-04, sheehan_penicillin_v)."""
    a = next((a for a in mol.atoms if a.id == src.split(":", 1)[-1]), None)
    if a is None or a.element != "H":
        return ""
    c = next((mol.atoms[j] for j, _ in mol.neighbors(a.idx)), None)
    on = f" on atom {c.id}" if c is not None else ""
    return (f" (a drawn H{on}: leave it out of show_h; the center's wedge or hash already shows its stereo, "
            "and wedge_on picks the bond that carries it)")
