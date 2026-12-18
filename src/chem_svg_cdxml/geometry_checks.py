"""Checks on a whole figure's scene (design.md §6.4); label_checks.py has those of one species,
which these call for each species.

M2 (check_scheme):
- Ink boxes of scheme elements (species, plus signs, arrows, each conditions line, numbers)
  must not overlap. M4 adds resonance arrows and brackets (each bracket as its bar and two
  lips, so the contributors inside it don't count as overlaps).
- Conditions must not run past their arrow's tail or head.
- Each species passes label_checks.check_labels.

M3 (check_mechanism). Each curved arrow is sampled into a polyline (mechanism.SAMPLES
segments), and these must hold:
- the arrow does not cross or touch a bond, a label, a charge, another curved arrow, a
  reaction or resonance arrow (its real shaft and head, not its box, which is as tall as the
  head along the whole shaft), a bracket, conditions or a number. Plus signs are allowed:
  mech_basic's 2e⁻ arrow passes over its '+'; but its head must not touch a '+' (fishhooks meeting
  past one end beside it: inbox 2026-12-16, M5 r5 radical bromination). The step right after a resonance bracket may
  cross that bracket's bars, away from their ends: the lips and margin_width of bar from each corner
  are kept margin_width off, as a reaction arrow (M5 r7 aldol: user, 2026-12-18). An arrow to or from
  a reagent over the reaction arrow may cross that arrow: a target below the axis leaves no
  other route (user decision 2026-11-05), though the planner still avoids it when it can.
  An arrow that doesn't cross a reaction or resonance arrow keeps margin_width from its lines
  (a stroke 0.05 pt off a shaft reads as touching it; user decision 2026-11-30), and the
  planner counts a closer pass as a clash (mechanism.clashes);
- its head and tail stay at least margin_width from label glyph boxes (each text run's ink box);
- its stroke keeps margin_width from every dot but those of its own tail (mechanism.clashes; user
  decision 2026-12-10);
- an arrow from a lone pair leaves within TANGENT_OFF of the pair's direction, unless an
  override sets its approach or bulge (user decision 2026-12-10);
- lone-pair and radical dots do not overlap bonds, labels, charges or other dots, and no bond
  runs between the two dots of a pair.

Catalytic cycles (check_cycles, single or interacting): each species' label checks and every tail still crowded after
its tries.
"""

from __future__ import annotations

import math
from typing import TYPE_CHECKING

from . import richtext
from .geometry import angle_deg, boxes_overlap, point_box_dist, seg_point_dist, segment_box_dist, segment_distance, sub
from .label_checks import check_labels, check_line_end_dots
from .layout import SchemeLayout, bracket_obstacles
from .arrow_fit import TANGENT_OFF, clearance
from .parts import arrow_parts, species_parts
from .scene import Polyline

if TYPE_CHECKING:
    from .cycle import CycleLayout
    from .cycles import CyclesLayout


def elements(lay: SchemeLayout) -> list[tuple[str, tuple]]:
    out = [(f"species-{n}", p.group.ink_bbox()) for n, p in lay.species.items()]
    out += [(f"plus-{i}", r.bbox()) for i, r in enumerate(lay.pluses, 1)]
    for st in lay.steps:
        # each drawn part on its own: a ⇒'s chevron arms reach off the axis only at the tip, past its conditions
        out += [(f"arrow-step-{st.n}", leaf.ink_bbox() if hasattr(leaf, "ink_bbox") else leaf.bbox())
                for leaf in st.group.leaves()]
        for side in ("above", "below"):
            for k, ln in enumerate(getattr(st, side), 1):
                out.append((f"conditions-step-{st.n}-{side}-{k}", ln.ink()))
    out += [(f"number-{n}", ln.ink()) for n, ln in lay.numbers.items()]
    out += [(f"coefficient-{k}", ln.ink()) for k, ln in enumerate(lay.coefficients, 1)]
    out += [(f"row-label-{r + 1}", richtext.lines_box(lines)) for r, lines in lay.row_labels.items()]
    for res in lay.resonance:
        out += [(a.group.id, a.group.bbox()) for a in res.arrows]
        for g in res.group.children:
            line = g.children[0]
            out += [(f"{g.id}-{k}", Polyline([a, b], line.width).ink_bbox())
                    for k, (a, b) in enumerate(zip(line.points, line.points[1:]), 1)]
    return out


def check_scheme(lay: SchemeLayout) -> list[str]:
    """Problems as readable strings; empty when the scheme passes."""
    problems = []
    els = elements(lay)
    for i, (na, a) in enumerate(els):
        for nb, b in els[i + 1:]:
            if na.rsplit("-", 1)[0] == nb.rsplit("-", 1)[0] and na.startswith("bracket-"):
                continue  # one bracket's bar and lips meet at its corners
            if na.rsplit("-", 1)[0] == nb.rsplit("-", 1)[0] and na.startswith("conditions-"):
                continue  # one stack's lines sit at the measured pitch; their ink boxes may meet (H₂SO₄ (cat.) over Å)
            if na == nb:
                continue  # parts of one arrow (elements)
            if boxes_overlap(a, b):
                problems.append(f"{na} overlaps {nb}")
    for st in lay.steps:
        for side in ("above", "below"):
            for k, ln in enumerate(getattr(st, side), 1):
                ink = ln.ink()
                if ink[0] < st.tail[0] or ink[2] > st.head[0]:
                    problems.append(f"conditions-step-{st.n}-{side}-{k} ({ln.text!r}) is wider than its arrow")
    for n, p in lay.species.items():
        problems += check_labels(n, p.group, p.mol, p.drawer)
    return problems


def check_mechanism(lay: SchemeLayout) -> list[str]:
    """Problems with curved arrows and dots as readable strings (module docstring)."""
    parts = {n: species_parts(p.group, p.mol, p.offset) for n, p in lay.species.items()}
    problems = []
    sw = lay.preset.curved_arrow.stroke_width
    scheme_boxes = [(n, b) for n, b in elements(lay)
                    if not n.startswith(("species-", "plus-", "arrow-step-", "resonance-arrow-"))]
    arrow_lines = {g.id: arrow_parts(g) for g in [st.group for st in lay.steps]
                   + [a.group for res in lay.resonance for a in res.arrows]}
    pluses = [r.bbox() for r in lay.pluses]
    for k, a in enumerate(lay.curved):
        over = frozenset({f"arrow-step-{a.step}"}) if _touches_over(lay, a) else frozenset()
        ends = bracket_obstacles(lay, a.step)  # the step after a bracket: its ends, as the planner saw them
        problems += [f"{a.group.id} {c}" for c in clearance(a, parts | arrow_lines | ends,
                                                             [o for o in lay.curved[:k] if o.step == a.step],
                                                             pluses, lay.preset, over)]
        if a.square is not None and not a.shaped and (off := angle_deg(sub(a.c1, a.p0), a.square)) > TANGENT_OFF + 0.01:
            problems.append(f"{a.group.id} leaves its lone pair {off:.0f}° off square (at most {TANGENT_OFF:.0f}°): "
                            f"try tail_side or shape: tangent (overrides.arrows)")
        if a.head:  # its stroke may pass over a '+' (mech_basic), its head may not touch one (inbox 2026-12-16)
            ring = a.head + a.head[:1]
            for n, box in enumerate(pluses, 1):
                if any(segment_box_dist(p, q, box) < sw / 2 for p, q in zip(ring, ring[1:])):
                    problems.append(f"{a.group.id} head touches plus-{n} (try the other bow:)")
        for el, box in scheme_boxes:
            if el.startswith(f"bracket-step-{a.step - 1}-"):
                continue  # the step after a bracket reaches into it through a bar's middle (its ends: clearance above)
            if any(segment_box_dist(p, q, box) < sw / 2 for p, q in zip(a.polyline(), a.polyline()[1:])):
                problems.append(f"{a.group.id} crosses {el}")
    for sp, pt in parts.items():
        for k, (c, kind) in enumerate(pt.dots):
            atom_id = c.source.split(':', 1)[-1]
            what = f"{kind} on atom {atom_id} of {sp}"
            hit = next((src for a, b, hw, src in pt.bonds if seg_point_dist(c.center, a, b) < c.r + hw), None)
            if hit:
                problems.append(f"{what} overlaps a bond ({hit}){_unlabeled_hint(lay, sp, atom_id)}")
            for box, text, _ in pt.labels:
                if point_box_dist(c.center, box) < c.r:
                    problems.append(f"{what} overlaps the label {text!r}")
            if any(seg_point_dist(c.center, a, b) < c.r + hw for a, b, hw, _ in pt.charges):
                problems.append(f"{what} overlaps the charge")
            mate = pt.dots[k + 1][0] if kind == "lone pair" and k % 2 == 0 and k + 1 < len(pt.dots) else None
            if mate is not None:  # a bond running between the two dots of a pair
                hit = next((src for a, b, hw, src in pt.bonds if segment_distance(c.center, mate.center, a, b) < hw), None)
                if hit:
                    problems.append(f"{what} overlaps a bond ({hit})")
            for o, okind in pt.dots[k + 1:]:
                if math.dist(c.center, o.center) < c.r + o.r:
                    problems.append(f"{what} overlaps the {okind} on atom {o.source.split(':', 1)[-1]}")
    for sp, p in lay.species.items():
        if p.drawer is not None:
            problems += check_line_end_dots(sp, p.drawer)
    return list(dict.fromkeys(problems))


def _touches_over(lay: SchemeLayout, a) -> bool:
    """Whether the curved arrow starts or ends on a reagent drawn above its step's arrow."""
    st = next((s for s in lay.steps if s.n == a.step), None)
    if st is None:  # a resonance step: no reaction arrow
        return False
    maps = {x.map for n in st.over for x in lay.species[n].mol.atoms}
    return not maps.isdisjoint((*a.spec.source.atoms, *a.spec.target.atoms))


def _unlabeled_hint(lay, sp: str, atom_id: str) -> str:
    """For dots on a terminal carbon drawn without a label: how to label it. An internal one (an enolate's
    α-carbanion) can't take show_carbons (M5 r7 aldol: the hint led to that refusal), so no hint."""
    p = lay.species[sp]
    a = next((a for a in p.mol.atoms if a.id == atom_id), None)
    if a is None or (p.drawer and a.idx in p.drawer.labels) or p.mol.degree(a.idx) > 1:
        return ""
    return f"; the carbon has no label, so its dots sit on the bonds: add show_carbons: [{atom_id}] to {sp}"


def check_cycles(lay: CyclesLayout) -> list[str]:
    """Problems of a catalytic cycle or of interacting cycles: each species' label checks
    (label_checks.check_labels), every tail and branch still crowded after its tries (named
    `cycle` for a single cycle's key "", `cycle <name>` otherwise) and meshed cycles still crowding
    each other with their arrows grown."""
    out = [p for n, pl in lay.species.items() for p in check_labels(n, pl.group, pl.mol, pl.drawer)]
    for name, cyc in lay.cycles.items():
        what = f"cycle {name}" if name else "cycle"
        out += [f"{what} step {t.n}: {'entering' if t.side == 'in' else 'leaving'} tail {t.index} "
                f"({t.text or t.species}): {t.clash}; {_advice(t.clash)}" for t in cyc.tails if t.clash]
        out += _branch_problems(cyc, what)
    out += [f"cycles {a} and {b} still crowd each other with arrows {_BOOST_NOTE}; draw fewer or smaller "
            "species next to the meshed steps" for a, b in lay.crowded]
    return out


def _branch_problems(lay: CycleLayout, what: str) -> list[str]:
    """A branch still crowded after its turns and longer arrows (cycle._place_branch)."""
    return [f"{what} branch {b.index}: {b.clash}; give it an `angle` (degrees, as start_at) where there is room, "
            "or shorten its conditions" for b in lay.branches if b.clash]


_BOOST_NOTE = "grown as far as they go"


def _advice(clash: str) -> str:
    """check_cycles' suggestion for a crowded tail."""
    if clash.startswith("it joins"):
        return "use fewer tails on this step, or merge its text tails into one"
    return "shorten its text (tails never move the species)"
