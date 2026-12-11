"""The curved-arrow planner's constraints, checked on every curved arrow of every example and test spec
(mechanism.py's model; style-spec.md §4.2). The case tests in test_mechanism.py keep the user's decisions;
these keep the rules every arrow follows, whatever the drawing."""

from pathlib import Path

import pytest
import layouts

from chem_svg_cdxml.geometry import add, angle_deg, length, mul, point_box_dist, sub, unit
from chem_svg_cdxml.arrow_fit import (MIN_STROKE, TANGENT_MAX_LENGTH, TANGENT_MIN_RADIUS, TANGENT_MIN_TURN, TANGENT_OFF, aims,
                                      curve_shape, stroke_length, stroke_shown)
from chem_svg_cdxml.mechanism import FARTHER, LOOP_MIN_RADIUS

REPO = Path(__file__).resolve().parents[1]
SPECS = [p for d in ("examples", "tests/specs") for p in sorted((REPO / d).rglob("*.yaml"))
         if p.name != "prompts.yaml" and "arrows:" in p.read_text()]

# Known shortfalls, each the start of a validator problem (user review 2026-12-11, stage 2). A fix fails the
# test until its line goes.
KNOWN = {
    # the N=O -> O loop keeps 1.14 pt from the ring's charge (margin 1.28); on the other side the lp(4) hook
    # would cross it: at x0.8 the bracket is crowded (lessons 2026-10-29)
    "m4_snar_x0.8": ["geometry: curved-arrow-step-2-2 passes 1.14 pt from a charge in sigma_b"],
    # the fishhook to the plus sign passes toluene's other H 1.7 pt off (at least 3.2), as in stage 1
    "m4_carbene_x1.0": ["geometry: curved-arrow-step-3-1 passes 1.70 pt from the toluene label 'H'"],
}


@pytest.mark.parametrize("path", SPECS, ids=[p.stem for p in SPECS])
def test_every_curved_arrow_keeps_the_rules(path):
    problems = layouts.problems(path)
    known = KNOWN.get(path.stem, [])
    assert sorted(p for p in problems if not any(p.startswith(k) for k in known)) == []
    assert all(any(p.startswith(k) for p in problems) for k in known), f"fixed: drop {known} from KNOWN"
    lay = layouts.scheme(path)
    if not lay.curved:
        return
    pr = lay.preset
    L, ca, r = pr.lengths.bond_length, pr.curved_arrow, pr.lone_pair.dot_radius
    bad = []
    for a in lay.curved:
        name = f"{a.step}.{a.index}"
        chord = length(sub(a.p3, a.p0))
        tight, turn, _, crossed = curve_shape(a.p0, a.c1, a.c2, a.p3)
        if crossed:
            bad.append(f"{name} crosses itself")
        if turn < TANGENT_MIN_TURN:
            bad.append(f"{name} turns {turn:.0f}° (at least {TANGENT_MIN_TURN:.0f}°)")
        if chord < L:  # a loop: ChemDraw's bends at 0.078 chord
            if tight < LOOP_MIN_RADIUS * chord - 1e-6:
                bad.append(f"{name}: a loop kinks ({tight / chord:.3f} chord)")
        else:
            if tight < TANGENT_MIN_RADIUS * L - 1e-6:
                bad.append(f"{name} kinks ({tight / L:.3f} bond)")
            if stroke_length(a) > TANGENT_MAX_LENGTH * chord + 1e-6:
                bad.append(f"{name} detours ({stroke_length(a) / chord:.2f} × chord)")
        if not aims(a, r):
            bad.append(f"{name} doesn't aim at its target")
        if stroke_shown(a) < MIN_STROKE * ca.head_length - 1e-6:
            bad.append(f"{name} shows {stroke_shown(a):.1f} pt of stroke")
        if a.exit_dir is not None and not a.shaped:
            off = angle_deg(sub(a.c1, a.p0), a.exit_dir)
            if a.tail_source == "bond" and off >= 90.0:  # it starts out pointing away (user review 2026-12-11)
                bad.append(f"{name} leaves toward its own bond ({off:.0f}°)")
            if a.tail_source != "bond" and off > TANGENT_OFF + 0.01:
                bad.append(f"{name} leaves its {a.tail_source} {off:.0f}° off square")
        if a.target[0] == "box":  # the tip keeps head_gap from the element ink and the atom's dots (clear_along)
            tip = add(a.p3, mul(unit(sub(a.p3, a.c2)), ca.head_inset))  # on the axis: a fishhook's sits aside
            d = min([point_box_dist(tip, a.target[1])] + [length(sub(tip, q)) - r for q in a.target_dots])
            if not ca.head_gap - 0.01 <= d <= ca.head_gap + max(FARTHER) + 0.01:
                bad.append(f"{name} stops {d:.2f} pt from its target (head_gap {ca.head_gap})")
    assert bad == []
