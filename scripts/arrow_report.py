"""Curved-arrow report: the shape and clearances of every curved arrow the planner draws.

For every spec under examples/ and tests/specs/ with curved arrows, one line per arrow:
- tail kind (lp, electron, bond) and target kind (atom, bond, plus);
- chord ÷ bond_length, loop (chord < 1 bond) or not;
- exit: degrees off square (the pair's or electron's direction, a source bond's normal);
- land: degrees off square (a bond target: off its normal; an atom target: off the line to its center);
- C or S, the bow side, bending energy (∫κ² ds × chord), tightest radius ÷ bond_length, total turning,
  stroke length ÷ chord;
- the stroke's smallest clearance from each obstacle class (bonds, reaction arrows, labels, dots,
  other curved arrows of the step, plus signs), in pt of ink gap, leaving out the stroke within
  head_length of each end and the bonds the arrow may cross (MechArrow.crosses); a shortfall is a
  clearance under the class's margin (bonds, reaction arrows, plus signs, arrows: margin_width;
  labels: 2 × margin_width; dots: mechanism.DOT_CLEAR × margin_width);
- the validator's problems for the arrow (geometry_checks.check_mechanism).

Then a summary: lone-pair exits over 30° off square, kinks (tightest radius under 0.17 bond) and
detours (stroke over 1.6 × chord), both loops exempt, shortfalls per class, C / S counts.

--json OUT writes every arrow's record; --compare BASE.json lists the arrows whose family (C / S,
loop), bow side or tail kind changed against an earlier --json, and those whose stroke moved.

Usage: uv run python scripts/arrow_report.py [--json OUT] [--compare BASE.json] [--quiet] [specs...]
"""

from __future__ import annotations

import argparse
import contextlib
import io
import json
import math
import multiprocessing
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))

from validate import checked_layout  # noqa: E402

from chem_svg_cdxml.geometry import (angle_deg, box_center, dot, length, perp, seg_point_dist,  # noqa: E402
                                     segment_box_dist, segment_distance, sub, unit)
from chem_svg_cdxml.mechanism import DOT_CLEAR, curve_shape, miss, stroke_length  # noqa: E402
from chem_svg_cdxml.parts import arrow_parts, segments, species_parts  # noqa: E402

CLASSES = ("bond", "rxn", "label", "dot", "arrow", "plus")
KINK = 0.17
DETOUR = 1.6
LP_OFF = 30.0


def spec_paths(names: list[str]) -> list[Path]:
    if names:
        return [Path(n).resolve() for n in names]
    out = []
    for d in ("examples", "tests/specs"):
        for p in sorted((REPO / d).rglob("*.yaml")):
            if "arrows:" in p.read_text() and p.name != "prompts.yaml":
                out.append(p)
    return out


def _crossed(arrow, c, d) -> bool:
    if length(sub(d, c)) < 1e-9:
        return False
    for a, b in arrow.crosses:
        u, L = unit(sub(b, a)), length(sub(b, a))
        if abs(dot(unit(sub(d, c)), u)) > 0.999 and abs(dot(sub(c, a), perp(u))) < 0.3 * L \
                and all(-0.01 <= dot(sub(q, a), u) <= L + 0.01 for q in (c, d)):
            return True
    return False


def record(lay, a, k: int, step_arrows: list, problems: list[str]) -> dict:
    P = lay.preset
    L, ca, margin = P.lengths.bond_length, P.curved_arrow, P.lengths.margin_width
    sw = ca.stroke_width
    chord = length(sub(a.p3, a.p0))
    tight, turn, energy, loops = curve_shape(a.p0, a.c1, a.c2, a.p3)
    exit_off = angle_deg(sub(a.c1, a.p0), a.exit_dir) if a.exit_dir is not None else None
    t_end = unit(sub(a.p3, a.c2))
    if a.target[0] == "bond":
        _, b0, b1 = a.target
        n = perp(unit(sub(b1, b0)))
        mid = ((b0[0] + b1[0]) / 2, (b0[1] + b1[1]) / 2)
        into = n if dot(n, sub(mid, a.tip)) > 0 else (-n[0], -n[1])
        land_off, tkind = angle_deg(t_end, into), "bond"
    else:
        land_off = miss(a)
        tkind = "plus" if a.target_atom is None else "atom"
    # stroke away from its ends
    pts = [q for q in a.polyline() if length(sub(q, a.p0)) >= ca.head_length and length(sub(q, a.p3)) >= ca.head_length]
    stroke = segments(pts)
    clear = {c: math.inf for c in CLASSES}
    parts = {n: species_parts(p.group, p.mol, p.offset) for n, p in lay.species.items()}
    rxn = [arrow_parts(g) for g in [st.group for st in lay.steps] + [r.group for res in lay.resonance for r in res.arrows]]
    for pt in parts.values():
        for c, d, hw, _ in pt.bonds:
            if _crossed(a, c, d):
                continue
            for p, q in stroke:
                clear["bond"] = min(clear["bond"], segment_distance(p, q, c, d) - hw - sw / 2)
        for box, _, _ in pt.labels:
            for p, q in stroke:
                clear["label"] = min(clear["label"], segment_box_dist(p, q, box) - sw / 2)
        for circ, _ in pt.dots:
            for p, q in stroke:
                clear["dot"] = min(clear["dot"], seg_point_dist(circ.center, p, q) - circ.r - sw / 2)
    for pt in rxn:
        for c, d, hw, _ in pt.bonds:
            for p, q in stroke:
                clear["rxn"] = min(clear["rxn"], segment_distance(p, q, c, d) - hw - sw / 2)
    for o in step_arrows:
        if o is a:
            continue
        for c, d in segments(o.polyline()) + segments(o.head, True):
            for p, q in stroke:
                clear["arrow"] = min(clear["arrow"], segment_distance(p, q, c, d) - sw)
    for plus in lay.pluses:
        box = plus.bbox()
        for p, q in stroke:
            clear["plus"] = min(clear["plus"], segment_box_dist(p, q, box) - sw / 2)
    need = {"bond": margin, "rxn": margin, "label": 2 * margin, "dot": DOT_CLEAR * margin, "arrow": margin, "plus": margin}
    short = {c: round(clear[c], 2) for c in CLASSES if clear[c] < need[c] - 1e-6}
    return {
        "id": f"{a.step}.{a.index}", "type": a.spec.type, "tail": a.tail_source, "target": tkind,
        "chord": round(chord / L, 3), "loop": chord < L,
        "exit": None if exit_off is None else round(exit_off, 1), "land": round(land_off, 1),
        "s": a.s_shape, "bow": a.bow, "energy": round(energy, 2), "radius": round(tight / L, 3),
        "turn": round(turn, 1), "len": round(stroke_length(a) / max(chord, 1e-9), 3), "self_cross": loops,
        "clear": {c: (None if math.isinf(v) else round(v, 2)) for c, v in clear.items()}, "short": short,
        "problems": [p for p in problems if f"{a.group.id} " in p],
        "geom": [round(v, 2) for v in (*a.p0, *a.c1, *a.c2, *a.p3)],
    }


def report_one(path: Path) -> tuple[str, list[dict] | str]:
    rel = str(path.relative_to(REPO)) if path.is_relative_to(REPO) else str(path)
    with contextlib.redirect_stdout(io.StringIO()):
        problems, _, lay = checked_layout(path)
    if lay is None:
        return rel, f"no layout: {problems[:1]}"
    out = []
    for k, a in enumerate(lay.curved):
        same = [o for o in lay.curved if o.step == a.step]
        out.append(record(lay, a, k, same, problems))
    return rel, out


def line(r: dict) -> str:
    ex = "  -  " if r["exit"] is None else f"{r['exit']:5.1f}"
    shape = ("S" if r["s"] else "C") + ("·loop" if r["loop"] else "     ")
    short = " ".join(f"{c}{v:+.2f}" for c, v in r["short"].items())
    probs = f"  !{len(r['problems'])}" if r["problems"] else ""
    return (f"  {r['id']:>5} {r['type'][:4]:4} {r['tail']:8}->{r['target']:4} chord {r['chord']:5.2f} "
            f"exit {ex} land {r['land']:5.1f} {shape} {r['bow']:5} E {r['energy']:6.2f} "
            f"R {r['radius']:5.2f} turn {r['turn']:5.1f} len {r['len']:4.2f}  {short}{probs}")


def summary(data: dict) -> list[str]:
    arrows = [r for rs in data.values() if isinstance(rs, list) for r in rs]
    lp_off = [r for r in arrows if r["tail"] == "lp" and r["exit"] is not None and r["exit"] > LP_OFF + 0.01]
    kinks = [r for r in arrows if not r["loop"] and r["radius"] < KINK - 1e-6]  # a loop's tightest radius is ChemDraw's
    detours = [r for r in arrows if not r["loop"] and r["len"] > DETOUR]
    shorts = {c: sum(1 for r in arrows if c in r["short"]) for c in CLASSES}
    probs = sum(1 for r in arrows if r["problems"])
    s = sum(1 for r in arrows if r["s"])
    return [f"arrows {len(arrows)}: C {len(arrows) - s}, S {s}, loops {sum(r['loop'] for r in arrows)}",
            f"lone-pair exits over {LP_OFF:.0f}°: {len(lp_off)}; kinks (R < {KINK} bond, loops exempt): {len(kinks)}; "
            f"detours (len > {DETOUR} chord): {len(detours)}; self-crossing: {sum(r['self_cross'] for r in arrows)}",
            "clearance shortfalls: " + ", ".join(f"{c} {n}" for c, n in shorts.items()),
            f"arrows with validator problems: {probs}",
            f"mean exit off square {sum(r['exit'] or 0 for r in arrows) / max(len(arrows), 1):.1f}°, "
            f"mean energy {sum(r['energy'] for r in arrows) / max(len(arrows), 1):.2f}"]


def compare(base: dict, new: dict) -> list[str]:
    out = []
    for spec, rs in new.items():
        old = {r["id"]: r for r in base.get(spec, [])} if isinstance(base.get(spec), list) else {}
        if not isinstance(rs, list):
            continue
        for r in rs:
            o = old.get(r["id"])
            if o is None:
                out.append(f"{spec} {r['id']}: new")
                continue
            what = []
            for key, name in (("s", "S"), ("loop", "loop"), ("bow", "bow"), ("tail", "tail")):
                if o[key] != r[key]:
                    what.append(f"{name} {o[key]} -> {r[key]}")
            moved = max(abs(x - y) for x, y in zip(o["geom"], r["geom"]))
            if moved > 0.05:
                what.append(f"moved {moved:.1f} pt; exit {o['exit']} -> {r['exit']}, E {o['energy']} -> {r['energy']}")
            if what:
                out.append(f"{spec} {r['id']}: " + "; ".join(what))
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("specs", nargs="*")
    ap.add_argument("--json")
    ap.add_argument("--compare")
    ap.add_argument("--quiet", action="store_true", help="summary only")
    ap.add_argument("-j", type=int, default=0)
    args = ap.parse_args()
    paths = spec_paths(args.specs)
    with multiprocessing.Pool(args.j or None) as pool:
        data = dict(pool.map(report_one, paths))
    for spec, rs in data.items():
        if args.quiet:
            continue
        print(spec)
        if isinstance(rs, str):
            print("  " + rs)
            continue
        for r in rs:
            print(line(r))
            for p in r["problems"]:
                print(f"        {p}")
    print("\n".join(summary(data)))
    if args.json:
        Path(args.json).parent.mkdir(parents=True, exist_ok=True)
        Path(args.json).write_text(json.dumps(data, indent=1))
    if args.compare:
        changed = compare(json.loads(Path(args.compare).read_text()), data)
        print(f"\nchanged against {args.compare}: {len(changed)}")
        print("\n".join(changed))
    return 0


if __name__ == "__main__":
    sys.exit(main())
