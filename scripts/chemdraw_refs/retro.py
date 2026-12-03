"""Retrosynthetic (⇒) and no-reaction arrows (style-spec.md §3.8; arrows_retro_x1.0).

ChemDraw draws a retrosynthetic arrow (<arrow ArrowheadType="Angle">) as stroked segments: two
shafts parallel to Tail3D -> Head3D and a chevron (two arms meeting at Head3D, plus a short leg
from each arm's end back along it to its shaft's end). A no-reaction arrow (<arrow NoGo="Cross" |
"Hash">) is the ordinary filled shaft and head (§3.1) with a mark of filled bars round Center3D.

retro_summary(name or Doc) measures every such arrow in the frame of Tail3D -> Head3D (u along it
from Tail3D, v across it, positive to the right of travel: down for a left-to-right arrow):
- retro: shaft centers v, widths, butt (u at Tail3D) and end (back from the tip), spacing; the
  chevron's stroke width, tip (u from the tip, v), each arm's reach back and out, whether each
  shaft ends on its arm (distance from the arm's line), and the inner legs.
- no_reaction: the shaft and head as measure() reads them (_arrow_entry), and per mark bar its
  center line ends (midpoints of the short sides) relative to Center3D, angle (degrees
  counterclockwise on screen from the direction of travel), width (between the long sides) and
  end-cut skew (the short side's angle off the perpendicular); then for a cross its center and
  half extents along and across the axis, for a hash the two bars' separation along the axis,
  their height and run, and the mark's center; and the mark's ink reach across the axis.
- cdxml: the <arrow>'s head attributes and its BoundingBox relative to Tail3D, Head3D and the
  axis (pad beyond the tail, the tip and across the axis), and its <graphic>'s ArrowType.

Our own drawings load through core.load_rendered (a group id with "retro" keeps each stroked
segment, as ChemDraw's), so tests/test_retro_vs_chemdraw.py measures both with this code.
"""

from __future__ import annotations

import math
import statistics

from lxml import etree

from chem_svg_cdxml.geometry import dot, length, mul, sub, unit

from .core import REF_DIR, Doc, load
from .measurements import _arrow_entry, _r

RETRO_REFS = ["arrows_retro_x1.0"]
_PARSER = etree.XMLParser(load_dtd=False, no_network=True)


def _frame(arr):
    tail, head = arr["tail"], arr["head"]
    u = unit(sub(head, tail))
    n = (-u[1], u[0])
    return tail, head, u, n, length(sub(head, tail))


def _loc(p, origin, u, n):
    d = sub(p, origin)
    return (dot(d, u), dot(d, n))


def arrow_kind(arr) -> str | None:
    a = arr["attrs"]
    if a.get("ArrowheadType") == "Angle":
        return "retro"
    if a.get("NoGo"):
        return f"no_reaction_{a['NoGo'].lower()}"
    return None


def _retro_entry(doc: Doc, arr) -> dict:
    tail, head, u, n, L = _frame(arr)
    k = max(1.0, float(doc.settings.get("LineWidth") or 0.6) / 0.6)  # the windows grow with HeadSize x LineWidth
    segs = []
    for sh in doc.shapes:
        if sh.kind != "stroke" or sh.curved or len(sh.pts) != 2:
            continue
        p, q = (_loc(x, tail, u, n) for x in sh.pts)
        if all(-1 < x[0] < L + 1 and abs(x[1]) < 12 * k for x in (p, q)):
            segs.append((p, q, sh.width))
    shafts = [(p, q, w) for p, q, w in segs if abs(p[1] - q[1]) < 0.01 and abs(p[0] - q[0]) > 3]
    chevron = [(p, q, w) for p, q, w in segs if (p, q, w) not in shafts]
    rec = {"kind": "retro", "length": L}
    if len(shafts) != 2 or not chevron:
        rec["error"] = f"{len(shafts)} shafts, {len(chevron)} chevron segments"
        return rec
    shafts.sort(key=lambda s: s[0][1])
    rec["shafts"] = [{"v": p[1], "width": w, "butt_u": min(p[0], q[0]), "end_from_tip": L - max(p[0], q[0])}
                     for p, q, w in shafts]
    rec["spacing"] = shafts[1][0][1] - shafts[0][0][1]
    rec["center_v"] = (shafts[1][0][1] + shafts[0][0][1]) / 2
    tip = max((x for p, q, _ in chevron for x in (p, q)), key=lambda x: x[0])
    arms, legs = [], []
    for p, q, w in chevron:
        if length(sub(p, tip)) < 0.01 or length(sub(q, tip)) < 0.01:
            end = q if length(sub(p, tip)) < 0.01 else p
            arms.append((end, w))
        else:
            legs.append((p, q, w))
    arms.sort(key=lambda a: a[0][1])
    rec["chevron_width"] = statistics.median([w for _, _, w in chevron])
    rec["tip"] = {"u_from_head": tip[0] - L, "v": tip[1]}
    rec["arms"] = [{"back": tip[0] - e[0], "out": abs(e[1] - tip[1]), "side": "left" if e[1] < tip[1] else "right",
                    "angle_from_axis_deg": math.degrees(math.atan2(abs(e[1] - tip[1]), tip[0] - e[0]))}
                   for e, _ in arms]
    on_arm = []
    for (p, q, _), (e, _) in zip(shafts, arms):  # both sorted by v: the left shaft with the left arm
        end = p if p[0] > q[0] else q
        d = unit(sub(e, tip))
        off = sub(end, tip)
        on_arm.append(abs(off[0] * d[1] - off[1] * d[0]))
    rec["shaft_end_off_arm_line"] = on_arm
    rec["legs"] = [{"from": p, "to": q} for p, q, _ in legs]
    rec["legs_on_arms"] = all(
        min(abs(sub(x, tip)[0] * unit(sub(e, tip))[1] - sub(x, tip)[1] * unit(sub(e, tip))[0]) for e, _ in arms) < 0.01
        for p, q, _ in legs for x in (p, q))
    return rec


def _bar(pts, c, u, n) -> dict:
    """One filled four-corner bar relative to the mark center c."""
    loc = [_loc(p, c, u, n) for p in pts]
    edges = [(loc[k], loc[(k + 1) % 4]) for k in range(4)]
    edges.sort(key=lambda e: length(sub(e[1], e[0])))
    short = edges[:2]
    ends = sorted((mul((e[0][0] + e[1][0], e[0][1] + e[1][1]), 0.5) for e in short), key=lambda m: m[1])
    a, b = ends[1], ends[0]  # center line from its lower end (larger v: below on screen) to its upper
    d = unit(sub(b, a))
    long_edge = edges[3]
    width = abs(sub(long_edge[0], a)[0] * d[1] - sub(long_edge[0], a)[1] * d[0]) * 2
    cut = unit(sub(short[0][1], short[0][0]))
    skew = math.degrees(math.asin(min(1.0, abs(dot(cut, d)))))
    return {"from": a, "to": b, "angle_deg": math.degrees(math.atan2(-(b[1] - a[1]), b[0] - a[0])),
            "width": width, "end_cut_skew_deg": skew, "center": mul(add2(a, b), 0.5),
            "reach_v": max(abs(v) for _, v in loc), "reach_u": max(abs(x) for x, _ in loc)}


def add2(a, b):
    return (a[0] + b[0], a[1] + b[1])


def _no_reaction_entry(doc: Doc, arr, kind: str) -> dict:
    tail, head, u, n, L = _frame(arr)
    c = mul(add2(tail, head), 0.5)
    k = max(1.0, float(doc.settings.get("LineWidth") or 0.6) / 0.6)
    rec = {"kind": kind, "length": L}
    bars = []
    for sh in doc.shapes:
        if sh.kind != "poly" or sh.curved or len(sh.pts) != 4:
            continue
        loc = [_loc(p, c, u, n) for p in sh.pts]
        us, vs = [x for x, _ in loc], [v for _, v in loc]
        if max(abs(x) for x in us) < 8 * k and max(abs(v) for v in vs) < 8 * k and max(vs) - min(vs) > 2 * k:
            bars.append(_bar(sh.pts, c, u, n))
    entry = _arrow_entry(doc, arr)
    rec["head"] = next(iter(entry["heads"].values()), None)
    rec["shaft"] = entry.get("shaft")
    if len(bars) != 2:
        rec["error"] = f"{len(bars)} mark bars"
        return rec
    bars.sort(key=lambda b: b["center"][0])
    rec["bars"] = bars
    rec["mark_reach_v"] = max(b["reach_v"] for b in bars)
    rec["mark_reach_u"] = max(b["reach_u"] for b in bars)
    if kind == "no_reaction_cross":
        rec["center"] = mul(add2(bars[0]["center"], bars[1]["center"]), 0.5)
        rec["half_extent_u"] = [abs(b["to"][0] - b["from"][0]) / 2 for b in bars]
        rec["half_extent_v"] = [abs(b["to"][1] - b["from"][1]) / 2 for b in bars]
    else:
        rec["center"] = mul(add2(bars[0]["center"], bars[1]["center"]), 0.5)
        rec["separation_u"] = bars[1]["center"][0] - bars[0]["center"][0]
        rec["height"] = [abs(b["to"][1] - b["from"][1]) for b in bars]
        rec["run"] = [b["to"][0] - b["from"][0] for b in bars]
    return rec


def cdxml_conventions(name: str, ref_dir=REF_DIR) -> list[dict]:
    """Each retro / no-reaction <arrow>'s attributes, its BoundingBox against Tail3D, Head3D and
    the axis, and its <graphic>'s, in file order."""
    root = etree.parse(str(ref_dir / f"{name}.cdxml"), _PARSER).getroot()
    graphics = {g.get("SupersededBy"): g for g in root.iter("graphic") if g.get("SupersededBy")}
    out = []
    for a in root.iter("arrow"):
        if a.get("ArrowheadType") != "Angle" and not a.get("NoGo"):
            continue
        hx, hy = (float(v) for v in a.get("Head3D").split()[:2])
        tx, ty = (float(v) for v in a.get("Tail3D").split()[:2])
        x0, y0, x1, y1 = (float(v) for v in a.get("BoundingBox").split())
        g = graphics.get(a.get("id"))
        out.append({
            "attrs": {k: a.get(k) for k in ("FillType", "ArrowheadHead", "ArrowheadTail", "ArrowheadType", "HeadSize",
                                             "ArrowheadCenterSize", "ArrowheadWidth", "ArrowShaftSpacing", "NoGo")
                      if a.get(k) is not None},
            "center3d_minus_midpoint": [round(float(c) - (h + t) / 2, 3) for c, h, t in
                                        zip(a.get("Center3D").split()[:2], (hx, hy), (tx, ty))],
            "box_pad_tail": round(min(hx, tx) - x0, 2), "box_pad_tip": round(x1 - max(hx, tx), 2),
            "box_above_axis": round(ty - y0, 2), "box_below_axis": round(y1 - ty, 2),
            "graphic": {k: g.get(k) for k in ("GraphicType", "ArrowType", "HeadSize")} if g is not None else None,
            "graphic_box_is_head_then_tail": g is not None and [float(v) for v in g.get("BoundingBox").split()] == [hx, hy, tx, ty],
        })
    return out


def retro_summary(name: str | Doc) -> dict:
    """Every retro and no-reaction arrow of one reference (module docstring), top to bottom, with
    each size as a multiple of HeadSize x LineWidth / 100 (the CDXML head size in pt)."""
    doc = load(name) if isinstance(name, str) else name
    lw = float(doc.settings.get("LineWidth") or 0.6)
    recs = []
    for arr in sorted(doc.arrows, key=lambda a: (round(a["tail"][1], 0), a["tail"][0])):
        kind = arrow_kind(arr)
        if kind is None:
            continue
        rec = _retro_entry(doc, arr) if kind == "retro" else _no_reaction_entry(doc, arr, kind)
        size = int(arr["attrs"]["HeadSize"]) * lw / 100
        rec["HeadSize"] = arr["attrs"]["HeadSize"]
        rec["head_size_pt"] = size
        if kind == "retro" and "spacing" in rec:
            rec["spacing_per_head_size"] = rec["spacing"] / size
            rec["arm_out_per_head_size"] = statistics.fmean(a["out"] for a in rec["arms"]) / size
        elif "bars" in rec:
            ext = rec["half_extent_v"] if kind == "no_reaction_cross" else [h / 2 for h in rec["height"]]
            rec["mark_size_per_head_size"] = 2 * statistics.fmean(ext) / size
        recs.append(rec)
    out = {"arrows": recs}
    if isinstance(name, str):
        out["cdxml"] = cdxml_conventions(name)
    return _r(out)
