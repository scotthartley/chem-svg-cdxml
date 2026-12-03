"""Transition states (style-spec.md §19; ts_x1.0): dashed partial bonds, the partial double bond's
dashed second line, ChemDraw's hydrogen bond, δ texts, ‡ and the brackets.

The CDXML gives every bond with its Display / Display2 / Order, including the hydrogen bond ChemDraw
keeps between two fragments directly in their <group> (load_cdxml reads fragments only). The SVG
gives the ink: each dash a filled polygon (assigned to its bond in the bond's frame), the hydrogen
bond one stroked path with a stroke-dasharray.
"""

from __future__ import annotations

import math
import re
import statistics

from lxml import etree

from .core import REF_DIR, Frame, load

TS_REFS = ["ts_x1.0"]


def _xy(s: str, off) -> tuple[float, float]:
    v = [float(t) for t in s.split()]
    return (v[0] + off[0], v[1] + off[1])


def cdxml_bonds(name: str, ref_dir=REF_DIR):
    """(nodes {id: (p, element, label)}, bonds [dict]) of every <n> and <b> in the file, in the SVG frame."""
    doc = load(name, ref_dir)
    root = etree.parse(str(ref_dir / f"{name}.cdxml"), etree.XMLParser(load_dtd=False, no_network=True)).getroot()
    nodes = {}
    for n in root.iter("n"):
        t = n.find("t")
        label = "".join(s.text or "" for s in t.iter("s")) if t is not None else None
        nodes[n.get("id")] = (_xy(n.get("p"), doc.offset), int(n.get("Element", "6")), label)
    bonds = [{"id": b.get("id"), "a": b.get("B"), "b": b.get("E"), "order": b.get("Order", "1"),
              "display": b.get("Display", ""), "display2": b.get("Display2", ""), "parent": b.getparent().tag}
             for b in root.iter("b")]
    return doc, root, nodes, bonds


def _frame(nodes, a, b) -> Frame:
    pa, pb = nodes[a][0], nodes[b][0]
    d = (pb[0] - pa[0], pb[1] - pa[1])
    L = math.hypot(*d)
    u = (d[0] / L, d[1] / L)
    return Frame(pa, u, (-u[1], u[0]), L)


def _polys_on(doc, fr: Frame, vmin: float, vmax: float):
    """(u0, u1) of each filled polygon lying along the bond's frame between v = vmin and vmax."""
    out = []
    for sh in doc.shapes:
        if sh.kind != "poly" or sh.curved:
            continue
        loc = [fr.local(p) for p in sh.pts]
        us, vs = [p[0] for p in loc], [p[1] for p in loc]
        if min(us) > -1.0 and max(us) < fr.L + 1.0 and min(vs) > vmin and max(vs) < vmax:
            # the centerline ends: a vertex on the centerline (a pointed or mitered end), else the
            # mean of the end's corners
            vc = (max(vs) + min(vs)) / 2

            def end(pick):
                near = [(u, v) for u, v in loc if abs(u - pick(us)) < 0.7]
                on = [u for u, v in near if abs(v - vc) < 0.05]
                return pick(on) if on else statistics.fmean(u for u, _ in near)
            out.append((round(end(min), 3), round(end(max), 3), round(vc, 3), loc))
    return sorted(out, key=lambda t: t[0])


def _segments(spans) -> dict:
    """Dash and gap lengths of a dashed line, and its segment count (dashes + gaps)."""
    dashes = [round(u1 - u0, 3) for u0, u1, *_ in spans]
    gaps = [round(b[0] - a[1], 3) for a, b in zip(spans, spans[1:])]
    span = spans[-1][1] - spans[0][0]
    return {"start": spans[0][0], "end": spans[-1][1], "span": round(span, 3), "dashes": dashes, "gaps": gaps,
            "segments": 2 * len(spans) - 1, "segment": round(span / (2 * len(spans) - 1), 3)}


def _dash_rule(lines: list[dict]) -> list[float]:
    """[lo, hi]: the t for which every line's count is the odd number nearest span / t (ts.dash_spans).
    A line of n segments allows t from span / (n + 1) to span / (n - 1) (no upper bound for n = 1)."""
    lo, hi = 0.0, math.inf
    for ln in lines:
        span, n = ln["span"], ln["segments"]
        lo, hi = max(lo, span / (n + 1)), min(hi, span / (n - 1) if n > 1 else math.inf)
    return [round(lo, 3), round(hi, 3)]


def ts_summary(name: str = "ts_x1.0", ref_dir=REF_DIR) -> dict:
    doc, root, nodes, bonds = cdxml_bonds(name, ref_dir)
    bl = float(root.get("BondLength"))
    spacing = bl * float(root.get("BondSpacing")) / 100
    half = max(0.5, float(root.get("LineWidth")) / 2 + 0.2)  # a centerline polygon's reach off the axis
    out = {"bond_length": bl, "partial": [], "partial_double": [], "hbond": [], "deltas": [], "daggers": [],
           "brackets": [], "dtd_notes": []}
    lines = []
    for b in bonds:
        fr = _frame(nodes, b["a"], b["b"])
        ends = [nodes[b["a"]][2] or "C", nodes[b["b"]][2] or "C"]
        row = {"bond": b["id"], "atoms": ends, "length": round(fr.L, 3), "per_bond_length": round(fr.L / bl, 3)}
        if b["display2"] == "DottedHydrogen":
            strokes = [s for s in doc.shapes if s.kind == "stroke" and len(s.pts) == 2
                       and all(abs(fr.local(p)[1]) < 0.3 and -0.5 < fr.local(p)[0] < fr.L + 0.5 for p in s.pts)]
            if not strokes:
                row["missing"] = "no straight stroke along it"
                out["hbond"].append(row)
                continue
            st = strokes[0]
            us = sorted(fr.local(p)[0] for p in st.pts)
            row.update({"display": b["display"], "parent": b["parent"], "stroke_width": round(st.width, 3),
                        "dash": _dasharray(ref_dir / f"{name}.svg"),
                        "end_from_a": round(us[0], 3), "end_from_b": round(fr.L - us[1], 3),
                        "path_starts_at": ends[0] if math.dist(st.pts[0], fr.o) < math.dist(st.pts[1], fr.o) else ends[1]})
            out["hbond"].append(row)
        elif b["display"] == "Dash":
            spans = _polys_on(doc, fr, -half, half)
            if not spans:
                continue
            row.update(_segments(spans))
            lines.append(row)
            out["partial"].append(row)
        elif b["order"] == "1.5" and b["display2"] == "Dash":
            main = _polys_on(doc, fr, -half, half)
            inner = [s for s in _polys_on(doc, fr, -2 * spacing - half, 2 * spacing + half) if abs(s[2]) > 2 * half]
            row.update({"main": [main[0][0], main[0][1]], "inner_v": round(statistics.fmean(s[2] for s in inner), 3),
                        "inner_v_per_length": round(abs(statistics.fmean(s[2] for s in inner)) / fr.L, 4),
                        "inner": _segments(inner)})
            lines.append(row["inner"])
            out["partial_double"].append(row)
    out["dash_rule"] = _dash_rule(lines)  # in pt; / HashSpacing below (1.3 at every style probe, style-spec.md §19)
    hs = float(root.get("HashSpacing"))
    out["dash_rule_per_hash_spacing"] = [round(v / hs, 4) for v in out["dash_rule"]]
    # δ and ‡ captions: their offsets from the nearest atom's ink and the right bracket
    brackets = [g for g in root.iter("graphic") if g.get("GraphicType") == "Bracket"]
    bars = []
    for g in brackets:
        x0, y0, x1, y1 = (float(v) for v in g.get("BoundingBox").split())
        top, bottom = sorted((y0, y1))
        bars.append({"x": x0 + doc.offset[0], "top": top + doc.offset[1], "bottom": bottom + doc.offset[1],
                     "side": "right" if y0 < y1 else "left", "lip_size": g.get("LipSize"),
                     "usage_tag": any(t.get("Name") == "bracketusage" for t in g.iter("objecttag"))})
    for br in bars:
        lips = [s for s in doc.shapes if s.kind == "stroke" and len(s.pts) == 2 and abs(s.pts[0][1] - s.pts[1][1]) < 1e-6
                and min(abs(s.pts[0][1] - br["top"]), abs(s.pts[0][1] - br["bottom"])) < 0.05
                and min(abs(p[0] - br["x"]) for p in s.pts) < 0.05]
        lip = max(abs(s.pts[0][0] - s.pts[1][0]) for s in lips) if lips else None
        br.update({"height": round(br["bottom"] - br["top"], 3), "lip": round(lip, 3) if lip else None,
                   "lip_per_height": round(lip / (br["bottom"] - br["top"]), 4) if lip else None})
        out["brackets"].append(br)
    for t in root.iter("t"):
        if t.getparent().tag == "n":
            continue
        text = "".join(s.text or "" for s in t.iter("s"))
        p = _xy(t.get("p"), doc.offset)
        size = float(next(t.iter("s")).get("size"))
        if text.startswith("δ"):
            near = min((n for n in nodes.values() if n[2]), key=lambda n: math.dist(n[0], p))
            out["deltas"].append({"text": text, "size": size, "label": near[2],
                                  "origin_from_atom": [round(p[0] - near[0][0], 2), round(p[1] - near[0][1], 2)]})
        elif text == "‡":
            right = min((b for b in bars if b["side"] == "right"), key=lambda b: math.dist((b["x"], b["top"]), p))
            out["daggers"].append({"size": size, "dx_from_bar": round(p[0] - right["x"], 2),
                                   "baseline_below_top": round(p[1] - right["top"], 2)})
    groups = [g for g in root.iter("bracketedgroup")]
    out["bracketed_groups"] = [{"objects": len(g.get("BracketedObjectIDs").split()),
                                "attachments": len(g.findall("bracketattachment"))} for g in groups]
    out["dtd_notes"] = [f"bond {b['id']} ({b['display2'] or b['display']}) is a child of <{b['parent']}>"
                        for b in bonds if b["parent"] != "fragment"]
    return out


def _dasharray(svg_path) -> float | None:
    """The hydrogen bond's stroke-dasharray in pt (its path's matrix scale applied)."""
    text = svg_path.read_text()
    m = re.search(r'matrix\(([\d.]+)[^)]*\)" stroke-dasharray="([\d.]+)"', text) or \
        re.search(r'matrix\(([\d.]+)[^"]*"[^>]*stroke-dasharray="([\d.]+)"', text)
    return round(float(m.group(1)) * float(m.group(2)), 3) if m else None
