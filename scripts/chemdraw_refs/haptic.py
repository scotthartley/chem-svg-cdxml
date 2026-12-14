"""Haptic complexes and aromatic circles (style-spec.md §21; haptic_x1.0, aromatic_x1.0).

aromatic_x1.0: benzene, Cp and naphthalene with a circle in each ring (an Oval <graphic>; Cp's is an
Orbital, white-filled). haptic_x1.0: an η²-propene Pd, an η³-allyl Pd, ferrocene, a CpM half-sandwich
and an (η⁶-benzene)M(CO)₃ (the user typed Co), each η line a bond from a carbon node the user placed
at the C=C, the arc or the ring centroid (no MultiAttachment node), the η⁵ / η⁶ rings flattened in
perspective with Bold and Wedge front bonds and an Oval ellipse, the η³ mark an <arrow> with no head.

Positions were placed by hand (the user, 2026-12-11: "center things that should be centered"), so
each item is reported both as drawn and against the geometric center it stands for. The ink (stroke
widths, the front bonds' polygons, the arc) comes from the SVG.
"""

from __future__ import annotations

import math
import re
import statistics

from lxml import etree

from .core import REF_DIR, load

HAPTIC_REFS = ["haptic_x1.0", "aromatic_x1.0"]
_ELLIPSE = re.compile(r"M ([\d.]+),([\d.]+) A ([\d.]+),([\d.]+) 0 1 1 ([\d.]+),([\d.]+)")


def _r(v, n=3):
    return round(v, n)


def _xy(s: str) -> tuple[float, float]:
    v = [float(t) for t in s.split()]
    return (v[0], v[1])


def _root(name, ref_dir):
    return etree.parse(str(ref_dir / f"{name}.cdxml"), etree.XMLParser(load_dtd=False, no_network=True)).getroot()


def _graph(frag):
    """(nodes {id: (p, element, label)}, bonds [(id, a, b, order, display)]) of one fragment's own atoms."""
    nodes = {}
    for n in frag.findall("n"):
        t = n.find("t")
        label = "".join(s.text or "" for s in t.iter("s")) if t is not None else None
        nodes[n.get("id")] = (_xy(n.get("p")), int(n.get("Element", "6")), label)
    bonds = [(b.get("id"), b.get("B"), b.get("E"), b.get("Order", "1"), b.get("Display", "")) for b in frag.findall("b")]
    return nodes, bonds


def _cycle(nodes, bonds):
    """The ring's node ids in order (a fragment that is one ring)."""
    adj = {}
    for _, a, b, *_ in bonds:
        adj.setdefault(a, []).append(b)
        adj.setdefault(b, []).append(a)
    start = next(iter(adj))
    out, prev = [start], None
    while True:
        nxt = next(w for w in adj[out[-1]] if w != prev and (len(out) < 2 or w != out[-2]))
        if nxt == start:
            return out
        prev = out[-1]
        out.append(nxt)


def _ovals(frag):
    out = []
    for g in frag.iter("graphic"):
        if g.get("GraphicType") not in ("Oval", "Orbital"):
            continue
        c = _xy(g.get("Center3D").rsplit(" ", 1)[0])
        a = _xy(g.get("MajorAxisEnd3D").rsplit(" ", 1)[0])
        b = _xy(g.get("MinorAxisEnd3D").rsplit(" ", 1)[0])
        out.append({"type": g.get("GraphicType"), "oval_type": g.get("OvalType") or "", "center": c,
                    "a": math.dist(c, a), "b": math.dist(c, b), "id": g.get("id")})
    return out


def _svg_ellipses(name, ref_dir):
    """(center, rx, ry, stroke width) of each stroked ellipse in the SVG, in CDXML coordinates."""
    out = []
    for el in etree.parse(str(ref_dir / f"{name}.svg")).getroot().iter("{http://www.w3.org/2000/svg}path"):
        m = _ELLIPSE.search(el.get("d"))
        if not m or el.get("fill") != "none":
            continue
        k = float(re.search(r"matrix\(([\d.]+)", el.get("transform")).group(1))
        x0, y0, rx, ry, x1, _ = (float(v) * k for v in m.groups())
        out.append({"center": ((x0 + x1) / 2, y0), "rx": rx, "ry": ry, "stroke": float(el.get("stroke-width")) * k})
    return out


def _inradius(n: int, bl: float) -> float:
    return bl / (2 * math.tan(math.pi / n))


def aromatic_summary(name="aromatic_x1.0", ref_dir=REF_DIR) -> dict:
    root = _root(name, ref_dir)
    bl = float(root.get("BondLength"))
    svg = _svg_ellipses(name, ref_dir)
    rings = []
    for frag in root.iter("fragment"):
        nodes, bonds = _graph(frag)
        if not bonds:
            continue
        for ov in _ovals(frag):  # each circle against the ring whose centroid is nearest it
            best = None
            for ring in _rings(nodes, bonds):
                c = _centroid([nodes[i][0] for i in ring])
                if best is None or math.dist(c, ov["center"]) < best[0]:
                    best = (math.dist(c, ov["center"]), ring, c)
            _, ring, c = best
            ink = min(svg, key=lambda e: math.dist(e["center"], ov["center"]))
            inr = _inradius(len(ring), statistics.fmean(math.dist(nodes[a][0], nodes[b][0])
                                                        for a, b in zip(ring, ring[1:] + ring[:1])))
            rings.append({"ring": len(ring), "graphic": f"{ov['type']} {ov['oval_type']}".strip(),
                          "r": _r(ov["a"]), "inradius": _r(inr), "r_per_inradius": _r(ov["a"] / inr, 4),
                          "inset": _r(inr - ov["a"]), "r_per_bond_length": _r(ov["a"] / bl, 4),
                          "center_off_centroid": _r(math.dist(c, ov["center"])), "stroke": _r(ink["stroke"])})
    return {"bond_length": bl, "circles": rings}


def _centroid(pts):
    return (statistics.fmean(p[0] for p in pts), statistics.fmean(p[1] for p in pts))


def _rings(nodes, bonds):
    """Every simple cycle of 5 or 6 nodes (aromatic_x1.0's rings), each once."""
    adj = {}
    for _, a, b, *_ in bonds:
        adj.setdefault(a, set()).add(b)
        adj.setdefault(b, set()).add(a)
    found = set()
    out = []

    def walk(path):
        if len(path) > 6:
            return
        for w in adj[path[-1]]:
            if w == path[0] and len(path) >= 5:
                key = frozenset(path)
                if key not in found:
                    found.add(key)
                    out.append(list(path))
            elif w not in path and w > path[0]:
                walk(path + [w])
    for s in adj:
        walk([s])
    return out


def _perspective(nodes, bonds, bl):
    """A flattened ring: its in-plane size from the x spread (unscaled: the ring turns about a
    horizontal axis), the y scale (foreshortening) from its vertices' y against a regular polygon's,
    and its front bonds."""
    ring = _cycle(nodes, bonds)
    n = len(ring)
    pts = [nodes[i][0] for i in ring]
    cx = (min(p[0] for p in pts) + max(p[0] for p in pts)) / 2
    R = bl / (2 * math.sin(math.pi / n))
    # match each vertex to a regular polygon's: x = R cos t, y = f R sin t (+ cy); fit f and cy by least squares
    # on y with the angles taken from x (the sign of sin from the vertex's side of the y-middle)
    ys = [p[1] for p in pts]
    ymid = (min(ys) + max(ys)) / 2
    rows = []
    for p in pts:
        c = max(-1.0, min(1.0, (p[0] - cx) / R))
        s = math.sqrt(1 - c * c) * (1 if p[1] > ymid else -1 if p[1] < ymid else 0)
        rows.append((R * s, p[1]))
    mx, my = statistics.fmean(r[0] for r in rows), statistics.fmean(r[1] for r in rows)
    f = sum((a - mx) * (b - my) for a, b in rows) / sum((a - mx) ** 2 for a, _ in rows)
    cy = my - f * mx
    resid = max(abs(b - (cy + f * a)) for a, b in rows)
    x_err = max(abs(abs(p[0] - cx) - abs(R * math.cos(math.asin(min(1.0, abs(a) / R))))) for p, (a, _) in zip(pts, rows))
    front = {b[0]: b[4] or "plain" for b in bonds}
    disp = []
    for i, a in enumerate(ring):
        b = ring[(i + 1) % n]
        bd = next(x for x in bonds if {x[1], x[2]} == {a, b})
        y = (nodes[a][0][1] + nodes[b][0][1]) / 2
        disp.append((round(y - cy, 2), bd[4] or "plain", "B->E" if bd[1] == a else "E->B"))
    return {"n": n, "center": (cx, cy), "f": f, "fit_resid": resid, "x_err": x_err, "ring": ring,
            "edges_by_depth": sorted(disp, reverse=True), "front": front}


def haptic_summary(name="haptic_x1.0", ref_dir=REF_DIR) -> dict:
    root = _root(name, ref_dir)
    doc = load(name, ref_dir)
    off = doc.offset
    bl = float(root.get("BondLength"))
    mw = float(root.get("MarginWidth"))
    svg = _svg_ellipses(name, ref_dir)
    frags = [f for f in root.iter("fragment") if f.getparent().tag != "n"]
    graphs = {f.get("id"): _graph(f) for f in frags}
    all_nodes = {k: v for g in graphs.values() for k, v in g[0].items()}
    metals = {k: v for k, v in all_nodes.items() if v[2] and v[1] != 6 or (v[2] == "M")}
    out = {"bond_length": bl, "margin_width": mw, "rings": [], "eta2": [], "eta3": [], "eta_lines": []}
    # η lines: a bond from an unlabeled node to a metal label
    for f in frags:
        nodes, bonds = graphs[f.get("id")]
        for bid, a, b, *_ in bonds:
            for c, m in ((a, b), (b, a)):
                if c in nodes and m in metals and nodes[c][2] is None and len([x for x in bonds if c in x[1:3]]) == 1:
                    out["eta_lines"].append({"bond": bid, "metal": metals[m][2], "node": nodes[c][0],
                                             "metal_at": metals[m][0], "length": _r(math.dist(nodes[c][0], metals[m][0]))})
    # perspective rings with their ellipse and the η line to their centroid
    for f in frags:
        nodes, bonds = graphs[f.get("id")]
        if len(nodes) not in (5, 6) or len(bonds) != len(nodes):
            continue
        pr = _perspective(nodes, bonds, bl)
        ov = _ovals(f)[0]
        ink = min(svg, key=lambda e: math.dist(e["center"], ov["center"]))
        line = min(out["eta_lines"], key=lambda e: math.dist(e["node"], pr["center"]))
        inr = _inradius(pr["n"], bl)
        mx, my = line["metal_at"]
        out["rings"].append({
            "ring": pr["n"], "metal": line["metal"], "side": "above metal" if pr["center"][1] < my else "below metal",
            "foreshortening": _r(pr["f"], 4), "fit_resid": _r(pr["fit_resid"]), "x_err": _r(pr["x_err"]),
            "edges_by_depth (v from center, y down = front)": pr["edges_by_depth"],
            "ellipse": {"a": _r(ov["a"]), "b": _r(ov["b"]), "b_per_a": _r(ov["b"] / ov["a"], 4),
                        "a_per_inradius": _r(ov["a"] / inr, 4), "b_per_inradius": _r(ov["b"] / inr, 4),
                        "center_off_ring_center": [_r(ov["center"][0] - pr["center"][0]), _r(ov["center"][1] - pr["center"][1])],
                        "stroke": _r(ink["stroke"])},
            "line_node_off_ring_center": [_r(line["node"][0] - pr["center"][0]), _r(line["node"][1] - pr["center"][1])],
            "metal_off_ring_center": [_r(mx - pr["center"][0]), _r(my - pr["center"][1])],
            "centroid_to_metal": _r(abs(my - pr["center"][1])),
            "centroid_to_metal_per_bond_length": _r(abs(my - pr["center"][1]) / bl, 4),
            "front_polygons": _front_polygons(doc, nodes, pr, off, float(root.get("LineWidth")),
                                               float(root.get("BoldWidth"))),
        })
    # η²: a C=C and a line from near its midpoint
    for f in frags:
        nodes, bonds = graphs[f.get("id")]
        for bid, a, b, order, _ in bonds:
            if order != "2":
                continue
            pa, pb = nodes[a][0], nodes[b][0]
            mid = ((pa[0] + pb[0]) / 2, (pa[1] + pb[1]) / 2)
            line = min(out["eta_lines"], key=lambda e: math.dist(e["node"], mid))
            ink_end = _line_end_near(doc, line, off)
            u = ((pb[0] - pa[0]) / math.dist(pa, pb), (pb[1] - pa[1]) / math.dist(pa, pb))
            n = (-u[1], u[0])
            d = ((ink_end[0] - mid[0]) * n[0] + (ink_end[1] - mid[1]) * n[1])
            out["eta2"].append({"node_off_midpoint": [_r(line["node"][0] - mid[0]), _r(line["node"][1] - mid[1])],
                                "metal_from_cc_axis": _r(abs((line["metal_at"][0] - mid[0]) * n[0] + (line["metal_at"][1] - mid[1]) * n[1])),
                                "metal_along_cc_off_midpoint": _r((line["metal_at"][0] - mid[0]) * u[0] + (line["metal_at"][1] - mid[1]) * u[1]),
                                "line_ink_end_from_cc_axis": _r(abs(d)),
                                "line_ink_end_per_margin_width": _r(abs(d) / mw, 4)})
    # η³: the headless <arrow> arc, the allyl and the line
    for arr in root.iter("arrow"):
        if arr.get("ArrowheadHead") or arr.get("ArrowheadTail"):
            continue
        c = _xy(arr.get("Center3D").rsplit(" ", 1)[0])
        R = math.dist(c, _xy(arr.get("MajorAxisEnd3D").rsplit(" ", 1)[0]))
        head, tail = _xy(arr.get("Head3D").rsplit(" ", 1)[0]), _xy(arr.get("Tail3D").rsplit(" ", 1)[0])
        frag = min(frags, key=lambda f: min((math.dist(p[0], c) for p in graphs[f.get("id")][0].values()
                                              if p[2] is None and len(graphs[f.get("id")][0]) == 3), default=1e9))
        nodes, bonds = graphs[frag.get("id")]
        deg = {k: sum(k in b[1:3] for b in bonds) for k in nodes}
        mid_c = next(nodes[k][0] for k, d in deg.items() if d == 2)
        ends = [nodes[k][0] for k, d in deg.items() if d == 1]
        apex = (c[0], c[1] - R)
        line = min(out["eta_lines"], key=lambda e: math.dist(e["node"], apex))
        ink_end = _line_end_near(doc, line, off)
        arc = next(s for s in doc.shapes if s.kind == "stroke" and s.curved)
        out["eta3"].append({
            "arc_radius": _r(R), "arc_radius_per_bond_length": _r(R / bl, 4), "sweep_deg": _r(abs(float(arr.get("AngularSize"))), 1),
            "arc_center_x_off_central_atom": _r(c[0] - mid_c[0]),
            "apex_below_central_atom": _r(apex[1] - mid_c[1]), "apex_per_bond_length": _r((apex[1] - mid_c[1]) / bl, 4),
            "arc_ends": [[_r(p[0] - mid_c[0]), _r(p[1] - mid_c[1])] for p in (tail, head)],
            "allyl_ends_from_central": [[_r(p[0] - mid_c[0]), _r(p[1] - mid_c[1])] for p in ends],
            "line_node_below_apex": _r(line["node"][1] - apex[1]),
            "line_ink_end_below_apex": _r(ink_end[1] - apex[1]),
            "metal_below_apex": _r(line["metal_at"][1] - apex[1]),
            "metal_below_apex_per_bond_length": _r((line["metal_at"][1] - apex[1]) / bl, 4),
            "arc_stroke": _r(arc.width), "arc_svg_ends_cdxml": [[_r(p[0] - off[0]), _r(p[1] - off[1])] for p in (arc.pts[0], arc.pts[-1])],
            "linecap": "SVG default (butt): the path has no stroke-linecap",
        })
    return out


def _line_end_near(doc, line, off):
    """The end of the η line's ink polygon nearer its unlabeled node (CDXML coordinates)."""
    node = (line["node"][0] + off[0], line["node"][1] + off[1])
    metal = (line["metal_at"][0] + off[0], line["metal_at"][1] + off[1])
    u = ((metal[0] - node[0]) / math.dist(node, metal), (metal[1] - node[1]) / math.dist(node, metal))
    best = None
    for s in doc.shapes:
        if s.kind != "poly" or s.curved:
            continue
        loc = [((p[0] - node[0]) * u[0] + (p[1] - node[1]) * u[1], (p[0] - node[0]) * -u[1] + (p[1] - node[1]) * u[0])
               for p in s.pts]
        if all(abs(v) < 0.45 for _, v in loc) and max(t for t, _ in loc) - min(t for t, _ in loc) > 3:
            t0 = min(t for t, _ in loc)
            if best is None or abs(t0) < abs(best):
                best = t0
    return (line["node"][0] + u[0] * best, line["node"][1] + u[1] * best)


def _front_polygons(doc, nodes, pr, off, lw, bold):
    """The filled polygon drawn for each Bold / Wedge front bond, its half-widths at its two ends
    (from the polygon's spread across the bond axis at the atoms, miter corners included) and the model
    check: a strip of half-width lw/2 at a back vertex and wedge_end/2 (Wedge) or bold/2 (Bold) at a front
    vertex, each corner the miter (intersection) of the neighbouring bonds' strip edges."""
    rows = []
    ring = pr["ring"]
    for i, a in enumerate(ring):
        b = ring[(i + 1) % len(ring)]
        pa = (nodes[a][0][0] + off[0], nodes[a][0][1] + off[1])
        pb = (nodes[b][0][0] + off[0], nodes[b][0][1] + off[1])
        L = math.dist(pa, pb)
        u = ((pb[0] - pa[0]) / L, (pb[1] - pa[1]) / L)
        n = (-u[1], u[0])
        polys = []
        for s in doc.shapes:
            if s.kind != "poly" or s.curved:
                continue
            loc = [((p[0] - pa[0]) * u[0] + (p[1] - pa[1]) * u[1], (p[0] - pa[0]) * n[0] + (p[1] - pa[1]) * n[1]) for p in s.pts]
            if all(-2.5 < t < L + 2.5 and abs(v) < 2.2 for t, v in loc) and max(t for t, _ in loc) - min(t for t, _ in loc) > L * 0.6:
                polys.append(loc)
        if not polys:
            continue
        loc = max(polys, key=lambda q: max(t for t, _ in q) - min(t for t, _ in q))
        def spread(at):
            near = [v for t, v in loc if abs(t - at) < 2.6]
            return _r(max(near) - min(near)) if near else None
        rows.append({"edge": f"{a}-{b}", "vertices": len(loc), "width_at_a": spread(0.0), "width_at_b": spread(L),
                     "mid_y_from_center": _r((nodes[a][0][1] + nodes[b][0][1]) / 2 - pr["center"][1], 2),
                     "local_pts": [[_r(t, 2), _r(v, 2)] for t, v in loc]})
    return rows
