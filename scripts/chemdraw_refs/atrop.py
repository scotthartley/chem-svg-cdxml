"""Atropisomers (style-spec.md §24; atrop_x1.0).

atrop_x1.0 (drawn 2026-12-11): (R)- and (S)-BINOL, (R)-BINAP (PPh2 nicknames) and 2,2'-dimethylbiphenyl, each
half of the biaryl marked as a ring seen in perspective: one ring edge parallel to the axis Bold (Order 2 in
every drawing), the two ring bonds beside it wedges, wide at the bold edge. ChemDraw's own reading of the
axis is the axis atom's AS (P / M); RDKit (2026.09) reads the same wedges as STEREOATROPCW / CCW and labels
them P / M with its CIP labeler.

Reported per drawing: the axis (atoms, direction), each half's marked edge (its side of the axis, its
distance from the axis line, its angle to the axis, whether it is in the ring that holds the axis atom),
the marked edge's ortho atom (the axis atom's ring neighbour on the marked side), ChemDraw's AS and RDKit's
label; and the ink of the marks from the SVG: the wedge's widths at its ends, the bold strip's width, the
bold double's second line (offset from the bond axis to its center, width, trim at each end).
"""

from __future__ import annotations

import math

from lxml import etree

from .core import REF_DIR, load

ATROP_REFS = ["atrop_x1.0"]


def _r(v, n=3):
    return round(v, n)


def _xy(s: str) -> tuple[float, float]:
    v = [float(t) for t in s.split()]
    return (v[0], v[1])


def _local(doc, pa, pb, half_w=4.0, min_span=0.4):
    """The SVG polygons along bond pa->pb, each point as (t along, v across) in the bond's frame."""
    L = math.dist(pa, pb)
    u = ((pb[0] - pa[0]) / L, (pb[1] - pa[1]) / L)
    n = (-u[1], u[0])
    out = []
    for s in doc.shapes:
        if s.kind != "poly" or s.curved:
            continue
        loc = [((p[0] - pa[0]) * u[0] + (p[1] - pa[1]) * u[1], (p[0] - pa[0]) * n[0] + (p[1] - pa[1]) * n[1]) for p in s.pts]
        if all(-2.5 < t < L + 2.5 and abs(v) < half_w for t, v in loc) and \
                max(t for t, _ in loc) - min(t for t, _ in loc) > L * min_span:
            out.append(loc)
    return L, out


def _width_at(loc, at, tol=0.6):
    near = [v for t, v in loc if abs(t - at) < tol]
    return max(near) - min(near) if near else None


def _rdkit_labels(name, ref_dir):
    """RDKit's P / M per fragment, by the fragment's first atom position (CDXML order)."""
    from rdkit import Chem
    from rdkit.Chem import rdCIPLabeler
    out = []
    for m in Chem.MolsFromCDXMLFile(str(ref_dir / f"{name}.cdxml")):
        rdCIPLabeler.AssignCIPLabels(m)
        labs = [b.GetProp("_CIPCode") for b in m.GetBonds()
                if b.GetStereo() in (Chem.BondStereo.STEREOATROPCW, Chem.BondStereo.STEREOATROPCCW) and b.HasProp("_CIPCode")]
        out.append(labs[0] if labs else None)
    return out


def atrop_summary(name: str = "atrop_x1.0", ref_dir=REF_DIR) -> dict:
    root = etree.parse(str(ref_dir / f"{name}.cdxml"), etree.XMLParser(load_dtd=False, no_network=True)).getroot()
    doc = load(name, ref_dir)
    off = doc.offset
    bl = float(root.get("BondLength"))
    spacing = float(root.get("BondSpacing")) / 100 * bl
    frags = [f for f in root.iter("fragment") if f.getparent().tag == "page"]
    rd = _rdkit_labels(name, ref_dir)
    out = {"bond_length": bl, "bond_spacing": _r(spacing), "line_width": float(root.get("LineWidth")),
           "bold_width": float(root.get("BoldWidth")), "drawings": [], "ink": {}}
    wedge_n, wedge_w, bold_w, inner = [], [], [], []
    for k, f in enumerate(frags):
        nodes = {n.get("id"): _xy(n.get("p")) for n in f.findall("n")}
        AS = {n.get("id"): n.get("AS") for n in f.findall("n")}
        bonds = [(b.get("B"), b.get("E"), b.get("Order", "1"), b.get("Display", "")) for b in f.findall("b")]
        adj: dict[str, set] = {}
        for a, b, *_ in bonds:
            adj.setdefault(a, set()).add(b)
            adj.setdefault(b, set()).add(a)
        bold = [(a, b) for a, b, _, d in bonds if d == "Bold"]
        wedges = [(a, b, d) for a, b, _, d in bonds if d.startswith("Wedge")]
        # the axis: the single bond whose removal splits the fragment into the two marked halves
        axis = None
        for a, b, o, d in bonds:
            if d or o != "1" or len(adj[a]) != 3 or len(adj[b]) != 3:
                continue
            side, todo = {a}, [a]
            while todo:
                x = todo.pop()
                for w in adj[x]:
                    if w not in side and {x, w} != {a, b}:
                        side.add(w)
                        todo.append(w)
            if b in side:
                continue
            halves = [any(e in side for e in edge) for edge in bold]
            if len(bold) == 2 and halves.count(True) == 1:
                axis = (a, b, side)
        if axis is None:
            continue
        a, b, side_a = axis
        pa, pb = nodes[a], nodes[b]
        L = math.dist(pa, pb)
        u = ((pb[0] - pa[0]) / L, (pb[1] - pa[1]) / L)
        n = (-u[1], u[0])  # right of a -> b on screen (y down)
        halves = []
        for x, y in ((a, b), (b, a)):
            edge = next(e for e in bold if (e[0] in side_a) == (x in side_a))
            mid = ((nodes[edge[0]][0] + nodes[edge[1]][0]) / 2, (nodes[edge[0]][1] + nodes[edge[1]][1]) / 2)
            d = (mid[0] - nodes[x][0]) * n[0] + (mid[1] - nodes[x][1]) * n[1]
            ev = (nodes[edge[1]][0] - nodes[edge[0]][0], nodes[edge[1]][1] - nodes[edge[0]][1])
            ang = math.degrees(math.acos(min(1, abs(ev[0] * u[0] + ev[1] * u[1]) / math.hypot(*ev))))
            orthos = [w for w in adj[x] if w != y]
            fwd = next(w for w in orthos if ((nodes[w][0] - nodes[x][0]) * n[0] + (nodes[w][1] - nodes[x][1]) * n[1]) * d > 0)
            # the ring through x: is the bold edge in it (proximal) or in a fused ring (distal)?
            prox = edge[0] in adj[fwd] | {fwd} or edge[1] in adj[fwd] | {fwd}
            beside = [w for w in wedges if w[0] in edge or w[1] in edge]
            wide_at_bold = all((w[0] in edge) == (w[2] == "WedgeEnd") for w in beside)
            halves.append({"axis_atom": x, "side": "right" if d > 0 else "left", "edge_from_axis_line": _r(abs(d) / bl, 3),
                           "edge_angle_to_axis_deg": _r(ang, 2), "edge_in_ortho_ring": prox,
                           "forward_ortho": fwd, "wedges_beside": len(beside), "wedges_wide_at_bold": wide_at_bold})
        out["drawings"].append({"fragment": f.get("id"), "axis": [a, b],
                                "axis_dir_deg": _r(math.degrees(math.atan2(-u[1], u[0])) % 180, 2),
                                "ChemDraw_AS": next((AS[i] for i in (a, b) if AS[i] not in ("N", None)), None),
                                "RDKit": rd[k] if k < len(rd) else None,
                                "halves_opposite": halves[0]["side"] != halves[1]["side"], "halves": halves})
        for (x, y, o, d) in bonds:
            if not d:
                continue
            p0 = (nodes[x][0] + off[0], nodes[x][1] + off[1])
            p1 = (nodes[y][0] + off[0], nodes[y][1] + off[1])
            Lb, polys = _local(doc, p0, p1)
            main = max(polys, key=lambda q: max(t for t, _ in q) - min(t for t, _ in q))
            if d.startswith("Wedge"):
                narrow, wide = (0.0, Lb) if d == "WedgeBegin" else (Lb, 0.0)
                wn = _width_at([(t, v) for t, v in main if abs(t - narrow) < 1.0], narrow, 1.0)
                # the wide end: the spread across the bond of the corner points within 0.6 of the atom
                ww = _width_at(main, wide, 0.6)
                wedge_n.append(wn)
                wedge_w.append(ww)
            elif d == "Bold":
                vs = [v for _, v in main]  # a strip: its corners are on its two edges
                bold_w.append(max(vs) - min(vs))
                for q in polys:
                    if q is main:
                        continue
                    vs, ts = [v for _, v in q], [t for t, _ in q]
                    inner.append({"offset": abs(sum(vs) / len(vs)), "width": max(vs) - min(vs),
                                  "trim_a": min(ts), "trim_b": Lb - max(ts)})
    if wedge_n:
        out["ink"]["wedge_narrow"] = [_r(min(wedge_n)), _r(max(wedge_n))]
        out["ink"]["wedge_wide"] = [_r(min(wedge_w)), _r(max(wedge_w))]
        out["ink"]["bold"] = [_r(min(bold_w)), _r(max(bold_w))]
    if inner:
        off_mean = sum(i["offset"] for i in inner) / len(inner)
        trim = [i["trim_a"] for i in inner] + [i["trim_b"] for i in inner]
        out["ink"]["bold_double_second_line"] = {
            "count": len(inner), "offset": [_r(min(i["offset"] for i in inner)), _r(max(i["offset"] for i in inner))],
            "width": [_r(min(i["width"] for i in inner)), _r(max(i["width"] for i in inner))],
            "trim": [_r(min(trim)), _r(max(trim))],
            "model_offset": _r(spacing + (out["bold_width"] - out["line_width"]) / 2),
            "model_trim": _r((spacing + (out["bold_width"] - out["line_width"]) / 2) * math.tan(math.radians(30))),
            "offset_mean": _r(off_mean)}
    return out
