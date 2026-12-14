"""Coordination geometry (style-spec.md §22; coord_geom_x1.0).

coord_geom_x1.0 (drawn 2026-12-11): a T-shaped PhPd(Br)P(t-Bu)3, cis- and trans-Pt(NH3)2Cl2, (dppe)PdCl2,
tetrahedral Pd(PPh3)4 and Ni(CO)4, trigonal-bipyramidal Fe(CO)5, octahedral Mo(CO)6, trans- and
cis-Co(NH3)4Cl2, and Ru(bpy)3 three times: flat (no stereo) and twice with wedges and hashes.

Each metal's bonds are reported as directions (degrees counter-clockwise on screen from +x), lengths as a
multiple of the document's BondLength, and the bond's stereo mark (Display; WedgeBegin / WedgedHashBegin
with B the metal: narrow at the metal). The shape is read from the count and the marks.
"""

from __future__ import annotations

import math

from lxml import etree

from .core import REF_DIR

COORD_REFS = ["coord_geom_x1.0"]
# CDXML Element numbers of the metals in coord_geom_x1.0
METALS = {26: "Fe", 27: "Co", 28: "Ni", 42: "Mo", 44: "Ru", 46: "Pd", 78: "Pt"}


def _xy(s: str) -> tuple[float, float]:
    v = [float(t) for t in s.split()]
    return (v[0], v[1])


def _label(n) -> str:
    t = n.find("t")
    return "".join(s.text or "" for s in t.iter("s")) if t is not None else "C"


def _shape(marks: list[str], angles: list[float]) -> str:
    """The coordination shape a metal's bonds are drawn as (count and stereo marks)."""
    k, stereo = len(marks), sum(1 for m in marks if m)
    if k == 3:
        return "T-shaped" if any(abs((a - b) % 360 - 180) < 1 for a in angles for b in angles) else "trigonal"
    if k == 4:
        return "tetrahedral" if stereo else "square planar"
    if k == 5:
        return "trigonal bipyramidal" if stereo else "flat, 5"
    if k == 6:
        return "octahedral" if stereo else "octahedral, flat"
    return f"{k}-coordinate"


def _ring_with(adj: dict, a: str, b: str, block: str) -> list[str]:
    """The shortest path from a to b not through block (a chelate's backbone)."""
    prev, todo = {a: None}, [a]
    while todo:
        nxt = []
        for u in todo:
            for w in adj[u]:
                if w == block or w in prev:
                    continue
                prev[w] = u
                nxt.append(w)
        todo = nxt
        if b in prev:
            break
    if b not in prev:
        return []
    out = [b]
    while prev[out[-1]] is not None:
        out.append(prev[out[-1]])
    return out[::-1]


def coord_summary(name: str = "coord_geom_x1.0", ref_dir=REF_DIR) -> dict:
    root = etree.parse(str(ref_dir / f"{name}.cdxml"), etree.XMLParser(load_dtd=False, no_network=True)).getroot()
    L = float(root.get("BondLength"))
    out = []
    for frag in root.find("page").findall("fragment"):
        nodes = {n.get("id"): n for n in frag.findall("n")}
        adj: dict[str, list[str]] = {i: [] for i in nodes}
        for b in frag.findall("b"):
            adj[b.get("B")].append(b.get("E"))
            adj[b.get("E")].append(b.get("B"))
        for mid, mn in nodes.items():
            el = int(mn.get("Element", "6"))
            if el not in METALS:
                continue
            mp = _xy(mn.get("p"))
            ligs = []
            for b in frag.findall("b"):
                if mid not in (b.get("B"), b.get("E")):
                    continue
                o = b.get("E") if b.get("B") == mid else b.get("B")
                p = _xy(nodes[o].get("p"))
                dx, dy = p[0] - mp[0], -(p[1] - mp[1])
                disp = b.get("Display", "")
                mark = {"WedgeBegin": "wedge", "WedgedHashBegin": "hash"}.get(disp, disp)
                if mark and b.get("B") != mid:
                    mark += " (wide at the metal)"
                ligs.append({"node": o, "label": _label(nodes[o]),
                             "angle": round(math.degrees(math.atan2(dy, dx)) % 360, 2),
                             "length_per_bond": round(math.hypot(dx, dy) / L, 3), "mark": mark})
            ligs.sort(key=lambda g: g["angle"])
            angles = [g["angle"] for g in ligs]
            # chelates: two donors joined by a path that doesn't pass through the metal
            chelates = []
            for i, g in enumerate(ligs):
                for h in ligs[i + 1:]:
                    path = _ring_with(adj, g["node"], h["node"], mid)
                    if path and len(path) <= 6:
                        bite = (h["angle"] - g["angle"]) % 360
                        chelates.append({"donors": [g["label"], h["label"]], "at": [g["angle"], h["angle"]],
                                         "ring_size": len(path) + 1,
                                         "bite_angle": round(min(bite, 360 - bite), 2)})
            out.append({"fragment": frag.get("id"), "metal": METALS[el], "at": mp,
                        "shape": _shape([g["mark"] for g in ligs], angles),
                        "ligands": [{k: v for k, v in g.items() if k != "node"} for g in ligs],
                        "chelates": chelates})
    out.sort(key=lambda m: (m["at"][1] // 60, m["at"][0]))
    return {"bond_length": L, "metals": out}
