"""Drawing a haptic complex's η marks and aromatic circles (style-spec.md §21; haptic.py lays them out).

Called by draw_mol.Drawer: perspective ring bonds as mitered strips (ring_polygons), the η² bond's
second line away from the metal (eta2_side), and the extra ink (parts): η lines, the η³ arc, the η⁵ /
η⁶ ellipses and the aromatic circles, with the cuts where an η line and its ring cross.

Crossings follow §14.2: whatever is behind stops margin_width x crossing_clearance_per_margin beyond
the front ink's outline (a front polygon's sides; the ellipse's stroke). An η⁵ / η⁶ line from the ring's
center toward a metal below is behind the ring (the ring is nearer the viewer, who looks down on it):
the front bonds and the ellipse cut it. Toward a metal above, it is in front: it cuts the ring's back
bonds and the ellipse's back arc (the user, 2026-12-11; ChemDraw breaks neither the ellipse nor the line
at the ellipse).
"""

from __future__ import annotations

import math

from .geometry import Point, add, arc_segments, dot, length, mul, perp, sub, unit
from .scene import Circle, Path, Polygon, Polyline

ELLIPSE_STEP = math.pi / 2  # an ellipse arc is drawn as cubics of at most this much parameter


def _cross_lines(p1: Point, d1: Point, p2: Point, d2: Point) -> Point | None:
    den = d1[0] * d2[1] - d1[1] * d2[0]
    if abs(den) < 1e-12:
        return None
    w = sub(p2, p1)
    t = (w[0] * d2[1] - w[1] * d2[0]) / den
    return add(p1, mul(d1, t))


def _half_widths(drawer, b, at: int) -> float:
    L = drawer.preset.lengths
    if b.persp == "bold":
        return L.bold_width / 2
    if b.persp == "wedge" and at == b.b:
        return L.wedge_wide_end / 2
    return L.line_width / 2


def ring_polygons(drawer) -> dict[int, list[Point]]:
    """Each perspective ring bond's filled outline (haptic_x1.0, within 0.01 pt of ChemDraw's): a strip of
    half-width line_width/2, bold_width/2 (bold) or line_width/2 to wedge_wide_end/2 (a wedge, wide at its
    front atom), each corner the miter of the two bonds' strip edges at that atom."""
    out: dict[int, list[Point]] = {}
    m = drawer.mol
    rings = [g.atoms for g in m.haptic if g.kind == "ring"] + list(m.persp_rings)  # persp_rings: atrop.py
    for ring in rings:
        n = len(ring)
        bonds = [next(bd for bd in m.bonds if {bd.a, bd.b} == {ring[k], ring[(k + 1) % n]}) for k in range(n)]
        sides = []  # per edge k: ((p+, d), (p-, d)) the two strip edges, from ring[k] to ring[k+1]
        for k in range(n):
            P, Q = m.atoms[ring[k]].p, m.atoms[ring[(k + 1) % n]].p
            hP, hQ = _half_widths(drawer, bonds[k], ring[k]), _half_widths(drawer, bonds[k], ring[(k + 1) % n])
            nrm = perp(unit(sub(Q, P)))
            sides.append([(add(P, mul(nrm, s * hP)), sub(add(Q, mul(nrm, s * hQ)), add(P, mul(nrm, s * hP)))) for s in (1, -1)])

        def corner(k: int, s: int) -> Point:  # at ring[k], between edge k-1 and edge k, side s (0: +, 1: -)
            p1, d1 = sides[k - 1][s]
            p2, d2 = sides[k][s]
            c = _cross_lines(p1, d1, p2, d2)
            return c if c is not None else p2
        for k in range(n):
            k1 = (k + 1) % n
            out[bonds[k].idx] = [corner(k, 0), corner(k1, 0), corner(k1, 1), corner(k, 1)]
    return out


def eta2_side(drawer, b, fr) -> int | None:
    """An η² bond's second line: on the side away from its metal (haptic_x1.0's propene). None for any
    other bond."""
    m = drawer.mol
    for g in m.haptic:
        if g.kind == "eta2" and {b.a, b.b} == set(g.atoms):
            mid = mul(add(m.atoms[b.a].p, m.atoms[b.b].p), 0.5)
            away = sub(mid, m.atoms[g.metal].p)
            return 1 if dot(fr.n, away) > 0 else -1
    return None


# --------------------------------------------------------------------------- lines and their cuts


def _metal_end(drawer, metal: int, start: Point) -> Point:
    """Where an η line from `start` stops at its metal: the label's clip (§2.1), else the atom."""
    from .draw_mol import clip_distance
    M = drawer.mol.atoms[metal].p
    if metal not in drawer.labels:
        return M
    d = unit(sub(start, M))
    return add(M, mul(d, clip_distance(drawer.labels[metal], d, drawer.preset)))


def _touches_ray(poly: list[Point], p0: Point, p1: Point) -> bool:
    """Does the segment p0 -> p1 meet the polygon (an edge crossing it, or an end inside)?"""
    from .geometry import point_in_polygon, segments_cross
    return point_in_polygon(p0, poly) or point_in_polygon(p1, poly) or any(
        segments_cross(p0, p1, q, r) for q, r in zip(poly, poly[1:] + poly[:1]))


def _convex_interval(p: Point, d: Point, planes) -> tuple[float, float] | None:
    """The t range where p + t d is inside every half-plane (point, outward normal): Cyrus-Beck."""
    lo, hi = -math.inf, math.inf
    for q, nrm in planes:
        den = dot(d, nrm)
        num = dot(sub(q, p), nrm)
        if abs(den) < 1e-12:
            if num < 0:
                return None
            continue
        t = num / den
        if den > 0:
            hi = min(hi, t)
        else:
            lo = max(lo, t)
    return (lo, hi) if lo < hi else None


def _grown(poly: list[Point], c: float):
    """A convex polygon's half-planes, each edge moved out by c."""
    area = sum(a[0] * b[1] - b[0] * a[1] for a, b in zip(poly, poly[1:] + poly[:1]))
    sgn = 1 if area > 0 else -1  # y down: positive area = clockwise on screen
    planes = []
    for a, b in zip(poly, poly[1:] + poly[:1]):
        if length(sub(b, a)) < 1e-9:
            continue
        nrm = mul(perp(unit(sub(b, a))), -sgn)  # outward
        planes.append((add(a, mul(nrm, c)), nrm))
    return planes


def _cut_line(p0: Point, p1: Point, w: float, regions, src: str) -> list:
    """The line p0 -> p1 (width w) minus the regions (lists of half-planes), as ChemDraw cuts a rear
    line (§14.2): each side of the stroke stops where it enters a region, so a cut end is oblique.
    Whole: one Polyline; cut: a Polygon per piece."""
    L = length(sub(p1, p0))
    if L < 1e-9:
        return []
    u = unit(sub(p1, p0))
    nrm = perp(u)
    h = w / 2
    per_side = []
    for s in (1, -1):
        start = add(p0, mul(nrm, s * h))
        spans = sorted(iv for r in regions if (iv := _convex_interval(start, u, r)) and iv[1] > 0 and iv[0] < L)
        merged = []
        for a, b in spans:
            if merged and a <= merged[-1][1]:
                merged[-1] = (merged[-1][0], max(merged[-1][1], b))
            else:
                merged.append((a, b))
        per_side.append(merged)
    if not per_side[0] and not per_side[1]:
        return [Polyline([p0, p1], w, source=src)]
    gaps0, gaps1 = per_side
    if len(gaps0) != len(gaps1):  # one side grazes a region the other misses: cut both on the union
        both = sorted(gaps0 + gaps1)
        gaps0 = gaps1 = both
    out = []
    t_prev = (0.0, 0.0)
    for (a0, b0), (a1, b1) in list(zip(gaps0, gaps1)) + [((L, L), (L, L))]:
        e0, e1 = min(a0, L), min(a1, L)
        if e0 > t_prev[0] + 1e-6 and e1 > t_prev[1] + 1e-6:
            pts = [add(p0, add(mul(u, t_prev[0]), mul(nrm, h))), add(p0, add(mul(u, e0), mul(nrm, h))),
                   add(p0, add(mul(u, e1), mul(nrm, -h))), add(p0, add(mul(u, t_prev[1]), mul(nrm, -h)))]
            out.append(Polygon(pts, source=src))
        t_prev = (max(b0, 0.0), max(b1, 0.0))
    return out


# --------------------------------------------------------------------------- ellipses and arcs


def _ellipse_segments(C: Point, a: float, b: float, t0: float, t1: float) -> list[tuple]:
    """Cubic segments of the ellipse x = C + (a cos t, b sin t) from t0 to t1 (radians, y down)."""
    n = max(1, math.ceil((t1 - t0) / ELLIPSE_STEP - 1e-9))
    dt = (t1 - t0) / n
    k = 4 / 3 * math.tan(dt / 4)

    def pt(t):
        return (C[0] + a * math.cos(t), C[1] + b * math.sin(t))

    def tan(t):
        return (-a * math.sin(t), b * math.cos(t))
    segs = [("M", pt(t0))]
    for i in range(n):
        ta, tb = t0 + i * dt, t0 + (i + 1) * dt
        pa, pb = pt(ta), pt(tb)
        segs.append(("C", add(pa, mul(tan(ta), k)), sub(pb, mul(tan(tb), k)), pb))
    return segs


def _ellipse_parts(C: Point, a: float, b: float, w: float, gaps: list[tuple[float, float]], src: str) -> list:
    """The ellipse's stroke with parameter ranges `gaps` (radians in [0, 2π)) left out: one closed Path, or
    an open Path per remaining arc."""
    if not gaps:
        segs = _ellipse_segments(C, a, b, 0.0, 2 * math.pi)
        return [Path(segs, fill=False, stroke=w, closed=True, source=src)]
    gaps = sorted(gaps)
    out = []
    for (g0, g1), (n0, _) in zip(gaps, gaps[1:] + [(gaps[0][0] + 2 * math.pi, 0.0)]):
        if n0 - g1 > 1e-6:
            out.append(Path(_ellipse_segments(C, a, b, g1, n0), fill=False, stroke=w, closed=False, source=src))
    return out


def eta3_arc(drawer, g):
    """(center, radius, a0, a1, ink box) of an η³ group's arc: haptic.arc_radius x the bond length, sweeping
    haptic.arc_sweep centered on the metal's side of the central atom, its apex haptic.arc_apex x the bond
    length from that atom (haptic_x1.0). Angles in radians, counter-clockwise on screen from +x."""
    m, hp = drawer.mol, drawer.preset.haptic
    L = drawer.preset.lengths.bond_length
    B, M = m.atoms[g.atoms[1]].p, m.atoms[g.metal].p
    d = unit(sub(M, B))
    apex = add(B, mul(d, hp.arc_apex * L))
    R = hp.arc_radius * L
    O = add(apex, mul(d, R))
    base = math.atan2(d[1], -d[0])  # the direction O -> apex (-d), counter-clockwise on screen
    half = math.radians(hp.arc_sweep) / 2
    a0, a1 = base - half, base + half
    path = Path(arc_segments(O, R, a0, a1), fill=False, stroke=drawer.preset.lengths.line_width, closed=False)
    return O, R, a0, a1, path.ink_bbox()


def ring_ellipse(drawer, g):
    """(center, a, b) of a perspective ring's ellipse: centered on the ring (the user, 2026-12-11), its
    semi-axes haptic.ellipse_* x the flat ring's inradius (haptic_x1.0)."""
    m, hp = drawer.mol, drawer.preset.haptic
    pts = [m.atoms[i].p for i in g.atoms]
    C = (sum(p[0] for p in pts) / len(pts), sum(p[1] for p in pts) / len(pts))
    inr = drawer.preset.lengths.bond_length / (2 * math.tan(math.pi / len(pts)))
    ka, kb = (hp.ellipse_a_5, hp.ellipse_b_5) if len(pts) == 5 else (hp.ellipse_a_6, hp.ellipse_b_6)
    return C, ka * inr, kb * inr


def circle_geometry(drawer, ring: list[int]):
    """(center, radius) of an aromatic circle: the ring's centroid, haptic.circle_per_inradius x the
    drawn ring's inradius (aromatic_x1.0)."""
    pts = [drawer.mol.atoms[i].p for i in ring]
    C = (sum(p[0] for p in pts) / len(pts), sum(p[1] for p in pts) / len(pts))
    mids = [mul(add(p, q), 0.5) for p, q in zip(pts, pts[1:] + pts[:1])]
    inr = sum(length(sub(q, C)) for q in mids) / len(mids)
    return C, drawer.preset.haptic.circle_per_inradius * inr


def line_start(drawer, g) -> Point:
    """Where an η line starts: the ring's center (η⁵ / η⁶), else haptic.gap_per_margin x margin_width
    toward the metal from the C=C's midpoint (η²) or the arc's apex (η³)."""
    m, pre = drawer.mol, drawer.preset
    gap = pre.haptic.gap_per_margin * pre.lengths.margin_width
    M = m.atoms[g.metal].p
    if g.kind == "ring":
        return ring_ellipse(drawer, g)[0]
    if g.kind == "eta2":
        a, b = (m.atoms[i].p for i in g.atoms)
        base = mul(add(a, b), 0.5)
    else:
        B = m.atoms[g.atoms[1]].p
        base = add(B, mul(unit(sub(M, B)), pre.haptic.arc_apex * pre.lengths.bond_length))
    return add(base, mul(unit(sub(M, base)), gap))


# --------------------------------------------------------------------------- the parts


def parts(drawer, geoms: dict) -> list:
    """The η lines, arcs, ellipses and aromatic circles (scene leaves, molecule coordinates); adds to
    `geoms` the cuts an η line in front of its ring makes in the ring's back bonds."""
    from .draw_mol import Cut
    m, pre = drawer.mol, drawer.preset
    lw = pre.lengths.line_width
    c = pre.ratios.crossing_clearance_per_margin * pre.lengths.margin_width
    out = []
    for k, g in enumerate(m.haptic):
        src = f"haptic:{k + 1}"
        if g.kind in ("eta2", "eta3"):
            if g.kind == "eta3":
                O, R, a0, a1, _ = eta3_arc(drawer, g)
                out.append(Path(arc_segments(O, R, a0, a1), fill=False, stroke=lw, closed=False, source=src))
            start = line_start(drawer, g)
            out.append(Polyline([start, _metal_end(drawer, g.metal, start)], lw, source=src))
            continue
        C, ea, eb = ring_ellipse(drawer, g)
        end = _metal_end(drawer, g.metal, C)
        polys = {bi: geoms[bi].polygon for bi in geoms if m.bonds[bi].persp and geoms[bi].polygon
                 and {m.bonds[bi].a, m.bonds[bi].b} <= set(g.atoms)}
        line_dir = unit(sub(end, C))
        ell_gaps = []
        if g.side == "below":  # the metal above: the line in front of the ring's back
            h = lw / 2 + c
            nx = perp(line_dir)
            edges = ((add(C, mul(nx, h)), line_dir), (add(C, mul(nx, -h)), line_dir))
            for bi, poly in polys.items():
                if _touches_ray(poly, C, end) or _touches_ray(poly, add(C, mul(nx, h)), add(end, mul(nx, h))) \
                        or _touches_ray(poly, add(C, mul(nx, -h)), add(end, mul(nx, -h))):
                    geoms[bi].cuts.append(Cut(-1, edges))
            t = math.asin(min(1.0, h / ea))  # the ellipse's back arc, where the strip covers it
            top = -math.pi / 2
            ell_gaps.append(((top - t) % (2 * math.pi), (top - t) % (2 * math.pi) + 2 * t))
            out.append(Polyline([C, end], lw, source=src))
        else:  # the metal below: the ring's front bonds and the ellipse's front arc cut the line
            regions = [_grown(poly, c) for bi, poly in polys.items() if m.bonds[bi].persp in ("bold", "wedge")]
            y0 = C[1] + eb  # the ellipse's front point, under the center
            regions.append([((C[0], y0 - lw / 2 - c), (0.0, -1.0)), ((C[0], y0 + lw / 2 + c), (0.0, 1.0))])
            out += _cut_line(C, end, lw, regions, src)
        out += _ellipse_parts(C, ea, eb, lw, ell_gaps, src)
    for k, ring in enumerate(m.circles):
        C, r = circle_geometry(drawer, ring)
        out.append(Circle(C, r, source=f"ring:{k + 1}", stroke=lw))
    return out
