"""Distance to drawn ink (style-spec.md §15.2): a scene's leaves reduced to stroked segments,
discs and boxes, so a gap can be held to the nearest line or glyph instead of a bounding box
(an arrow can reach into a structure's empty corner).

- Polyline: its segments, half its width either side.
- Path: flattened (each cubic in 8 pieces); stroked: half the stroke either side; filled with no
  stroke (an arrowhead, a wedge drawn as a path): its edges.
- Polygon (wedges, hashes): its edges. A point inside one is within the wedge's half-width of an
  edge, below every gap this is used for.
- Circle (dots, circled charges): a disc of r plus half the stroke.
- TextRun: its ink box (one run per subscript, superscript or font change; no glyph outlines).
"""

from __future__ import annotations

import math
from dataclasses import dataclass

from .geometry import Point, add, cubic_point, mul
from .scene import Circle, Group, Path, Polygon, Polyline, TextRun


@dataclass
class Ink:
    """The primitives, as numpy arrays (empty arrays where there are none)."""
    segs: object  # (n, 5): x0, y0, x1, y1, half-width
    discs: object  # (n, 3): x, y, r
    boxes: object  # (n, 4): x0, y0, x1, y1

    @classmethod
    def of_box(cls, box: tuple) -> Ink:
        """One box as ink."""
        import numpy as np
        return cls(np.zeros((0, 5)), np.zeros((0, 3)), np.array([box], dtype=float))

    def shifted(self, dx: float, dy: float) -> Ink:
        import numpy as np
        return Ink(self.segs + np.array([dx, dy, dx, dy, 0.0]), self.discs + np.array([dx, dy, 0.0]),
                   self.boxes + np.array([dx, dy, dx, dy]))

    def points(self, step: float = 1.0) -> list[Point]:
        """Points on the ink's outline, about `step` apart: each segment's two offset edges (or the
        line itself), each disc's rim, each box's edges. dists to them measures ink to ink."""
        out: list[Point] = []

        def line(a, b):
            n = max(1, int(math.dist(a, b) / step))
            out.extend((a[0] + (b[0] - a[0]) * j / n, a[1] + (b[1] - a[1]) * j / n) for j in range(n + 1))
        for x0, y0, x1, y1, hw in self.segs:
            L = math.hypot(x1 - x0, y1 - y0)
            nx, ny = ((y0 - y1) / L * hw, (x1 - x0) / L * hw) if L > 0 else (0.0, 0.0)
            line((x0 + nx, y0 + ny), (x1 + nx, y1 + ny))
            line((x0 - nx, y0 - ny), (x1 - nx, y1 - ny))
        for x, y, r in self.discs:
            n = max(16, int(2 * math.pi * r / step))  # 16: a chord comes within 2 % of r of the rim
            out.extend((x + r * math.cos(2 * math.pi * j / n), y + r * math.sin(2 * math.pi * j / n)) for j in range(n))
        for x0, y0, x1, y1 in self.boxes:
            for a, b in (((x0, y0), (x1, y0)), ((x1, y0), (x1, y1)), ((x1, y1), (x0, y1)), ((x0, y1), (x0, y0))):
                line(a, b)
        return out

    def gap(self, other: Ink, step: float = 1.0) -> float:
        """The distance between two inks (to within about `step` / 2)."""
        pts = self.points(step)
        return float(other.dists(pts).min()) if pts else math.inf

    def hull(self) -> Ink:
        """The convex hull of the ink (its outline points: points()), as ink: its edges. Measured
        from outside, a gap to it follows the drawn shape but never enters a hollow or the space
        between two species (style-spec.md §15.2)."""
        import numpy as np
        caps = [(x + hw * math.cos(math.pi * j / 8), y + hw * math.sin(math.pi * j / 8))  # each stroke's round ends
                for x0, y0, x1, y1, hw in self.segs if hw > 0 for x, y in ((x0, y0), (x1, y1)) for j in range(16)]
        pts = sorted(set((round(x, 3), round(y, 3)) for x, y in self.points(2.0) + caps))
        if len(pts) < 3:
            return self
        def cross(o, a, b):
            return (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])
        lower, upper = [], []
        for p in pts:  # Andrew's monotone chain
            while len(lower) >= 2 and cross(lower[-2], lower[-1], p) <= 0:
                lower.pop()
            lower.append(p)
        for p in reversed(pts):
            while len(upper) >= 2 and cross(upper[-2], upper[-1], p) <= 0:
                upper.pop()
            upper.append(p)
        ring = lower[:-1] + upper[:-1]
        segs = [(*a, *b, 0.0) for a, b in zip(ring, ring[1:] + ring[:1])]
        return Ink(np.array(segs, dtype=float), np.zeros((0, 3)), np.zeros((0, 4)))

    def dist(self, q: Point) -> float:
        """Euclidean distance from q to the nearest ink (0 inside a box or disc)."""
        return float(self.dists([q])[0])

    def dists(self, qs: list[Point]):
        """dist for many points at once (a numpy array)."""
        import numpy as np
        q = np.asarray(qs, dtype=float).reshape(-1, 1, 2)
        best = np.full(q.shape[0], np.inf)
        if len(self.segs):
            a, b, hw = self.segs[:, 0:2], self.segs[:, 2:4], self.segs[:, 4]
            ab = b - a
            ll = np.einsum("ij,ij->i", ab, ab)
            t = np.where(ll > 0, np.einsum("kij,ij->ki", q - a, ab) / np.where(ll > 0, ll, 1.0), 0.0)
            t = np.clip(t, 0.0, 1.0)
            near = a + t[..., None] * ab
            d = np.linalg.norm(q - near, axis=2) - hw
            best = np.minimum(best, d.min(axis=1))
        if len(self.discs):
            d = np.linalg.norm(q - self.discs[:, 0:2], axis=2) - self.discs[:, 2]
            best = np.minimum(best, d.min(axis=1))
        if len(self.boxes):
            x, y = q[..., 0], q[..., 1]
            dx = np.maximum(np.maximum(self.boxes[:, 0] - x, x - self.boxes[:, 2]), 0.0)
            dy = np.maximum(np.maximum(self.boxes[:, 1] - y, y - self.boxes[:, 3]), 0.0)
            best = np.minimum(best, np.hypot(dx, dy).min(axis=1))
        return np.maximum(best, 0.0)


def _flatten(path: Path) -> list[list[Point]]:
    out, cur = [], None
    for seg in path.segments:
        if seg[0] == "M":
            out.append([seg[1]])
        elif seg[0] == "C":
            out[-1] += [cubic_point(cur, *seg[1:], k / 8) for k in range(1, 9)]
        else:
            out[-1].append(seg[1])
        cur = seg[-1]
    if path.closed and out:
        out[-1].append(out[-1][0])
    return out


def ink_of(items) -> Ink:
    """The ink of groups and leaves (arrowheads of paths and polylines included)."""
    import numpy as np
    segs, discs, boxes = [], [], []

    def chain(pts: list[Point], hw: float, closed: bool = False) -> None:
        pts = pts + [pts[0]] if closed and len(pts) > 2 else pts
        segs.extend((*a, *b, hw) for a, b in zip(pts, pts[1:]))
        if len(pts) == 1:
            segs.append((*pts[0], *pts[0], hw))

    def leaf(x) -> None:
        if isinstance(x, Polyline):
            chain(list(x.points), x.width / 2)
        elif isinstance(x, Path):
            hw = (x.stroke or 0.0) / 2
            for pts in _flatten(x):
                chain(pts, hw, closed=x.fill)
        elif isinstance(x, Polygon):
            chain(list(x.points), 0.0, closed=True)
        elif isinstance(x, Circle):
            discs.append((*x.center, x.r + (x.stroke or 0.0) / 2))
        elif isinstance(x, TextRun):
            b = x.bbox()
            if b is not None:
                boxes.append(b)
        if isinstance(x, (Path, Polyline)):
            for h in x.head_leaves():
                leaf(h)

    for it in items:
        for x in (it.leaves() if isinstance(it, Group) else [it]):
            leaf(x)
    return Ink(np.array(segs, dtype=float).reshape(-1, 5), np.array(discs, dtype=float).reshape(-1, 3),
               np.array(boxes, dtype=float).reshape(-1, 4))


def beyond(ink: Ink, origin: Point, u: Point, clear: float) -> float:
    """How far from `origin` along the unit `u` a point first lies `clear` from the convex `ink`
    on the way out (the last crossing: scanned in from past its far side every 0.5 pt, then
    bisected). A cycle branch's arrow ends, a loop's circle (cycle._place_branch, loop.draw_loop)."""
    pts = ink.points(2.0)
    far = max(((q[0] - origin[0]) * u[0] + (q[1] - origin[1]) * u[1] for q in pts), default=0.0) + clear
    t = max(far, 0.0)
    if ink.dist(add(origin, mul(u, t))) < clear:  # can't happen past the far side; be safe
        return t
    while t > 0.0 and ink.dist(add(origin, mul(u, t - 0.5))) >= clear:
        t -= 0.5
    lo, hi = max(t - 0.5, 0.0), t
    if ink.dist(add(origin, mul(u, lo))) >= clear:
        return lo
    for _ in range(24):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if ink.dist(add(origin, mul(u, mid))) < clear else (lo, mid)
    return hi
