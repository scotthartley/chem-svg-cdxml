"""Haptic complexes and aromatic circles (haptic.py, haptic_draw.py; style-spec.md §21): the spec, the layout
rules, the drawing (lines, arcs, perspective rings, occlusion, circles) and the CDXML export."""

import math

import pytest
from lxml import etree

import measure_refs as mr
from chem_svg_cdxml.draw_mol import Drawer, centered_label, clip_distance
from chem_svg_cdxml.figure import spec_cdxml
from chem_svg_cdxml.geometry import add, dot, length, mul, sub, unit
from chem_svg_cdxml.haptic_draw import eta3_arc, line_start, ring_ellipse
from chem_svg_cdxml.preset import load_preset
from chem_svg_cdxml.scene import Circle, Path, Polygon, Polyline
from chem_svg_cdxml.spec import Spec, load_spec
from chem_svg_cdxml.species import molecules
from cdxml_helpers import PARSER, _check_structure
from validate import validate

HAPTIC = mr.REPO / "examples/m1/m1_haptic_x1.0.yaml"
AROMATIC = mr.REPO / "examples/m1/m1_aromatic_x1.0.yaml"
CYCLE = mr.REPO / "examples/m6/m6_tsuji_trost_cycle_x1.0.yaml"
PRESET = load_preset("acs1996")
L = PRESET.lengths.bond_length
HP = PRESET.haptic


def _drawn(path, name):
    spec = load_spec(path)
    m = next(m for m, n in zip(molecules(spec, path.parent), spec.species) if n == name)
    d = Drawer(m, load_preset(spec.preset))
    drawing = d.drawing(m.name)
    return m, d, drawing


def _leaves(drawing, prefix):
    return [x for x in drawing.bonds.leaves() if getattr(x, "source", "").startswith(prefix)]


def _metal(m):
    return next(g.metal for g in m.haptic)


@pytest.mark.parametrize("path", [HAPTIC, AROMATIC, CYCLE], ids=["haptic", "aromatic", "cycle"])
def test_examples_validate(path):
    assert validate(path) == []


# --------------------------------------------------------------------------- the spec


def _species(**kw):
    return Spec.model_validate({"preset": "acs1996", "species": {"x": kw}})


@pytest.mark.parametrize("kw, msg", [
    ({"smiles": "[CH2:1]=[CH:2]C.[Pd:11]", "haptic": [{"metal": 11, "atoms": [1, 2, 3, 4]}]}, "η"),
    ({"smiles": "[CH2:1]=[CH:2]C.[Pd:11]", "haptic": [{"metal": 11, "atoms": [1, 2], "ring": 1}]}, "give atoms"),
    ({"smiles": "[CH2:1]=[CH:2]C.[Pd:11]", "haptic": [{"metal": 11, "atoms": [1, 1]}]}, "twice|duplicate"),
    ({"smiles": "[CH2:1]=[CH:2]C.[Pd:11]", "lewis": True, "haptic": [{"metal": 11, "atoms": [1, 2]}]}, "lewis"),
])
def test_spec_refuses(kw, msg):
    with pytest.raises(ValueError, match=msg):
        _species(**kw)


@pytest.mark.parametrize("smiles, groups, msg", [
    ("[CH2:1]=[CH:2]C.[O:11]", [{"metal": 11, "atoms": [1, 2]}], "metal"),
    ("[CH2:1]=[CH:2][Pd:11]", [{"metal": 11, "atoms": [1, 2]}], "fragment"),
    ("[CH2:1]=[CH:2]C[CH2:3].[Pd:11]", [{"metal": 11, "atoms": [1, 2, 3]}], "chain|bonded"),
])
def test_layout_refuses(smiles, groups, msg):
    spec = _species(smiles=smiles, haptic=groups)
    with pytest.raises(ValueError, match=msg):
        molecules(spec, mr.REPO)


# --------------------------------------------------------------------------- η² and η³


def test_eta2_line_square_to_the_double_bond():
    """The metal eta2_distance x L from the C=C's axis, on its perpendicular through the midpoint; the line
    starts gap_per_margin x margin_width off the axis (haptic_x1.0: 14.38, 1.60)."""
    m, d, drawing = _drawn(HAPTIC, "propene_pd")
    g = m.haptic[0]
    a, b = (m.atoms[i].p for i in g.atoms)
    mid, M = mul(add(a, b), 0.5), m.atoms[g.metal].p
    assert abs(dot(unit(sub(b, a)), unit(sub(M, mid)))) < 1e-6
    assert length(sub(M, mid)) == pytest.approx(HP.eta2_distance * L, abs=0.01)
    (line,) = [x for x in _leaves(drawing, "haptic:") if isinstance(x, Polyline)]
    assert length(sub(line.points[0], mid)) == pytest.approx(HP.gap_per_margin * PRESET.lengths.margin_width, abs=1e-6)
    assert line.points[0] == pytest.approx(line_start(d, g))


def test_eta3_arc():
    """The arc's radius, sweep and apex (haptic_x1.0: 11.78, 90°, 4.25 beyond the central atom), square
    ends (a stroked open Path, butt caps), and its line starting the η² gap beyond the apex."""
    m, d, drawing = _drawn(HAPTIC, "allyl_pd")
    g = m.haptic[0]
    O, R, a0, a1, _ = eta3_arc(d, g)
    assert R == pytest.approx(HP.arc_radius * L)
    assert math.degrees(a1 - a0) == pytest.approx(HP.arc_sweep)
    B, M = m.atoms[g.atoms[1]].p, m.atoms[g.metal].p
    assert length(sub(O, B)) - R == pytest.approx(HP.arc_apex * L)
    assert length(sub(M, B)) == pytest.approx((1 + HP.arc_apex) * L, abs=0.01)
    arcs = [x for x in _leaves(drawing, "haptic:") if isinstance(x, Path)]
    assert len(arcs) == 1 and not arcs[0].fill and not arcs[0].closed
    (line,) = [x for x in _leaves(drawing, "haptic:") if isinstance(x, Polyline)]
    assert length(sub(line.points[0], B)) == pytest.approx(HP.arc_apex * L + PRESET.lengths.margin_width, abs=1e-6)


# --------------------------------------------------------------------------- perspective rings


def test_perspective_ring_and_ellipse():
    """A Cp ring foreshortened (y x 0.58), its ellipse centered on it with the measured semi-axes. An odd ring
    points a vertex at its metal (below): the two bonds there wedges, no bold edge; benzene's front edge is
    bold, wedges beside it."""
    m, d, _ = _drawn(HAPTIC, "cp_ml3")
    g = m.haptic[0]
    pts = [m.atoms[i].p for i in g.atoms]
    w = max(p[0] for p in pts) - min(p[0] for p in pts)
    h = max(p[1] for p in pts) - min(p[1] for p in pts)
    flat_w, flat_h = 2 * L / (2 * math.sin(math.pi / 5)) * math.sin(2 * math.pi / 5), \
        L / (2 * math.sin(math.pi / 5)) * (1 + math.cos(math.pi / 5))
    assert w == pytest.approx(flat_w, abs=0.01)
    assert h / flat_h == pytest.approx(HP.foreshortening, abs=0.005)
    C, a, b = ring_ellipse(d, g)
    inr = L / (2 * math.tan(math.pi / 5))
    assert (a / inr, b / inr) == pytest.approx((HP.ellipse_a_5, HP.ellipse_b_5))
    assert C == pytest.approx((sum(p[0] for p in pts) / 5, sum(p[1] for p in pts) / 5))
    assert sorted(b.persp for b in m.bonds if b.persp) == ["plain", "plain", "plain", "wedge", "wedge"]
    m, _, _ = _drawn(HAPTIC, "arene_cr")
    assert sorted(b.persp for b in m.bonds if b.persp) == ["bold", "plain", "plain", "plain", "wedge", "wedge"]


def test_ferrocene_occlusion():
    """Top ring (above Fe): its front bonds and the ellipse's front arc cut the η line into pieces. Bottom
    ring (below Fe): the line runs whole in front, cutting the ring's back bonds and its ellipse's back arc."""
    m, d, drawing = _drawn(HAPTIC, "ferrocene")
    top, bottom = sorted(m.haptic, key=lambda g: m.atoms[g.atoms[0]].y)
    assert (top.side, bottom.side) == ("above", "below")
    k_top, k_bot = m.haptic.index(top) + 1, m.haptic.index(bottom) + 1
    top_parts = _leaves(drawing, f"haptic:{k_top}")
    assert sum(isinstance(x, (Polygon, Polyline)) for x in top_parts) >= 2  # the line in pieces
    bot_parts = _leaves(drawing, f"haptic:{k_bot}")
    assert sum(isinstance(x, Polyline) for x in bot_parts) == 1  # the line whole
    (ell,) = [x for x in bot_parts if isinstance(x, Path)]  # the ellipse open, its gap at the back
    assert not ell.closed
    (top_ell,) = [x for x in top_parts if isinstance(x, Path)]
    assert top_ell.closed
    # the line runs through the ring's back vertex (an odd ring points it at the metal): the two back bonds
    # stop short of it, leaving a gap wider than the line around it
    (line,) = [x for x in bot_parts if isinstance(x, Polyline)]
    x_line = line.points[0][0]
    back = [b for b in m.bonds if {b.a, b.b} <= set(bottom.atoms)
            and min(m.atoms[b.a].y, m.atoms[b.b].y) == min(m.atoms[i].y for i in bottom.atoms)]
    assert len(back) == 2
    lw = PRESET.lengths.line_width
    for b in back:
        ink = [q for x in drawing.bonds.leaves() if getattr(x, "source", "") == f"bond:{b.id}"
               for q in getattr(x, "points", [])]
        assert ink and min(abs(q[0] - x_line) for q in ink) > lw / 2


# --------------------------------------------------------------------------- legs and labels


@pytest.mark.parametrize("name, angles, want", [("cp_ml3", [210.0, 300.0, 345.0], 1.25),
                                               ("arene_cr", [210.0, 300.0, 345.0], 1.0)])
def test_labeled_piano_stool(name, angles, want):
    """Labeled legs at 210°, 300° (wedge) and 345° (hash) (user, 2026-12-11), each a bond length long, or
    one long-bond step longer where their labels crowd them (stretch.py: Cp's CO legs, not the arene's)."""
    m, _, _ = _drawn(HAPTIC, name)
    M = _metal(m)
    P = m.atoms[M].p
    got = []
    for j, b in m.neighbors(M):
        v = sub(m.atoms[j].p, P)
        assert length(v) == pytest.approx(want * L, abs=0.01)
        got.append(round(math.degrees(math.atan2(-v[1], v[0])) % 360, 1))
    assert sorted(got) == angles


def test_eta_bonds_center_metal_labels():
    """ChemDraw counts η bonds (gate phase 14): Fe between two rings and the η² Pd with two legs centered,
    a Pd with only its η bond not."""
    m, _, _ = _drawn(HAPTIC, "ferrocene")
    assert centered_label(m, _metal(m))
    m, _, _ = _drawn(HAPTIC, "propene_pd")
    assert not centered_label(m, _metal(m))
    m, _, _ = _drawn(CYCLE, "alkene")
    assert centered_label(m, _metal(m))


def test_pd_legs_clear_the_letter_gap():
    """Both legs of the cycle's Pd stop clear of the symbol: the right one not in the gap under P's bowl
    (user review 2026-12-12; clip_distance's hull rule), so both end alike."""
    m, d, _ = _drawn(CYCLE, "allyl")
    M = _metal(m)
    ends = [clip_distance(d.labels[M], unit(sub(m.atoms[j].p, m.atoms[M].p)), d.preset) for j, _ in m.neighbors(M)]
    assert max(ends) - min(ends) < 0.5


def test_eta3_cation_sign_upper_right():
    """The η³ Pd⁺'s sign at the upper right of its label (user review 2026-12-12), though the allyl's
    terminus is nearer it than the Pd."""
    m, d, _ = _drawn(CYCLE, "allyl")
    M = _metal(m)
    c = d.charge_center(M)
    x0, y0, x1, y1 = d.labels[M].elem_ink_box()
    assert c[0] > (x0 + x1) / 2 and c[1] < (y0 + y1) / 2


# --------------------------------------------------------------------------- aromatic circles


def test_aromatic_circles():
    """One circle per all-aromatic ring, 0.7225 x its inradius (aromatic_x1.0), the ring's bonds single."""
    for name, n in (("toluene", 1), ("naphthalene", 2), ("indole", 2)):
        m, _, drawing = _drawn(AROMATIC, name)
        circles = [x for x in _leaves(drawing, "ring:") if isinstance(x, Circle)]
        assert len(circles) == n == len(m.circles)
        for c, ring in zip(circles, m.circles):
            pts = [m.atoms[i].p for i in ring]
            mids = [mul(add(p, q), 0.5) for p, q in zip(pts, pts[1:] + pts[:1])]
            inr = sum(length(sub(q, c.center)) for q in mids) / len(mids)
            assert c.r == pytest.approx(HP.circle_per_inradius * inr)
        assert all(b.order == 1 for b in m.bonds if b.delocalized)


# --------------------------------------------------------------------------- CDXML


def _root(path):
    return etree.fromstring(spec_cdxml(path, warn=lambda m: None).encode(), PARSER)


@pytest.mark.parametrize("path", [HAPTIC, AROMATIC, CYCLE], ids=["haptic", "aromatic", "cycle"])
def test_cdxml_structure(path):
    _check_structure(spec_cdxml(path, warn=lambda m: None))


def test_cdxml_haptic_objects():
    """MultiAttachment nodes on the bound atoms; η bonds at the back of their fragment except the line in
    front of a ring below its metal (gate phase 14: ChemDraw keeps all; the η² bond notched the C=C until
    sent to back); ellipses OvalType "", Bold / WedgeBegin ring bonds of Order 1.5; the η³ arc a headless
    arc arrow."""
    root = _root(HAPTIC)
    page = root.find("page")
    ranks, sizes = [], []
    for f in page.findall("fragment"):
        nodes = {n.get("id") for n in f.findall("n")}
        zs = sorted(int(b.get("Z")) for b in f.findall("b"))
        for n in f.findall("n"):
            if n.get("NodeType") == "MultiAttachment":
                ids = n.get("Attachments").split()
                assert set(ids) <= nodes
                sizes.append(len(ids))
                b = next(b for b in f.findall("b") if n.get("id") in (b.get("B"), b.get("E")))
                ranks.append(zs.index(int(b.get("Z"))))
    assert sorted(sizes) == [2, 3, 5, 5, 5, 6]
    assert ranks.count(0) == 5  # all but ferrocene's bottom ring's line
    ovals = [g for g in page.iter("graphic") if g.get("GraphicType") == "Oval"]
    assert len(ovals) == 4 and all(g.get("OvalType") == "" for g in ovals)
    bonds = [b for b in root.iter("b")]
    assert sum(b.get("Display") == "Bold" for b in bonds) == 2  # benzene's front edge, the lower Cp's
    assert all(b.get("Order") == "1.5" for b in bonds if b.get("Display") == "Bold")
    headless = [a for a in page.findall("arrow") if a.get("ArrowheadHead") is None and a.get("AngularSize")]
    assert len(headless) == 1 and float(headless[0].get("AngularSize")) == pytest.approx(HP.arc_sweep)


LONG = mr.REPO / "examples/m1/m1_long_bonds_x1.0.yaml"


def _double_positions(path):
    return [b.get("DoublePosition") for b in _root(path).iter("b") if b.get("DoublePosition")]


def test_double_position_where_chemdraw_would_center():
    """Zeise's bare ethylene: ChemDraw centres a C=C with no substituents (phase 22 gate), ours is offset away
    from the Pt, so the CDXML names the side (inbox 2026-12-16). Left / Right of B -> E in y-up terms: Left is
    below on the page for B left of E, the drawn line's v > 0 side (phase 22 re-save 2: "Left" drew it below)."""
    m, d, _ = _drawn(LONG, "zeise")
    b = next(b for b in m.bonds if b.order == 2)
    g = d.bond_geometry(b)
    assert g.placement == "offset" and d.double_placement(b, d.frame(b), auto=True) == ("centered", 0)
    assert d.double_position(b) == ("Left" if g.lines[0][0] > 0 else "Right")
    assert _double_positions(LONG) == ["Right"]  # nothing else in the file: ChemDraw places the rest as we do


def test_double_position_only_where_it_differs():
    """η²-propene's methyl already puts ChemDraw's second line on our side (gate phase 14): no DoublePosition.
    With the Pd mirrored to the methyl's side ours moves away from it, ChemDraw's stays: Left / Right."""
    assert _double_positions(HAPTIC) == []
    m, d, _ = _drawn(HAPTIC, "propene_pd")
    b = next(b for b in m.bonds if b.order == 2)
    assert d.double_position(b) is None
    fr = d.frame(b)
    metal = m.atoms[_metal(m)]
    v = dot(sub(metal.p, fr.o), fr.n)
    metal.x, metal.y = add(metal.p, mul(fr.n, -2 * v))  # the Pd mirrored across the C=C's line
    d = Drawer(m, PRESET)
    kind, side = d.double_placement(b, fr)
    assert (kind, side) != d.double_placement(b, fr, auto=True)
    assert d.double_position(b) == ("Left" if side > 0 else "Right")


def test_cdxml_aromatic_circles():
    root = _root(AROMATIC)
    ovals = [g for g in root.iter("graphic") if g.get("GraphicType") == "Oval"]
    assert len(ovals) == 5 and all(g.get("OvalType") == "Circle" for g in ovals)
    # every ring bond under a circle Order 1.5: all but toluene's methyl
    orders = [b.get("Order") for b in root.iter("b")]
    assert orders.count("1.5") == len(orders) - 1


# --------------------------------------------------------------------------- contexts (feature-matrix.md)

STEP = mr.REPO / "tests/specs/haptic_step_x1.0.yaml"


def test_scheme_step():
    """A haptic complex and aromatic circles in a plain step: validates, draws and exports."""
    from chem_svg_cdxml.figure import render_spec
    assert validate(STEP) == []
    render_spec(STEP)
    _check_structure(spec_cdxml(STEP, warn=lambda m: None))


def test_aromatic_circles_in_a_cycle(tmp_path):
    """The Suzuki cycle with aromatic_circles on its aryl species: circles drawn, the cycle exported."""
    import yaml
    from chem_svg_cdxml.figure import render_spec
    data = yaml.safe_load((mr.REPO / "examples/m6/m6_suzuki_cycle_x1.0.yaml").read_text())
    for name in ("oxadd", "trans", "biaryl"):
        data["species"][name]["aromatic_circles"] = True
    path = tmp_path / "suzuki_circles_x1.0.yaml"
    path.write_text(yaml.safe_dump(data, allow_unicode=True))
    assert validate(path) == []
    circles = [x for x in render_spec(path).leaves() if isinstance(x, Circle) and x.source.startswith("ring:")]
    assert len(circles) == 5
    _check_structure(spec_cdxml(path, warn=lambda m: None))


@pytest.mark.parametrize("step, msg", [
    ({"from": "a", "to": "b", "arrows": [{"from": "bond(1=2)", "to": "atom(3)"}]}, "curved arrows"),
    ({"resonance": ["a", "b"]}, "resonance contributor"),
])
def test_aromatic_circles_refused_with_electron_pushing(step, msg):
    with pytest.raises(ValueError, match=msg):
        Spec.model_validate({"preset": "acs1996", "species": {
            "a": {"smiles": "[cH:1]1[cH:2]cccc1[CH2:3]", "aromatic_circles": True},
            "b": {"smiles": "[cH:1]1[cH:2]cccc1[CH2:3]", "aromatic_circles": True}}, "steps": [step]})
