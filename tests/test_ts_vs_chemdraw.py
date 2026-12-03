"""Transition-state bonds against ChemDraw (ts_x1.0, style-spec.md §19): ours drawn on ChemDraw's atom
positions, within M1's 0.1 pt. Skips without reference_renders/."""

import math

import pytest

import measure_refs as mr
from chemdraw_refs.ts import cdxml_bonds, ts_summary
from chem_svg_cdxml.chem import Atom, Bond, Molecule
from chem_svg_cdxml.draw_mol import Drawer
from chem_svg_cdxml.preset import load_preset
from chem_svg_cdxml.ts import dash_spans

TOL = 0.1
needs_refs = pytest.mark.skipif(not (mr.REF_DIR / "ts_x1.0.cdxml").exists(), reason="ts_x1.0 is local only")
SYMBOL = {1: "H", 6: "C", 8: "O", 35: "Br"}


def _molecule():
    """ts_x1.0 as one Molecule on ChemDraw's atom positions (SVG frame), bonds as ChemDraw stores them."""
    _, _, nodes, bonds = cdxml_bonds("ts_x1.0")
    ids = list(nodes)
    atoms = []
    for k, nid in enumerate(ids):
        (x, y), el, label = nodes[nid]
        atoms.append(Atom(k, nid, SYMBOL[el], x, y, num_h=1 if label == "OH" else 0))
    out = []
    for k, b in enumerate(bonds):
        a, e = ids.index(b["a"]), ids.index(b["b"])
        stereo = {"WedgeBegin": "wedge", "WedgedHashBegin": "hash"}.get(b["display"])
        ts = "hbond" if b["display2"] == "DottedHydrogen" else "partial" if "Dash" in (b["display"], b["display2"]) else None
        out.append(Bond(k, a, e, 2 if b["order"] == "1.5" else 1, stereo, False, ts=ts))
        out[-1].ts_id = b["id"]
    return Molecule("ts", atoms, out)


@pytest.fixture(scope="module")
def drawn():
    m = _molecule()
    d = Drawer(m, load_preset("acs1996"))
    return m, d, ts_summary("ts_x1.0")


@needs_refs
def test_dashed_bonds_match(drawn):
    """Every dash of the four partial single bonds: same count, ends within 0.1 pt."""
    m, d, ref = drawn
    rows = {r["bond"]: r for r in ref["partial"]}
    assert len(rows) == 4
    for b in m.bonds:
        if b.ts_id not in rows:
            continue
        g = d.bond_geometry(b)
        r = rows[b.ts_id]
        assert len(g.dashes) == (r["segments"] + 1) // 2, b.ts_id
        ref_spans, s = [], r["start"]
        for k, w in enumerate(r["dashes"]):
            ref_spans.append((s, s + w))
            s += w + (r["gaps"][k] if k < len(r["gaps"]) else 0)
        for (u0, u1), (r0, r1) in zip(g.dashes, ref_spans):
            assert abs(u0 - r0) < TOL and abs(u1 - r1) < TOL, (b.ts_id, g.dashes, ref_spans)


@needs_refs
def test_partial_double_matches(drawn):
    """The partial double bond: solid main line and the dashed second line (offset, insets, dashes)."""
    m, d, ref = drawn
    r = ref["partial_double"][0]
    b = next(b for b in m.bonds if b.ts_id == r["bond"])
    g = d.bond_geometry(b)
    assert g.main is not None
    (v, spans), = g.dashed_lines
    assert abs(v - r["inner_v"]) < TOL
    inner = r["inner"]
    assert len(spans) == (inner["segments"] + 1) // 2
    assert abs(spans[0][0] - inner["start"]) < TOL and abs(spans[-1][1] - inner["end"]) < TOL


@needs_refs
def test_hydrogen_bond_matches(drawn):
    """The hydrogen bond: stroke width, dash, both clipped ends, stroked from the H."""
    m, d, ref = drawn
    r = ref["hbond"][0]
    b = next(b for b in m.bonds if b.ts_id == r["bond"])
    g = d.bond_geometry(b)
    p = load_preset("acs1996").ts
    assert p.hbond_width == pytest.approx(r["stroke_width"], abs=0.01)
    assert p.hbond_dash == pytest.approx(r["dash"], abs=0.01)
    assert abs(g.hbond[0] - r["end_from_a"]) < TOL and abs(g.frame.L - g.hbond[1] - r["end_from_b"]) < TOL
    line = next(leaf for leaf in d.draw("ts").leaves() if getattr(leaf, "dash", None))
    h = m.atoms[b.a if m.atoms[b.a].element == "H" else b.b].p
    assert math.dist(line.points[0], h) < math.dist(line.points[-1], h)


PROBES = mr.REPO / "reference_renders" / "probes"


@needs_refs
def test_dash_rule_fits_every_reference_line():
    """ts.dash_length lies inside the interval the reference lines allow for the nearest-count rule, and
    dash_spans gives each line ChemDraw's count."""
    ref = ts_summary("ts_x1.0")
    lo, hi = ref["dash_rule"]
    assert lo < load_preset("acs1996").ts.dash_length < hi
    for r in ref["partial"] + [x["inner"] for x in ref["partial_double"]]:
        assert 2 * len(dash_spans(r["start"], r["end"], load_preset("acs1996").ts.dash_length)) - 1 == r["segments"]


PROBE_PRESETS = {"x1.0": "acs1996", "x0.8": "acs1996_x0.8", "x0.6": "acs1996_x0.6", "presentation_x1.0": "presentation_x1.0"}


@pytest.mark.parametrize("style,name", PROBE_PRESETS.items())
def test_dash_rule_on_the_style_probes(style, name):
    """The style probes' sweep (dashed C-C at 0.5-2.5 x the bond length, into labels, partial doubles): every line has
    the count dash_spans gives at the preset's dash_length, 1.3 x HashSpacing (style-spec.md §19)."""
    path = PROBES / f"style_probe_{style}.cdxml"
    if not path.exists():
        pytest.skip(f"no {path.name}")
    ref = ts_summary(path.stem, PROBES)
    lines = ref["partial"] + [x["inner"] for x in ref["partial_double"]]
    assert len(lines) >= 40
    lo, hi = ref["dash_rule_per_hash_spacing"]
    assert lo <= 1.3 <= hi
    p = load_preset(name)
    assert p.ts.dash_length == pytest.approx(1.3 * p.lengths.hash_spacing, abs=0.001)
    for r in lines:
        assert 2 * len(dash_spans(r["start"], r["end"], p.ts.dash_length)) - 1 == r["segments"], r
    for r in ref["hbond"]:
        if "missing" not in r:  # the 1.0 x copy's stroke is too short to follow
            assert r["stroke_width"] == pytest.approx(p.ts.hbond_width, abs=0.01)
            assert r["dash"] == pytest.approx(p.ts.hbond_dash, abs=0.03)


@pytest.mark.parametrize("style", PROBE_PRESETS)
def test_centered_partial_double_on_the_style_probes(style):
    """A partial double with no substituents isn't centered: the solid line on the axis, the dashed one a full spacing
    to the right of B -> E (+v), the whole bond long (style-spec.md §19)."""
    path = PROBES / f"style_probe_{style}.cdxml"
    if not path.exists():
        pytest.skip(f"no {path.name}")
    ref = ts_summary(path.stem, PROBES)
    centered = [x for x in ref["partial_double"] if x["inner"]["span"] > x["length"] - 0.05]
    assert len(centered) == 3
    for x in centered:
        assert x["main"][0] == pytest.approx(0, abs=0.01) and x["main"][1] == pytest.approx(x["length"], abs=0.01)
        assert x["inner_v"] > 0


@needs_refs
def test_partial_length_and_lips():
    """The user-drawn partial bonds are 1.5 x the bond length; the brackets keep ChemDraw's LipSize-60 lip."""
    ref = ts_summary("ts_x1.0")
    p = load_preset("acs1996")
    for r in ref["partial"] + ref["hbond"]:
        assert r["per_bond_length"] == pytest.approx(p.ts.partial_length, abs=0.005)
    for br in ref["brackets"]:
        assert br["lip_per_height"] == pytest.approx(p.polymer.lip_per_height, abs=0.0005)
        assert br["lip_size"] == str(p.cdxml.bracket_lip_size)
