"""New style presets (scripts/new_preset.py, style-spec.md §16): hold-out against the committed ACS
presets. The derivation rules run on x0.8 and x0.6 with no reference; the measuring methods run on
their references (skipped without reference_renders/), each role from the file that holds its
specimen; real probes of those settings, when saved, run the same comparison on one file."""

import math
import shutil
import sys
from pathlib import Path

import pytest
import yaml
from lxml import etree

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
import new_preset as np  # noqa: E402
from chemdraw_refs import probe  # noqa: E402

from chem_svg_cdxml import cdxml_writer  # noqa: E402
from chem_svg_cdxml import preset as preset_mod  # noqa: E402
from chem_svg_cdxml.figure import render_spec, spec_cdxml  # noqa: E402
from chem_svg_cdxml.preset import Preset  # noqa: E402
from chem_svg_cdxml.spec import load_spec  # noqa: E402

TARGETS = {"0.8": "acs1996_x0.8", "0.6": "acs1996_x0.6"}
MEASURED_TOL = 0.1  # M1's tolerance
PLACEMENT_TOL = 0.5
HAS_REFS = probe.REF_DIR.exists()
needs_refs = pytest.mark.skipif(not HAS_REFS, reason="no reference_renders/")
PROBES = REPO / "reference_renders" / "probes"
# Today's misses of the derivation rules:
KNOWN_DERIVED_MISSES = {"cdxml.resonance_box_pad"}  # 0.18 / 0.67 / 0.67 (not drawn; acs1996 yaml, approx)
# A measured value the committed presets don't follow: user decision 2026-10-24 scales ChemDraw's charge
# bars with k in the ACS family; a generated preset keeps what ChemDraw draws (user decision 2026-11-06),
# 2.733 / 1.798 against 3.148 / 2.361.
KNOWN_MEASURED_MISSES = {"charge.bar_length"}
# A real probe's signs and dots are drawn fresh, at 0.75 x LabelSize (style-spec.md §13.4); the ACS presets keep the
# references' symbols (m1_set_x*, mech_basic_x*, resonance_x*: 2.7 / 4.8 / 2.40 at x0.6), so a probe isn't compared on them
# (user decision 2026-11-25; its rule checks still hold them to each other). The values derived from the dots follow
# them (x0.8's fresh dots, 2026-12-02: radius 0.667 against 0.533, Lewis bond 21.0 against 19.5).
FRESH_SYMBOL_KEYS = {"charge.bar_length", "cdxml.charge_box_dx", "cdxml.electron_box_dx", "lone_pair.dot_radius", "lone_pair.dot_spacing",
                     "cdxml.lone_pair_box_reach", "cdxml.electron_box_reach", "lewis.bond_length"}


def _committed(name):
    raw = yaml.safe_load((np.PRESET_DIR / f"{name}.yaml").read_text())
    return raw, np.flat({k: v for k, v in raw.items() if k not in np.LISTS})


def _diffs(values, committed):
    """key -> |generated - committed|; lists compare element by element, the largest difference."""
    out = {}
    for key, val in values.items():
        got, want = val.value, committed[key]
        if key == "chair.vertices":
            out[key] = max(abs(a - b) for p, q in zip(got, want) for a, b in zip(p, q))
        elif isinstance(want, bool) or not isinstance(want, (int, float)):
            out[key] = 0.0 if got == want else float("inf")
        else:
            out[key] = abs(got - want)
    return out


def _known(name):
    """The settings and probe values as the committed preset has them: the derivation rules alone."""
    raw, flat = _committed(name)
    known = {k: probe.Value(flat[k], "probe", "hold-out: committed value") for k in (*probe.SETTINGS_KEYS, *probe.PROBE_KEYS)}
    for key in probe.OPTIONS:
        known[key] = probe.Value(flat[key], "option", "hold-out: committed value")
    return known


@pytest.mark.parametrize("name", TARGETS.values())
def test_derivation_rules_hold_out(name):
    """Derived values within 0.5 pt (placement) or 0.1 pt of the committed preset, the known misses excepted."""
    base_raw, base = np.base_values()
    known = _known(name)
    derived = probe.derive(base, base_raw["placement"], known)
    assert known.keys() | derived.keys() == _committed(name)[1].keys() - {"name", "scale"}
    d = _diffs(derived, _committed(name)[1])
    off = {k for k, v in d.items() if v > (PLACEMENT_TOL if k in base_raw["placement"] else MEASURED_TOL)}
    assert off == KNOWN_DERIVED_MISSES


@pytest.mark.parametrize("name", TARGETS.values())
def test_rules_hold_on_acs(name):
    """The rules the report checks a new style against, on the values they were fitted to."""
    _, flat = _committed(name)
    values = {k: probe.Value(v, "probe", "") for k, v in flat.items()}
    bad = [c for c in probe.rule_checks(values) if abs(c[1] - c[2]) > probe.RULE_TOL]
    assert [c[0] for c in bad] == ["charge.bar_length"]  # the k-scaled bars: KNOWN_MEASURED_MISSES


@pytest.mark.parametrize("scale", ["1.0", "0.8", "0.6"])
@needs_refs
def test_sign_sizes_follow_their_box(scale):
    """At one line width, ChemDraw's sign bars and rings depend on the symbol's box dx alone (style-spec.md §16);
    the plain signs and the circled ones have different boxes at x0.8 and x0.6."""
    syms = np.mr.charges_lewis(f"charges_lewis_x{scale}")["symbols"]
    assert len(syms) > 4
    for s in syms:
        if s.get("bar_length"):
            assert s["bar_length"] == pytest.approx(probe.bar_length_of_box(s["dx"], 0.6), abs=0.003), s
        if s.get("ring_radius"):
            assert s["ring_radius"] == pytest.approx(probe.ring_radius_of_box(s["dx"], 0.6), abs=0.03), s


def _check_measured(values, name, skip=frozenset()):
    base_raw, _ = np.base_values()
    assert values.keys() == _committed(name)[1].keys() - {"name", "scale"}
    d = _diffs(values, _committed(name)[1])
    off = {k for k, v in d.items() if k not in skip and v > (PLACEMENT_TOL if k in base_raw["placement"] else MEASURED_TOL)}
    assert off == (KNOWN_DERIVED_MISSES | KNOWN_MEASURED_MISSES) - skip


@needs_refs
@pytest.mark.parametrize("scale,name", TARGETS.items())
def test_methods_on_the_references(scale, name):
    """collect() on the references, role by role: each measured value within 0.1 pt of the committed preset."""
    values = np.collect(probe.references(scale), {"text.number_weight": "bold"})
    assert {k for k, v in values.items() if v.source == "settings"} == set(probe.SETTINGS_KEYS)
    assert {k for k, v in values.items() if v.source == "probe"} == set(probe.PROBE_KEYS)
    _check_measured(values, name)


@pytest.mark.parametrize("scale,name", TARGETS.items())
def test_real_probe_hold_out(scale, name):
    """A probe saved from ChemDraw with x<scale>'s settings: the same comparison, from one file, symbol sizes aside."""
    path = PROBES / f"style_probe_x{scale}.cdxml"
    if not path.exists():
        pytest.skip(f"no {path.name}: one ChemDraw round on the probe")
    sources = probe.single_file(path)
    values = np.collect(sources, {})
    _check_measured(values, name, skip=FRESH_SYMBOL_KEYS)
    bad = [c for c in probe.rule_checks(values, probe.circled_ring(sources["circled"])) if abs(c[1] - c[2]) > probe.RULE_TOL]
    assert bad == []


PRESENTATION = PROBES / "style_probe_presentation_x1.0.cdxml"  # LineWidth 2.16, LabelSize 18, bond 28.35; signs and dots drawn fresh
needs_presentation = pytest.mark.skipif(not PRESENTATION.exists(), reason="no presentation probe")


@needs_presentation
def test_another_line_width():
    """The first style at another line width (style-spec.md §16, Open 33): what follows LineWidth does so exactly,
    and every rule holds with its line-width term."""
    sources = probe.single_file(PRESENTATION)
    values = np.collect(sources, {})
    v = {k: x.value for k, x in values.items()}
    lw = v["lengths.line_width"]
    assert lw == 2.16
    bad = [c for c in probe.rule_checks(values, probe.circled_ring(sources["circled"])) if abs(c[1] - c[2]) > probe.RULE_TOL]
    assert bad == []
    for key, per_lw in (("lengths.hash_line_width", 1), ("arrow.heads.standard.head_length", 10), ("arrow.heads.large.head_length", 15),
                        ("curved_arrow.head_length", 8), ("equilibrium.shaft_spacing", 3), ("equilibrium.stagger", 1.5)):
        assert v[key] == pytest.approx(per_lw * lw, abs=0.02), key
    assert not probe.restyled_signs(values)
    assert v["cdxml.charge_box_dx"] == 13.5  # 0.75 x LabelSize: 24.3 had the signs been left as applying the style draws them
    assert v["lone_pair.dot_radius"] == pytest.approx(1.5, abs=0.01)
    ring = probe.circled_ring(sources["circled"])
    assert v["charge.circle_radius"] == pytest.approx(ring[1], abs=probe.RESTYLE_TOL)  # the derived ring is the one drawn


def test_text_pitch_follows_the_label_size():
    """Bond length and label size part in a new style; a text pitch goes with the text."""
    base_raw, base = np.base_values()
    known = {k: probe.Value(base[k], "settings", "") for k in base if k not in ("name", "scale")}
    known["lengths.bond_length"] = probe.Value(2 * base["lengths.bond_length"], "settings", "")
    known["text.label_size"] = probe.Value(3 * base["text.label_size"], "settings", "")
    for key in probe.SCALED + probe.SCALED_BY_LABEL + ("lewis.bond_length", "lone_pair.gap", "cdxml.lone_pair_box_reach", "charge.circle_radius",
                                                       "cdxml.circled_box_dx", "cdxml.electron_box_reach"):
        known.pop(key, None)
    out = probe.derive(base, base_raw["placement"], known)
    assert out["text.line_pitch_sub_upper"].value == pytest.approx(3 * base["text.line_pitch_sub_upper"])
    assert out["bracket.lip_length"].value == pytest.approx(2 * base["bracket.lip_length"])


@pytest.mark.parametrize("circled", [True, False])
def test_larger_style_signs_clear_bonds_and_stay_on_their_atom(circled):
    """presentation_x1.0's nitro group: signs clear the N=O, and each stays nearest its own atom, or ChemDraw
    rebinds it to the =O on open (Drawer._nearest_atom). The O- starts clear, so it keeps its corner."""
    from chem_svg_cdxml import chem
    from chem_svg_cdxml.charges import CHARGE_DOT_CLEARANCE
    from chem_svg_cdxml.draw_mol import Drawer
    from chem_svg_cdxml.preset import load_preset
    preset = load_preset("presentation_x1.0")
    mol = chem.from_smiles("C[N+](=O)[O-]", "nitro", preset.lengths.bond_length)
    mol.circled_charges = circled
    d = Drawer(mol, preset)
    d.draw("x")
    room = d._charge_room()
    assert room > 1
    for a in mol.atoms:
        if a.charge:
            p = d.charge_center(a.idx)
            assert d._nearest_atom(p) == a.idx
            assert d.charge_clearance(a.idx, d.charge_sign(a.idx).clash_segments(p)) >= CHARGE_DOT_CLEARANCE * room
            if a.charge < 0:
                assert p[1] < a.y  # above the O: its first corner


# --------------------------------------------------------------------------- the probe


def test_probe_holds_every_specimen(tmp_path):
    """The probe file: what the build measures must be there before anyone opens it in ChemDraw."""
    path = np.write_probe(tmp_path)
    root = etree.parse(str(path), np.PARSER).getroot()
    arrows = list(root.iter("arrow"))
    forward = [a.get("HeadSize") for a in arrows if a.get("ArrowheadHead") == "Full" and not a.get("ArrowheadTail")]
    assert forward[:2] == ["1000", "1500"]  # standard, then large
    assert any(a.get("ArrowShaftSpacing") for a in arrows)  # equilibrium
    assert any(a.get("ArrowheadTail") == "Full" for a in arrows)  # ↔
    symbols = {g.get("SymbolType") for g in root.iter("graphic")}
    assert {"Plus", "Minus", "CirclePlus", "CircleMinus", "LonePair", "Electron"} <= symbols
    assert sum(g.get("GraphicType") == "Bracket" for g in root.iter("graphic")) == 6  # resonance, two TSs
    assert any(a.get("ArrowheadType") == "Angle" for a in arrows)  # ⇒
    assert {a.get("NoGo") for a in arrows} >= {"Cross", "Hash"}
    assert {c.get("ArrowheadHead") for c in root.iter("curve")} >= {"Full", "HalfLeft", "HalfRight"}
    assert {"WedgeBegin", "WedgedHashBegin"} <= {b.get("Display") for b in root.iter("b")}
    labels = {("".join(s.text for s in n.find("t").iter("s")), n.find("t").get("LabelAlignment")) for n in root.iter("n")
              if n.find("t") is not None}
    assert {("NH", "Above"), ("NH", "Below"), ("NTs", "Above")} <= labels
    fonts = {f.get("id"): f.get("name") for f in root.find("fonttable")}
    assert {fonts[s.get("font")] for s in root.iter("s")} >= {"Helvetica", "Helvetica Bold", "Helvetica Oblique"}


def test_probe_sweeps_the_transition_state_bonds(tmp_path):
    """dash_sweep.yaml's seeds under the drawing, each swept bond at its multiples of the bond length
    (style-spec.md §19 Open), every copy clear of the others and of the drawing above."""
    path = np.write_probe(tmp_path)
    root = etree.parse(str(path), np.PARSER).getroot()
    page = root.find("page")
    bl = float(root.get("BondLength"))
    p = {n.get("id"): tuple(float(v) for v in n.get("p").split()) for n in root.iter("n")}

    def kind(b):
        return "hbond" if b.get("Display2") == "DottedHydrogen" else "double" if b.get("Order") == "1.5" else \
            "dash" if b.get("Display") == "Dash" else None
    swept = [(kind(b), round(math.dist(p[b.get("B")], p[b.get("E")]) / bl, 3)) for b in root.iter("b") if kind(b)]
    want_dash = sorted({*np.SWEEP["cc"], *np.SWEEP["co"], *np.SWEEP["cbr"], *np.SWEEP["cnh"]})
    assert sorted({m for k, m in swept if k == "dash"} & set(want_dash)) == want_dash
    assert sorted(m for k, m in swept if k == "dash").count(1.5) >= 4  # the three labels' copies and the TSs
    assert set(np.SWEEP["double"]) <= {m for k, m in swept if k == "double"}
    assert set(np.SWEEP["hbond"]) <= {m for k, m in swept if k == "hbond"}
    # the copies: one row band each, below everything the spec drew, none overlapping
    copies = page.findall("fragment")[-sum(len(v or [None]) for v in np.SWEEP.values()):]
    boxes = [tuple(float(v) for v in f.get("BoundingBox").split()) for f in copies]
    above = max(float(e.get("BoundingBox").split()[3]) for e in page if e.get("BoundingBox") and e not in copies)
    assert min(b[1] for b in boxes) > above
    for i, a in enumerate(boxes):
        for b in boxes[i + 1:]:
            assert a[2] < b[0] or b[2] < a[0] or a[3] < b[1] or b[3] < a[1], (a, b)
    assert float(page.get("BoundingBox").split()[3]) >= max(b[3] for b in boxes)


def _variant(tmp_path, attrs):
    """m1_set_x0.8 with its root attributes changed: a settings file whose drawing didn't follow."""
    root = etree.parse(str(probe.REF_DIR / "m1_set_x0.8.cdxml"), np.PARSER)
    for k, v in attrs.items():
        root.getroot().set(k, v)
    root.write(str(tmp_path / "m.cdxml"))
    shutil.copy(probe.REF_DIR / "m1_set_x0.8.svg", tmp_path / "m.svg")
    return {r: probe.Source("m", tmp_path) for r in probe.ROLES}


@needs_refs
def test_refuses_specimens_that_ignore_the_settings(tmp_path):
    src = _variant(tmp_path, {"BondLength": "20"})
    with pytest.raises(probe.MissingSpecimen, match="settings were not applied"):
        probe.check_restyled(src, probe.read_settings(src))


@needs_refs
def test_refuses_another_font(tmp_path):
    root = etree.parse(str(probe.REF_DIR / "m1_set_x0.8.cdxml"), np.PARSER)
    table = root.getroot().find("fonttable")
    etree.SubElement(table, "font", {"id": "999", "charset": "x-mac-roman", "name": "Arial"})
    root.getroot().set("LabelFont", "999")
    root.write(str(tmp_path / "m.cdxml"))
    with pytest.raises(probe.UnsupportedFont, match="Arial"):
        probe.read_settings({"settings": probe.Source("m", tmp_path)})


@needs_refs
def test_refuses_missing_specimens():
    only = probe.references("0.8")
    with pytest.raises(probe.MissingSpecimen, match="no circled|no Plus|circled sign"):
        probe.circled_ring(only["settings"])  # m1_set has no circled sign
    with pytest.raises(probe.MissingSpecimen, match="standard and"):
        probe._arrows(only["arrows"], only["arrows"])  # one head size only
    with pytest.raises(probe.MissingSpecimen, match="NH"):
        probe._nh(only["settings"])  # m1_set has no NH
    with pytest.raises(probe.MissingSpecimen):
        probe.single_file(REPO / "no_such_probe.cdxml")


@needs_refs
def test_header_from_any_file_without_the_references():
    """A preset's header template from a file by path, its caption fonts from the committed base
    template: the same bytes as the committed template of that scale."""
    got = np.header(probe.REF_DIR / "m1_set_x0.8.cdxml", font_source=np.HEADER_DIR / "acs1996.xml")
    assert got == (np.HEADER_DIR / "acs1996_x0.8.xml").read_bytes()


# --------------------------------------------------------------------------- a generated preset in use


SPECS = ["examples/m1/m1_smiles_x1.0.yaml", "examples/m1/m1_abbrev2_x1.0.yaml", "examples/m1/m1_charges_x1.0.yaml",
         "examples/m1/m1_chair_x1.0.yaml", "examples/m1/m1_lewis_x1.0.yaml", "examples/m2/m2_equilibrium_x1.0.yaml",
         "examples/m3/m3_radical_propagation_x1.0.yaml", "examples/m4/m4_resonance_x1.0.yaml", "examples/m4/m4_wrap_x1.0.yaml",
         "examples/m6/m6_suzuki_cycle_x1.0.yaml"]


@pytest.fixture
def generated(tmp_path, monkeypatch):
    """A preset written by new_preset from x0.8's values, in a temporary presets/: no ChemDraw file needed."""
    base_raw, base = np.base_values()
    known = _known("acs1996_x0.8")
    values = known | probe.derive(base, base_raw["placement"], known)
    pdir = tmp_path / "presets"
    (pdir / "cdxml").mkdir(parents=True)
    shutil.copy(np.PRESET_DIR / "acs1996.yaml", pdir)
    name = "holdout_x08"
    np.write_preset(name, values, None, "hold-out", pdir, pdir / "cdxml",
                    header_bytes=(np.HEADER_DIR / "acs1996_x0.8.xml").read_bytes())
    monkeypatch.setattr(preset_mod, "PRESET_DIR", pdir)
    monkeypatch.setattr(cdxml_writer, "HEADER_DIR", pdir / "cdxml")
    cdxml_writer.load_nicknames.cache_clear()
    yield name, pdir
    cdxml_writer.load_nicknames.cache_clear()
    preset_mod.load_preset.cache_clear()


@pytest.mark.parametrize("spec", ["examples/m1/m1_abbrev2_x1.0.yaml", "examples/m3/m3_radical_propagation_x1.0.yaml",
                                  "examples/m4/m4_resonance_x1.0.yaml", "examples/m1/m1_charges_x1.0.yaml"])
def test_preset_built_from_the_real_probe(tmp_path, monkeypatch, spec):
    """write_preset on a real re-saved probe, its header included: it draws and exports, and the CDXML
    states the probe's settings with the caption fonts present."""
    path = PROBES / "style_probe_x0.8.cdxml"
    if not path.exists():
        pytest.skip(f"no {path.name}: one ChemDraw round on the probe")
    pdir = tmp_path / "presets"
    (pdir / "cdxml").mkdir(parents=True)
    shutil.copy(np.PRESET_DIR / "acs1996.yaml", pdir)
    np.write_preset("from_probe", np.collect(probe.single_file(path), {}), path, path.name, pdir, pdir / "cdxml")
    monkeypatch.setattr(preset_mod, "PRESET_DIR", pdir)
    monkeypatch.setattr(cdxml_writer, "HEADER_DIR", pdir / "cdxml")
    for f in (preset_mod.load_preset, cdxml_writer.load_nicknames):
        f.cache_clear()
    raw = yaml.safe_load((REPO / spec).read_text())
    raw["preset"] = "from_probe"
    out = tmp_path / Path(spec).name
    out.write_text(yaml.safe_dump(raw, allow_unicode=True))
    render_spec(out)
    root = etree.fromstring(spec_cdxml(out, warn=lambda m: None).encode(), np.PARSER)
    assert root.get("BondLength") == "11.52"
    assert {f.get("name") for f in root.find("fonttable")} >= {"Helvetica", "Helvetica Bold", "Helvetica Oblique"}
    for f in (preset_mod.load_preset, cdxml_writer.load_nicknames):
        f.cache_clear()


def test_generated_preset_lists_its_derived_values(generated):
    name, pdir = generated
    p = Preset.model_validate(yaml.safe_load((pdir / f"{name}.yaml").read_text()))
    assert "scheme.arrow_gap" in p.derived and "lengths.bond_length" not in p.derived
    text = (pdir / f"{name}.yaml").read_text()
    assert "derived from acs1996" in text and "hold-out: committed value" in text


@pytest.mark.parametrize("spec", SPECS)
def test_generated_preset_renders_and_exports(generated, tmp_path, spec):
    """Every spec kind draws at a generated preset and exports CDXML, abbreviations by generated fragments."""
    name, _ = generated
    raw = yaml.safe_load((REPO / spec).read_text())
    raw["preset"] = name
    path = tmp_path / Path(spec).name
    path.write_text(yaml.safe_dump(raw, allow_unicode=True))
    load_spec(path)
    render_spec(path)
    root = etree.fromstring(spec_cdxml(path, warn=lambda m: None).encode(), np.PARSER)
    assert float(root.get("BondLength")) == pytest.approx(11.52)


def test_larger_style_curved_arrows_end_inside_their_heads(tmp_path):
    """presentation_x1.0's E2 chair: a short arrow whose end bent more than its 17 pt head showed its stroke leaving the
    head's side and hooking back (arrow_fit.head_spill). Every arrow now ends inside its head."""
    import re
    from chem_svg_cdxml import arrow_fit, figure
    from chem_svg_cdxml.preset import load_preset
    src = Path(__file__).resolve().parents[1] / "examples" / "m3" / "m3_e2_chair_x1.0.yaml"
    spec = tmp_path / "e2.yaml"
    spec.write_text(re.sub(r"^preset: .*$", "preset: presentation_x1.0", src.read_text(), flags=re.M))
    curved = figure.build_figure(spec).scheme.curved
    assert len(curved) == 3
    stroke = load_preset("presentation_x1.0").curved_arrow.stroke_width
    assert [round(arrow_fit.head_spill(a), 2) for a in curved if arrow_fit.head_spill(a) > stroke] == []


def test_build_out_dir_writes_a_project_style(tmp_path, capsys):
    """`build --out-dir`: the preset and its cdxml/ land in a project folder, not presets/, and a spec there
    uses it by path (references/extending.md)."""
    path = PROBES / "style_probe_x0.8.cdxml"
    if not path.exists():
        pytest.skip(f"no {path.name}: one ChemDraw round on the probe")
    styles = tmp_path / "styles"
    assert np.main(["build", "--name", "mine", "--probe", str(path), "--out-dir", str(styles)]) == 0
    assert {p.name for p in (styles / "cdxml").iterdir()} == {"mine.xml", "mine.nicknames.xml"}
    assert not (np.PRESET_DIR / "mine.yaml").exists() and not (np.HEADER_DIR / "mine.xml").exists()
    raw = yaml.safe_load((REPO / "examples/m1/m1_abbrev2_x1.0.yaml").read_text())
    raw["preset"] = "styles/mine.yaml"
    spec = tmp_path / "fig.yaml"
    spec.write_text(yaml.safe_dump(raw, allow_unicode=True))
    render_spec(spec)
    root = etree.fromstring(spec_cdxml(spec, warn=lambda m: None).encode(), np.PARSER)
    assert root.get("BondLength") == "11.52"
    cdxml_writer.load_nicknames.cache_clear()
