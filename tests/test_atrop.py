"""Atropisomers (atrop.py; style-spec.md §24): the marks against atrop_x1.0, the configuration read back from our
CDXML by RDKit under turns and flips, the layout, the bold double's second line, shared rings, the refusals."""

import math

import pytest
import yaml
from rdkit import Chem, RDLogger
from rdkit.Chem import rdCIPLabeler

import measure_refs as mr
from cdxml_helpers import _check_structure
from chem_svg_cdxml.draw_mol import Drawer
from chem_svg_cdxml.figure import spec_cdxml
from chem_svg_cdxml.preset import load_preset
from chem_svg_cdxml.spec import Spec, load_spec
from chem_svg_cdxml.species import molecules

RDLogger.DisableLog("rdApp.*")
EXAMPLE = mr.REPO / "examples/m1/m1_atrop_x1.0.yaml"
PRESET = load_preset("acs1996")
L = PRESET.lengths
needs_refs = pytest.mark.skipif(not (mr.REF_DIR / "atrop_x1.0.cdxml").exists(), reason="reference_renders/ absent")
WANT = {"Ra": "M", "Sa": "P", "M": "M", "P": "P"}


@pytest.fixture(scope="module")
def example():
    spec = load_spec(EXAMPLE)
    return dict(zip(spec.species, molecules(spec, EXAMPLE.parent)))


def _labels(cdxml: str) -> list[list[str]]:
    """RDKit's P / M per drawn molecule, left to right."""
    mols = list(Chem.MolsFromCDXML(cdxml))
    mols = sorted(mols, key=lambda m: m.GetConformer().GetPositions()[:, 0].mean())
    out = []
    for m in mols:
        rdCIPLabeler.AssignCIPLabels(m)
        out.append([b.GetProp("_CIPCode") for b in m.GetBonds() if b.HasProp("_CIPCode") and b.GetStereo()
                    in (Chem.BondStereo.STEREOATROPCW, Chem.BondStereo.STEREOATROPCCW)])
    return out


def _marks(m):
    """Each bold edge's midpoint and each wedge's narrow / wide atom, relative to the axis's midpoint, per bond length."""
    a, b = m.atrop[0]["axis"]
    c = ((m.atoms[a].x + m.atoms[b].x) / 2, (m.atoms[a].y + m.atoms[b].y) / 2)

    def rel(p):
        return (round((p[0] - c[0]) / L.bond_length, 2), round((p[1] - c[1]) / L.bond_length, 2))
    bold = sorted(rel(((m.atoms[x.a].x + m.atoms[x.b].x) / 2, (m.atoms[x.a].y + m.atoms[x.b].y) / 2))
                  for x in m.bonds if x.persp == "bold")
    wedges = sorted((rel(m.atoms[x.a].p), rel(m.atoms[x.b].p)) for x in m.bonds if x.persp == "wedge")
    return bold, wedges, sorted(rel(at.p) for at in m.atoms)


def _ref_marks():
    """_marks of each atrop_x1.0 drawing, left to right (CDXML coordinates are y down, as ours)."""
    from lxml import etree
    root = etree.parse(str(mr.REF_DIR / "atrop_x1.0.cdxml"), etree.XMLParser(load_dtd=False, no_network=True)).getroot()
    from chemdraw_refs.atrop import atrop_summary
    summary = atrop_summary()
    bl = float(root.get("BondLength"))
    out = []
    for d in summary["drawings"]:
        f = next(fr for fr in root.iter("fragment") if fr.get("id") == d["fragment"])
        p = {n.get("id"): tuple(float(v) for v in n.get("p").split()) for n in f.findall("n")}
        a, b = d["axis"]
        c = ((p[a][0] + p[b][0]) / 2, (p[a][1] + p[b][1]) / 2)

        def rel(q):
            return (round((q[0] - c[0]) / bl, 2), round((q[1] - c[1]) / bl, 2))
        bold, wedges = [], []
        for x in f.findall("b"):
            B, E, disp = x.get("B"), x.get("E"), x.get("Display", "")
            if disp == "Bold":
                bold.append(rel(((p[B][0] + p[E][0]) / 2, (p[B][1] + p[E][1]) / 2)))
            elif disp in ("WedgeBegin", "WedgeEnd"):
                narrow, wide = (B, E) if disp == "WedgeBegin" else (E, B)
                wedges.append((rel(p[narrow]), rel(p[wide])))
        out.append((min(p[i][0] for i in p), (sorted(bold), sorted(wedges), sorted(rel(q) for q in p.values()))))
    return [m for _, m in sorted(out)]


@needs_refs
def test_reference_halves_and_labels():
    """atrop_x1.0: both halves marked on opposite sides, the edge parallel to the axis, ChemDraw's AS = RDKit's."""
    from chemdraw_refs.atrop import atrop_summary
    s = atrop_summary()
    assert len(s["drawings"]) == 4
    for d in s["drawings"]:
        assert d["halves_opposite"]
        assert all(h["edge_angle_to_axis_deg"] < 0.1 and h["wedges_beside"] == 2 and h["wedges_wide_at_bold"]
                   for h in d["halves"])
        assert d["ChemDraw_AS"] in (None, d["RDKit"])
    ink = s["ink"]["bold_double_second_line"]
    assert abs(ink["offset_mean"] - ink["model_offset"]) < 0.01
    assert ink["trim"][0] > ink["model_trim"] - 0.01 and ink["trim"][1] < ink["model_trim"] + 0.01


@needs_refs
def test_marks_as_reference(example):
    """The first four species are atrop_x1.0's drawings: the same atoms, bold edges and wedges, relative to the axis."""
    ref = _ref_marks()
    ours = [_marks(example[n]) for n in ("r_binol", "s_binol", "s_binap", "dimethylbiphenyl")]
    assert ours == ref  # left to right: (R)-BINOL (ChemDraw's M), (S)-BINOL, BINAP (P), the biphenyl (RDKit's M)


def test_config_round_trip(tmp_path):
    """RDKit reads our CDXML back as the spec's configuration, under turns and flips (the phosphoric acid's axis
    is in a 7-ring, which RDKit doesn't read back: left out)."""
    base = yaml.safe_load(EXAMPLE.read_text())
    base["species"].pop("r_phosphoric_acid")
    for variant in ({}, {"flip_h": True}, {"flip_v": True}, {"rotate": 45}, {"rotate": 180, "flip_h": True}):
        spec = {"preset": "acs1996", "species": {}}
        for name, sp in base["species"].items():
            sp = dict(sp)
            o = dict(sp.get("orientation") or {})
            o.update(variant)
            sp["orientation"] = o
            spec["species"][name] = sp
        path = tmp_path / "v.yaml"
        path.write_text(yaml.safe_dump(spec, sort_keys=False))
        got = _labels(spec_cdxml(path, warn=lambda m: None))
        want = [[WANT[ax["config"]] for ax in sp["axial"]] for sp in base["species"].values()]
        assert got == want, variant


def test_layout_syn_vertical(example):
    """BINOL: the axis vertical, a on top, both OH's on the right (syn); the biphenyl's methyls anti."""
    m = example["r_binol"]
    a, b = m.atrop[0]["axis"]
    assert abs(m.atoms[a].x - m.atoms[b].x) < 1e-6 and m.atoms[a].y < m.atoms[b].y
    oxygens = [at for at in m.atoms if at.element == "O"]
    assert all(o.x > m.atoms[a].x + 10 for o in oxygens)
    d = example["dimethylbiphenyl"]
    methyls = [at for at in d.atoms if at.element == "C" and d.degree(at.idx) == 1]
    cy = sum(at.y for at in d.atoms) / len(d.atoms)
    assert sorted(at.y > cy for at in methyls) == [False, True]


def test_bold_double_second_line(example):
    """The bold edge is a double bond (a Kekulé form chosen for it), its second line at bond_spacing +
    (bold_width - line_width) / 2, trimmed by that x tan 30 at each end (atrop_x1.0)."""
    m = example["r_binol"]
    d = Drawer(m, PRESET)
    off = L.bond_spacing + (L.bold_width - L.line_width) / 2
    bolds = [x for x in m.bonds if x.persp == "bold"]
    assert len(bolds) == 2 and all(x.order == 2 for x in bolds)
    for x in bolds:
        g = d.bond_geometry(x)
        (v, u0, u1), = g.lines
        assert abs(abs(v) - off) < 1e-6
        trim = off * math.tan(math.radians(30))
        assert abs(u0 - trim) < 0.01 and abs(g.frame.L - u1 - trim) < 0.01


def test_wedges_narrow_away_from_bold(example):
    for name in ("r_binol", "s_binap", "dimethylbiphenyl", "r_phosphoric_acid"):
        m = example[name]
        bold_atoms = {i for x in m.bonds if x.persp == "bold" for i in (x.a, x.b)}
        wedges = [x for x in m.bonds if x.persp == "wedge"]
        assert wedges and all(x.b in bold_atoms and x.a not in bold_atoms for x in wedges), name


def test_terphenyl_shared_ring_marked_once(example):
    """Two axes through one middle ring: it gets one bold edge; three bold edges in all."""
    m = example["terphenyl"]
    assert len([x for x in m.bonds if x.persp == "bold"]) == 3
    assert len(m.atrop) == 2


def test_phosphoric_acid_upright(example):
    m = example["r_phosphoric_acid"]
    a, b = m.atrop[0]["axis"]
    assert abs(m.atoms[a].x - m.atoms[b].x) < 1e-6 and m.atoms[a].y < m.atoms[b].y
    assert len([x for x in m.bonds if x.persp == "bold"]) == 2


def test_enantiomers_mirror_marks(example):
    """(R)- and (S)-BINOL share a layout; their marks are on opposite sides."""
    r, s = _marks(example["r_binol"]), _marks(example["s_binol"])
    assert r != s
    assert sorted(p[0] > 0 for p in r[0]) == sorted(p[0] < 0 for p in s[0])


def test_cdxml_structure():
    _check_structure(spec_cdxml(EXAMPLE, warn=lambda m: None))


@pytest.mark.parametrize("kw, msg", [
    ({"smiles": "Cc1cccc(C)[c:1]1-[c:2]1ccccc1C", "axial": [{"axis": "1-2", "config": "Ra"}]}, "no axial chirality"),
    ({"smiles": "C[C:1](=O)[N:2](C)c1ccccc1C", "axial": [{"axis": "1-2", "config": "Ra"}]}, "two ring neighbours"),
    ({"smiles": "c1ccc[c:1]c1-[c:2]1ccccc1C", "axial": [{"axis": "1-3", "config": "Ra"}]}, "no atom has map number 3"),
])
def test_refusals(kw, msg):
    spec = Spec.model_validate({"preset": "acs1996", "species": {"x": kw}})
    with pytest.raises(ValueError, match=msg):
        molecules(spec, mr.REPO)


@pytest.mark.parametrize("extra", [{"chair": True}, {"lewis": True}, {"aromatic_circles": True}])
def test_schema_clashes(extra):
    with pytest.raises(ValueError, match="axial can't be combined"):
        Spec.model_validate({"preset": "acs1996", "species": {"x": {
            "smiles": "Oc1ccc2ccccc2[c:1]1-[c:2]1c(O)ccc2ccccc12", "axial": [{"axis": "1-2", "config": "Ra"}], **extra}}})


def test_written_kekule_kept():
    """A Kekulé SMILES keeps its bonds: the carbanion contributor's bold edge stays single (C3 carries the charge)."""
    path = mr.REPO / "tests/specs/atrop_resonance_x1.0.yaml"
    spec = load_spec(path)
    from chem_svg_cdxml.species import scheme_molecules
    mols = scheme_molecules(spec, path.parent)
    carb = mols["carbanion"]
    c7 = next(a.idx for a in carb.atoms if a.map == 7)
    bold = [x for x in carb.bonds if x.persp == "bold"]
    assert any(c7 in (x.a, x.b) and x.order == 1 for x in bold)
    oxide = mols["oxide"]
    assert any(x.order == 2 for x in oxide.bonds if x.persp == "bold")


@pytest.mark.parametrize("name", ["step", "mech", "resonance", "cycle"])
def test_context_specs_validate(name):
    from validate import validate
    path = mr.REPO / f"tests/specs/atrop_{name}_x1.0.yaml"
    problems = validate(path)
    assert not [p for p in problems if not str(p).startswith("formula")], problems
