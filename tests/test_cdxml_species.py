"""CDXML export, phase 1 (style-spec.md §13): M1 species.

- DTD: the references are validated first, to show that a ChemDraw file passes; then our exports.
- RDKit round trip: every exported species reads back (Chem.MolsFromCDXML) as its spec's
  canonical SMILES, so stereo, charges and H counts survive.
- Reference diff: each M1 reference's templates at ChemDraw's coordinates, exported and compared
  node by node with the reference CDXML: elements, H counts, charges, bond orders and wedges,
  label text and justification, and within 0.1 pt label p and BoundingBox and the fragment box.
  The charge sign's center is hand-placed (CLAUDE.md), so it and a box it extends only have to
  be within CHARGE_TOL of ChemDraw's.
- Header templates (presets/cdxml/, scripts/cdxml_headers.py) against the presets and the other
  references at each scale.
"""

import math

import pytest
import yaml
from lxml import etree
from rdkit import Chem
from test_m1_vs_chemdraw import REFS

import measure_refs as mr
from chem_svg_cdxml import chem
from chem_svg_cdxml.cdxml_writer import HEADER_DIR
from chem_svg_cdxml.figure import spec_cdxml
from chem_svg_cdxml.geometry import sub
from chem_svg_cdxml.preset import load_preset
from chem_svg_cdxml.spec import load_spec

from cdxml_helpers import (
    ABBREV_REFS, CHARGE_TOL, DTD_PATH, PARSER, REFERENCE_DTD_GAPS, SPECS, STYLE_ATTRS, TOL, _canonical, _check_structure, _text, _xy, _xy4,
    dtd_errors, exported, needs_dtd, needs_refs, reference_export, reference_pairs,
)


@needs_dtd
@pytest.mark.parametrize("ref", mr.all_names() if mr.REF_DIR.exists() else [])
def test_chemdraw_references_validate(ref):
    """Calibration: ChemDraw's own files pass, up to the DTD's known gaps and a reference's own
    deviations (REFERENCE_DTD_GAPS: ts_x1.0's hydrogen bond between two fragments)."""
    errors = dtd_errors(etree.parse(str(mr.REF_DIR / f"{ref}.cdxml"), PARSER))
    assert [e for e in errors if e not in REFERENCE_DTD_GAPS.get(ref, set())] == []


@needs_dtd
@pytest.mark.parametrize("spec", SPECS)
def test_spec_exports_validate(spec):
    _check_structure(exported(spec))


@needs_dtd
@pytest.mark.parametrize("ref", REFS + ABBREV_REFS)
def test_reference_exports_validate(ref):
    _check_structure(reference_export(ref))


@pytest.mark.parametrize("spec", SPECS)
def test_rdkit_round_trip(spec):
    species = yaml.safe_load((mr.REPO / spec).read_text())["species"]
    got = [Chem.MolToSmiles(m) for m in Chem.MolsFromCDXML(exported(spec))]
    assert got == [_canonical(sp["smiles"]) for sp in species.values()]


def test_round_trip_sees_wedges():
    """The round trip is sensitive to stereo: alanine with its hash turned to a wedge reads
    back as the other enantiomer."""
    text = exported("examples/m1/m1_smiles_x1.0.yaml")
    assert text.count('Display="WedgedHashBegin"') == 1
    flipped = Chem.MolToSmiles(Chem.MolsFromCDXML(text.replace("WedgedHashBegin", "WedgeBegin"))[2])
    assert flipped == _canonical("C[C@H](N)C(=O)O")


def test_species_export_is_silent():
    """Since phase 4b every drawn charge, dot and Lewis bond is written, and atom maps are neither
    written nor reported (user decision 2026-12-01)."""
    for spec in ("examples/m1/m1_charges_x1.0.yaml", "examples/m1/m1_lewis_assigned_x1.0.yaml"):
        msgs = []
        spec_cdxml(mr.REPO / spec, warn=msgs.append)
        assert msgs == [], msgs


def _species_frags(text: str) -> list:
    return etree.fromstring(text.encode()).find("page").findall("fragment")


def _symbols(frag, kind=None) -> list:
    return [g for g in frag.findall("graphic") if g.get("GraphicType") == "Symbol"
            and (kind is None or g.get("SymbolType") == kind)]


def test_charge_objects():
    """§13.4 on m1_charges_x1.0: circled signs are ChemDraw's CirclePlus / CircleMinus bound to
    the node, box dx cdxml.circled_box_dx; 2+ / 2- and the +3 label are one free <t> with
    InterpretChemically="no" and no symbol (ChemDraw rebinds any sign symbol), the node
    keeping its SMILES Charge; CH2's two
    unpaired electrons are two bound Electron symbols with Radical="Singlet", as ChemDraw wrote
    them."""
    text = exported("examples/m1/m1_charges_x1.0.yaml")
    root = etree.fromstring(text.encode())
    frags = dict(zip(load_spec(mr.REPO / "examples/m1/m1_charges_x1.0.yaml").species, _species_frags(text)))
    cx = load_preset("acs1996").cdxml
    nitro = _symbols(frags["nitromethane"])
    assert sorted(g.get("SymbolType") for g in nitro) == ["CircleMinus", "CirclePlus"]
    for g in nitro:
        x0, _, x1, _ = _xy4(g.get("BoundingBox"))
        assert round(x0 - x1, 3) == cx.circled_box_dx and g.find("represent").get("attribute") == "Charge"
    assert [g.get("SymbolType") for g in _symbols(frags["plain"])] == ["Plus", "Minus"] or \
        sorted(g.get("SymbolType") for g in _symbols(frags["plain"])) == ["Minus", "Plus"]
    texts = root.find("page").findall("t")
    for name, charge in (("iron", "2"), ("oxide", "-2"), ("iron_iii", "2")):
        (n,) = frags[name].findall("n")
        assert n.get("Charge") == charge and not _symbols(frags[name])
    assert sorted("".join(x.text for x in t.iter("s")) for t in texts) == ["+3", "2+", "2\u2212"]
    assert {t.get("InterpretChemically") for t in texts} == {"no"}
    (ch2,) = frags["methylene"].findall("n")
    assert ch2.get("Radical") == "Singlet"
    assert [g.find("represent").get("object") for g in _symbols(frags["methylene"], "Electron")] == [ch2.get("id")] * 2


def test_lewis_objects():
    """§13.4: every atom labeled; dots form: bonds Visible="no" and each shared column a free
    LonePair; lines form: visible bonds, no shared pairs; assigned pairs free LonePairs, an odd
    assigned electron a filled oval (ChemDraw makes any Electron near a node a radical);
    oxidation states free <t>s, Charge unchanged."""
    dots = _species_frags(exported("examples/m1/m1_lewis_x1.0.yaml"))
    lines = _species_frags(exported("examples/m1/m1_lewis_lines_x1.0.yaml"))
    for fd, fl in zip(dots, lines):
        assert all(n.find("t") is not None for n in fd.findall("n"))
        assert all(b.get("Visible") == "no" for b in fd.findall("b"))
        assert all(b.get("Visible") is None for b in fl.findall("b"))
        free = [g for g in _symbols(fd, "LonePair") if g.find("represent") is None]
        assert len(free) == sum(int(b.get("Order", "1")) for b in fd.findall("b"))
        assert all(g.find("represent") is not None for g in _symbols(fl))
    assigned = etree.fromstring(exported("examples/m1/m1_lewis_assigned_x1.0.yaml").encode())
    frags = dict(zip(load_spec(mr.REPO / "examples/m1/m1_lewis_assigned_x1.0.yaml").species,
                     assigned.find("page").findall("fragment")))
    assert all(n.get("Radical") is None for f in frags.values() for n in f.findall("n"))
    assert not _symbols(frags["hcn"], "Electron")
    ovals = [g for g in frags["hcn"].findall("graphic") if g.get("GraphicType") == "Oval"]
    assert len(ovals) == 4 and all(g.get("OvalType") == "Circle Filled" for g in ovals)
    assert all(n.get("Charge") is None for n in frags["methanol"].findall("n"))
    assert not [g for g in _symbols(frags["methanol"]) if g.get("SymbolType") in ("Plus", "Minus")]
    texts = sorted("".join(x.text for x in t.iter("s")) for t in assigned.find("page").findall("t"))
    assert texts == sorted(["2\u2212"] * 3 + ["+"] * 6)  # CH3OH: C, O 2-, four H +; H2O: O 2-, two H +


@pytest.mark.parametrize("form", ["m1_lewis_geometry_x1.0", "m1_lewis_geometry_lines_x1.0"])
def test_lewis_geometry_objects(form):
    """VSEPR Lewis structures (2026-12-01): each atom's bound LonePairs match its lone pairs,
    each is its two dot centers (dot_spacing apart, so diagonal pairs keep their tilt), and
    5- and 6-coordinate nodes keep every bond."""
    spec = load_spec(mr.REPO / f"examples/m1/{form}.yaml")
    spacing = load_preset(spec.preset).lone_pair.dot_spacing
    frags = dict(zip(spec.species, _species_frags(exported(f"examples/m1/{form}.yaml"))))
    want = {"nitrate": 8, "so2": 5, "xef2": 9, "xef4": 14, "sf6": 18, "pcl5": 15, "triiodide": 9,
            "water_bent": 2, "nitrite_linear": 6, "ammonia_trigonal": 1}
    for name, n in want.items():
        f = frags[name]
        bound = [g for g in _symbols(f, "LonePair") if g.find("represent") is not None]
        assert len(bound) == n, name
        for g in bound:
            x0, y0, x1, y1 = _xy4(g.get("BoundingBox"))
            assert math.dist((x0, y0), (x1, y1)) == pytest.approx(spacing, abs=0.02), name
    tilted = [g for g in _symbols(frags["bf3"], "LonePair") if g.find("represent") is not None
              and min(abs(a - b) for a, b in zip(_xy4(g.get("BoundingBox"))[:2], _xy4(g.get("BoundingBox"))[2:])) > 0.5]
    assert tilted  # the F pairs on 30 degree bonds turn with them
    assert len(frags["pcl5"].findall("b")) == 5 and len(frags["sf6"].findall("b")) == 6



def test_lewis_interhalogen_objects():
    """Hypervalent halogen centres (C3): each node keeps every bond and NumHydrogens 0, and its
    bound LonePairs match the lone pairs (ClF3: Cl 2 and 3 x 3 on the F; IF7: 7 x 3, I none)."""
    form = "examples/m1/m1_lewis_interhalogens_x1.0.yaml"
    spec = load_spec(mr.REPO / form)
    frags = dict(zip(spec.species, _species_frags(exported(form))))
    want = {"clf3": (3, 11), "brf3": (3, 11), "brf5": (5, 16), "if7": (7, 21), "ibr2": (2, 9), "icl4": (4, 14)}
    for name, (bonds, pairs) in want.items():
        f = frags[name]
        assert len(f.findall("b")) == bonds, name
        assert len([g for g in _symbols(f, "LonePair") if g.find("represent") is not None]) == pairs, name
        assert all(n.get("NumHydrogens") == "0" for n in f.findall("n")), name
    # read back unsanitized (RDKit allows Cl and Br one bond): the species as written
    got = []
    for m in Chem.MolsFromCDXML(exported(form), sanitize=False):
        m.UpdatePropertyCache(strict=False)
        got.append(Chem.MolToSmiles(m))
    assert sorted(got) == sorted(Chem.MolToSmiles(chem.parse_smiles(sp.smiles, hypervalent=True))
                                 for sp in spec.species.values())

@needs_refs
@pytest.mark.parametrize("scale", ["x1.0", "x0.8", "x0.6"])
def test_charges_lewis_reference_keeps_our_lewis(scale, tmp_path):
    """charges_lewis_x* is the user's edit of cdxml_gate.py --lewis-draft (2026-10-28): its Lewis
    rows kept every atom and dot where the draft put them. Our draft today still puts them there
    (nodes and LonePair / Electron dot centers within 0.015 pt, the files' two decimals), so the reference approves them."""
    import cdxml_gate
    ours = etree.parse(str(cdxml_gate.lewis_draft(tmp_path)[["x1.0", "x0.8", "x0.6"].index(scale)])).getroot()
    ref = etree.parse(str(mr.REF_DIR / f"charges_lewis_{scale}.cdxml")).getroot()
    skip = len(cdxml_gate.DRAFT_CHARGES)  # row 1: the user's charges

    def items(root):  # per structure, nodes and dot centers relative to its node centroid (rows may shift)
        out = []
        for f in root.find("page").findall("fragment")[skip:]:
            pts_ = [_xy(n.get("p")) for n in f.findall("n")]
            o = (sum(q[0] for q in pts_) / len(pts_), sum(q[1] for q in pts_) / len(pts_))
            for g in f.findall("graphic"):
                if g.get("SymbolType") == "LonePair":
                    b = _xy4(g.get("BoundingBox"))
                    pts_ += [b[:2], b[2:]]
                elif g.get("SymbolType") == "Electron" or g.get("GraphicType") == "Oval":  # odd electrons: ovals now
                    pts_.append(_xy(g.get("BoundingBox")))
            out.append([sub(q, o) for q in pts_])
        return out
    got_all, want_all = items(ours), items(ref)
    assert len(got_all) == len(want_all)
    for got, want in zip(got_all, want_all):
        assert len(got) == len(want)
        assert all(min(math.dist(w, g) for g in got) < 0.015 for w in want)


@needs_refs
@pytest.mark.parametrize("ref", REFS + ABBREV_REFS)
def test_reference_diff(ref):
    bad, nums = reference_pairs(ref)
    tol = {"charge center": CHARGE_TOL, "fragment box (with a charge)": CHARGE_TOL}
    bad += [f"{c} [{k}]: ChemDraw {a} ours {b} (diff {b - a:+.3f})" for c, k, a, b in nums if abs(b - a) > tol.get(c, TOL)]
    assert not bad, "\n".join(bad)
    assert any(c == "label p" for c, *_ in nums) or ref == "double_bonds_x1.0"
    if ref.startswith("abbrev_"):  # all 21 keys, both forms
        assert sum(c == "nickname atoms" for c, *_ in nums) > 300


def _header(preset: str):
    return etree.parse(str(HEADER_DIR / f"{preset}.xml"), PARSER).getroot()


@pytest.mark.parametrize("preset", ["acs1996", "acs1996_x0.8", "acs1996_x0.6"])
def test_header_matches_preset(preset):
    root, p = _header(preset), load_preset(preset)
    assert float(root.get("BondLength")) == pytest.approx(p.lengths.bond_length, abs=0.005)
    assert float(root.get("LineWidth")) == p.lengths.line_width
    assert float(root.get("BoldWidth")) == pytest.approx(p.lengths.bold_width)
    assert float(root.get("HashSpacing")) == pytest.approx(p.lengths.hash_spacing)
    assert float(root.get("MarginWidth")) == pytest.approx(p.lengths.margin_width)
    assert float(root.get("BondSpacing")) / 100 == p.ratios.bond_spacing_fraction
    assert float(root.get("LabelSize")) == p.text.label_size
    assert float(root.get("CaptionSize")) == p.text.caption_size
    assert float(root.get("ChainAngle")) == p.angles.chain_angle
    fonts = {f.get("id"): f.get("name") for f in root.iter("font")}
    assert fonts[root.get("LabelFont")] == fonts[root.get("CaptionFont")] == p.font_family
    assert all(root.get(k) is None for k in ("CreationProgram", "Name", "BoundingBox"))
    assert root.find("page").get("id") is None
    assert len(root.find("page")) == 0


@needs_refs
@pytest.mark.parametrize("preset,scale", [("acs1996", "1.0"), ("acs1996_x0.8", "0.8"), ("acs1996_x0.6", "0.6")])
def test_header_matches_other_references(preset, scale):
    """Every reference at that scale has the same style settings as the template."""
    root = _header(preset)
    for ref in [n for n in mr.all_names() if n.endswith(f"_x{scale}")] + (["double_bonds_2"] if scale == "1.0" else []):
        r = etree.parse(str(mr.REF_DIR / f"{ref}.cdxml"), PARSER).getroot()
        assert {a: r.get(a) for a in STYLE_ATTRS} == {a: root.get(a) for a in STYLE_ATTRS}, ref


@needs_refs
def test_headers_are_current():
    """presets/cdxml/ is what scripts/cdxml_headers.py writes."""
    import cdxml_headers
    for preset, ref in cdxml_headers.SOURCES.items():
        assert (HEADER_DIR / f"{preset}.xml").read_bytes() == cdxml_headers.header(ref), preset


def test_charge_box_dx_follows_label_size():
    """cdxml.charge_box_dx = 0.075 x LabelSize^2 in 19 of 20 ChemDraw charge symbols
    (measure_refs.py --cdxml-symbols); the presets hold the measured values."""
    for name in ("acs1996", "acs1996_x0.8", "acs1996_x0.6"):
        p = load_preset(name)
        assert p.cdxml.charge_box_dx == pytest.approx(0.075 * p.text.label_size ** 2)


def test_creation_program_is_ours():
    root = etree.fromstring(exported(SPECS[0]).encode(), PARSER)
    assert root.get("CreationProgram").startswith("chem-svg-cdxml ")


def test_page_grows_to_fit():
    """m1_smiles_x1.0 (706 pt wide) gets two pages across, as ChemDraw expands it; m1_charges fits one."""
    wide = etree.fromstring(exported("examples/m1/m1_smiles_x1.0.yaml").encode(), PARSER).find("page")
    assert (wide.get("BoundingBox"), wide.get("WidthPages"), wide.get("HeightPages")) == ("0 0 1080 720", "2", "1")
    one = etree.fromstring(exported("examples/m1/m1_charges_x1.0.yaml").encode(), PARSER).find("page")
    assert (one.get("BoundingBox"), one.get("WidthPages")) == ("0 0 540 720", "1")


def test_vertical_bond_label_is_left_justified():
    """Alanine's OH sits on a vertical bond (to ~1e-4 in the RDKit layout): OH, not HO, as
    ChemDraw re-saved it."""
    root = etree.fromstring(exported("examples/m1/m1_smiles_x1.0.yaml").encode(), PARSER)
    alanine = root.find("page").findall("fragment")[2]
    oh = [t for t in alanine.iter("t") if _text(t) == "OH"]
    assert len(oh) == 1 and oh[0].get("LabelJustification") == "Left"


GENERIC_SPEC = """preset: acs1996
labels: {15: Z, 18: X, 19: "R'", 20: Y}
species:
  raft: {smiles: "[S:13]=[C:14]([Cl:15])[S:16]C(C)(C(=O)OC)C[Cl:18]"}
  pair: {smiles: "[Br:19]C[I:20]"}
"""


def _generic_nodes(text: str) -> list:
    return [n for n in etree.fromstring(text.encode(), PARSER).iter("n") if n.get("NodeType") == "GenericNickname"]


def test_generic_labels_export_as_generic_nicknames(tmp_path):
    """inbox 2026-11-25: `labels: {15: Z}` crashed the export (RDKit has no element Z). A plain
    labels symbol is ChemDraw's GenericNickname (equilibrium_x1.0's "A"), never an element:
    Y is not yttrium."""
    spec = tmp_path / "generic.yaml"
    spec.write_text(GENERIC_SPEC)
    text = spec_cdxml(spec, warn=lambda m: None)
    nodes = _generic_nodes(text)
    assert sorted(n.get("GenericNickname") for n in nodes) == sorted(["Z", "X", "R'", "Y"])
    for n in nodes:
        assert n.get("Element") is None and n.get("NumHydrogens") == "0" and n.get("NeedsClean") == "yes"
        assert _text(n.find("t")) == n.get("GenericNickname").replace("'", "\u2032")  # R' shows R′ (test_prime.py)
    root = etree.fromstring(text.encode(), PARSER)
    assert all(n.get("Element") not in ("17", "35", "53", "39") for n in root.iter("n"))
    if DTD_PATH.exists():
        _check_structure(text)


def test_generic_label_in_a_mechanism_exports():
    """The documented generic-radical example (X for the Cl stand-in, X· and HX) exports."""
    nodes = _generic_nodes(spec_cdxml(mr.REPO / "tests/specs/phenol_x_abstraction.yaml", warn=lambda m: None))
    assert [n.get("GenericNickname") for n in nodes] == ["X", "X"]
    assert [n.get("Radical") for n in nodes] == ["Doublet", None]


def test_carbon_on_a_metal_is_written_with_its_label(tmp_path):
    """Inbox 2026-12-01: Ru=CH2's carbon is labeled without show_carbons, and the CDXML node
    carries its CH2 text (with the metal's other ligands unlabeled carbons stay bare)."""
    path = tmp_path / "ru.yaml"
    path.write_text("species:\n  ru: {smiles: 'Cl[Ru](Cl)=C'}\n")
    msgs = []
    root = etree.fromstring(spec_cdxml(path, warn=msgs.append).encode(), PARSER)
    carbons = [n for n in root.iter("n") if n.get("Element") in (None, "6")]
    assert msgs == [] and len(carbons) == 1
    assert "".join(s.text for s in carbons[0].iter("s")) in ("CH2", "H2C")
    assert carbons[0].get("NumHydrogens") == "2"


def test_lone_h_first_label_is_stored_as_chemdraw_does(tmp_path):
    """A lone HO- (or H2O) drawn H first is stored as ChemDraw stores its own HO- (gate 2026-12-02; the
    user's reference): the drawn text, Left, the node on the H's center 3.61 right of the <t>'s origin,
    the <t> 3.68 below it (as ChemDraw's re-save keeps it). Stored Right ("OH" on the O) ChemDraw re-laid it as OH, LabelDisplay or not.
    A one-letter label (O2-) and bonded atoms keep the usual form."""
    from lxml import etree
    from chem_svg_cdxml.figure import spec_cdxml
    path = tmp_path / "s.yaml"
    path.write_text('species:\n  a: {smiles: "[OH-]"}\n  b: {smiles: "O"}\n  c: {smiles: "[O-2]"}\n  d: {smiles: "CO"}\n')
    root = etree.fromstring(spec_cdxml(path, warn=lambda m: None).encode())
    lone = {}
    for n in root.iter("n"):
        t = n.find("t")
        if t is None:
            continue
        s = "".join(x.text for x in t.iter("s"))
        lone[s] = (n, t)
    assert {"HO", "H2O", "O", "OH"} <= set(lone)
    for text in ("HO", "H2O"):
        n, t = lone[text]
        assert t.get("LabelJustification") == "Left" and n.get("LabelDisplay") is None
        (nx, ny), (tx, ty) = ([float(v) for v in e.get("p").split()] for e in (n, t))
        assert nx - tx == pytest.approx(3.61, abs=0.01) and ty - ny == pytest.approx(3.68, abs=0.02)
    assert lone["O"][0].get("LabelDisplay") is None and lone["O"][1].get("LabelJustification") == "Left"
