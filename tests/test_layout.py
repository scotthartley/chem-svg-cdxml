"""Scheme layout rules (layout.py, style-spec.md §3) and alignment (chem.prepare)."""

import math
from functools import lru_cache
from pathlib import Path

import pytest

from chem_svg_cdxml import chem
from chem_svg_cdxml.arrows import notch_x
from chem_svg_cdxml.draw_mol import Drawer, draw_molecule
from chem_svg_cdxml.figure import render_spec
from chem_svg_cdxml.geometry_checks import check_scheme
from chem_svg_cdxml.label_checks import check_overlaid
from chem_svg_cdxml.layout import build_scheme
from chem_svg_cdxml.row import face_plus_width
from chem_svg_cdxml.preset import load_preset
from chem_svg_cdxml.scene import Group
from chem_svg_cdxml.spec import Spec, load_spec
from chem_svg_cdxml.species import molecules, scheme_prepared
from chem_svg_cdxml.svg_writer import to_svg

REPO = Path(__file__).resolve().parents[1]
EX = REPO / "examples"
SEQ = ["m2_sequence_x1.0", "m2_sequence_x0.8", "m2_sequence_x0.6"]


@lru_cache(maxsize=None)
def scheme(stem):
    return build_scheme(load_spec(EX / stem[:2] / f"{stem}.yaml"), EX, stem)


def union(boxes):
    boxes = list(boxes)
    return (min(b[0] for b in boxes), min(b[1] for b in boxes), max(b[2] for b in boxes), max(b[3] for b in boxes))


@pytest.mark.parametrize("stem", SEQ)
def test_numbers_share_a_baseline_and_center(stem):
    lay = scheme(stem)
    s = lay.preset.scheme
    bases = {round(r.y, 6) for runs in lay.numbers.values() for r in runs}
    assert len(bases) == 1 and len(lay.numbers) == 5
    bottom = max(p.group.ink_bbox()[3] for p in lay.species.values())
    tops = [union(r.bbox() for r in runs)[1] for runs in lay.numbers.values()]
    assert min(tops) - bottom == pytest.approx(s.number_gap, abs=1e-6)
    for name, runs in lay.numbers.items():
        b, ink = lay.species[name].group.ink_bbox(), union(r.bbox() for r in runs)
        assert (ink[0] + ink[2]) / 2 == pytest.approx((b[0] + b[2]) / 2, abs=1e-6)
        assert all(r.weight == "bold" for r in runs)


@pytest.mark.parametrize("stem", SEQ)
def test_conditions_centered_on_tail_to_notch(stem):
    lay = scheme(stem)
    s = lay.preset.scheme
    for st in lay.steps:
        mid = (st.tail[0] + notch_x(st.tail, st.head, lay.preset)) / 2
        for ln in st.above + st.below:
            assert ln.x0 + ln.advance / 2 == pytest.approx(mid, abs=1e-6)
        assert st.above[-1].baseline == pytest.approx(st.tail[1] - s.conditions_above_baseline)
        assert st.below[0].baseline == pytest.approx(st.tail[1] + s.conditions_below_baseline)


def test_multistep_left_justified():
    lay = scheme("m2_stages_x1.0")
    st = lay.steps[0]
    s = lay.preset.scheme
    assert st.staged and [ln.text[:2] for ln in st.above + st.below] == ["1.", "2."]
    for ln in st.above + st.below:
        assert ln.ink()[0] - st.tail[0] == pytest.approx(s.multistep_indent, abs=1e-6)
    assert any(r.style == "italic" and r.text == "n" for r in st.above[0].runs)


def test_three_stages():
    lay = scheme("m2_stages3_x1.0")
    st = lay.steps[0]
    s = lay.preset.scheme
    assert [ln.text[:2] for ln in st.above] == ["1.", "2."] and [ln.text[:2] for ln in st.below] == ["3."]
    assert st.above[0].baseline < st.above[1].baseline < st.tail[1] < st.below[0].baseline
    assert st.above[-1].baseline == pytest.approx(st.tail[1] - s.conditions_above_baseline)
    for ln in st.above + st.below:
        assert ln.ink()[0] - st.tail[0] == pytest.approx(s.multistep_indent, abs=1e-6)
        assert ln.x0 + ln.advance + s.conditions_pad <= notch_x(st.tail, st.head, lay.preset) + 1e-6


def test_two_line_pitch():
    lay = scheme("m2_suzuki_x1.0")
    st = lay.steps[0]
    assert st.above[1].baseline - st.above[0].baseline == pytest.approx(10.975)  # both lines subscripted
    assert st.below[1].baseline - st.below[0].baseline == pytest.approx(10.825)  # upper line only


def _one_step(above, preset="acs1996"):
    s = Spec.model_validate({"preset": preset, "species": {"a": {"smiles": "CCO"}, "b": {"smiles": "CC=O"}},
                             "steps": [{"from": "a", "to": "b", "above": above}]})
    return build_scheme(s, REPO, "t")


def test_arrow_grows_with_text():
    p = load_preset("acs1996")
    short = _one_step("PCC").steps[0]
    assert short.head[0] - short.tail[0] == pytest.approx(p.scheme.arrow_min_length)
    long = _one_step("a much longer reagent description").steps[0]
    adv = long.above[0].advance
    assert long.head[0] - long.tail[0] == pytest.approx(adv + 2 * p.scheme.conditions_pad + p.head().head_inset)


@pytest.mark.parametrize("stem", SEQ + ["m2_suzuki_x1.0", "m2_stages_x1.0", "m2_scheme_basic_x1.0",
                                        "m2_scheme_multi_x1.0"])
def test_no_overlaps(stem):
    assert check_scheme(scheme(stem)) == []


def test_overlap_check_catches_problems():
    lay = _one_step("PCC")
    lay.steps[0].above[0].shift(-40.0)  # conditions pushed off the arrow, onto the reactant
    problems = check_scheme(lay)
    assert any("wider than its arrow" in p for p in problems)
    assert any(p.startswith("species-a overlaps conditions-step-1") for p in problems)


def test_ring_centers_on_the_axis():
    """scheme_multi_x*: every structure has a ring, so ring centers sit center_above_axis up."""
    lay = scheme("m2_sequence_x1.0")
    for p in lay.species.values():
        assert any(c[1] == pytest.approx(-lay.preset.scheme.center_above_axis, abs=1e-6) for c in p.ring_centers)


def _ring_row(smiles: str, rotate: float, preset: str = "acs1996"):
    """Chlorobenzene -> species b (smiles at rotate, unaligned): every structure has a ring."""
    s = Spec.model_validate({"preset": preset, "species": {
        "a": {"smiles": "Clc1ccccc1", "orientation": {"rotate": 0}},
        "b": {"smiles": smiles, "align": False, "orientation": {"rotate": rotate}}},
        "steps": [{"from": "a", "to": "b"}]})
    return build_scheme(s, REPO, "t")


def _off_axis(lay, name: str) -> tuple[float, list[float]]:
    """Species name's ink center and ring centers, as heights above center_above_axis on the arrow axis."""
    axis = lay.steps[0].tail[1] - lay.preset.scheme.center_above_axis
    p = lay.species[name]
    b = p.group.ink_bbox()
    return (b[1] + b[3]) / 2 - axis, [c[1] - axis for c in p.ring_centers]


@pytest.mark.parametrize("smiles, rotate, preset", [
    ("Clc1nccnc1-c1ccccc1", 60, "acs1996"),  # 2-chloro-3-phenylpyrazine: rings at ±21.6 pt, a tie
    ("Clc1nccnc1-c1ccccc1", 60, "acs1996_x0.6"),  # ±17.3 pt
    ("c1ccc(-c2nccnc2-c2nccnc2-c2ccccc2)cc1", 0, "acs1996_x0.6"),  # 3,3'-diphenyl-2,2'-bipyrazine: middle rings tie
    ("c1ccc(-c2nccnc2Cl)cc1", 60, "acs1996"),  # the same pyrazine posed otherwise: rings at -12.5 / +9.2, a near tie
])
def test_rings_straddling_the_center_put_it_on_the_axis(smiles, rotate, preset):
    """Rings stacked across a species' ink center (the nearest on the other side less than 1 / RING_STRADDLE
    times as far as the nearest): its ink center goes on the axis, not one ring, which a tie left to
    floating-point noise (bug report 2026-12-07)."""
    cy, rings = _off_axis(_ring_row(smiles, rotate, preset), "b")
    assert cy == pytest.approx(0.0, abs=1e-6)
    assert min(map(abs, rings)) > 5.0  # no ring on the axis: the rule did change something


@pytest.mark.parametrize("smiles, rotate", [
    ("CC(=O)c1ccc(-c2ccccc2)cc1", 60),  # rings at -17.8 / +3.8: the near ring is clearly nearest
    ("c1ccc(-c2ccccc2)cc1", 90),  # biphenyl side by side: both rings level (±0.04 pt)
    ("OCc1ccccc1", 0),  # one ring
])
def test_a_clearly_nearest_ring_stays_on_the_axis(smiles, rotate):
    _, rings = _off_axis(_ring_row(smiles, rotate), "b")
    assert min(map(abs, rings)) == pytest.approx(0.0, abs=0.05)
    _, rings = _off_axis(_ring_row(smiles, rotate), "a")
    assert rings == [pytest.approx(0.0, abs=1e-6)]


def test_straddling_rings_cdxml_on_the_arrow(tmp_path):
    """The CDXML follows: 2-chloro-3-phenylpyrazine's fragment box is centered on the arrow (labels make
    the box slightly taller than the ink, so 1 pt; the bug put it 21.6 pt off)."""
    from lxml import etree
    from chem_svg_cdxml.figure import spec_cdxml
    spec = tmp_path / "t.yaml"
    spec.write_text('preset: acs1996\nspecies:\n  a: {smiles: "Clc1ccccc1", orientation: {rotate: 0}}\n'
                    '  b: {smiles: "Clc1nccnc1-c1ccccc1", align: false, orientation: {rotate: 60}}\n'
                    'steps:\n  - {from: a, to: b}\n')
    root = etree.fromstring(spec_cdxml(spec).encode(), etree.XMLParser(load_dtd=False, no_network=True))
    arrow_y = float(root.find(".//arrow").get("Head3D").split()[1])
    b = [float(v) for v in root.findall(".//fragment")[1].get("BoundingBox").split()]
    assert (b[1] + b[3]) / 2 == pytest.approx(arrow_y, abs=1.0)


def test_alignment_holds_matched_atoms():
    """Each product's atoms matched to its reference land on the same pt coordinates (0.01)."""
    spec = load_spec(EX / "m2" / "m2_sequence_x1.0.yaml")
    prepared = scheme_prepared(spec, EX)
    for name, p in prepared.items():
        if not p.aligned_to:
            continue
        assert len(p.matched) >= 7, name  # the ring and OBn; a carbon whose neighbors change is laid out afresh (chem.stable_core)
        ref = prepared[p.aligned_to].molecule()
        m = p.molecule()
        for ri, mi in p.matched:
            assert math.dist(ref.atoms[ri].p, m.atoms[mi].p) < 0.01, (name, ri, mi)
    assert {n: p.aligned_to for n, p in prepared.items()} == {
        "ester": None, "bnbr": None, "ether": "ester", "alcohol": "ether", "aldehyde": "alcohol"}


def test_carbene_keeps_its_diazo_precursors_atoms():
    """Diphenyldiazomethane -> diphenylcarbene (m4_carbene): the mapped C loses its N but keeps
    two bonds at 120°, so it stays pinned with both phenyls (chem._bent_by_loss): the carbene is the
    reactant's horizontal diphenylmethylene, and its resonance contributor follows (user review
    2026-12-02). Unmapped, a C that loses a neighbor is still laid out afresh (stable_core)."""
    path = Path(__file__).parents[1] / "examples" / "m4" / "m4_carbene_x1.0.yaml"
    prepared = scheme_prepared(load_spec(path), path.parent)
    diazo, carbene = prepared["diazo"].molecule(), prepared["carbene"]
    assert carbene.aligned_to == "diazo" and len(carbene.matched) == 13  # C1 and both phenyls
    m = carbene.molecule()
    for ri, mi in carbene.matched:
        assert math.dist(diazo.atoms[ri].p, m.atoms[mi].p) < 0.01
    assert len(prepared["deloc"].matched) == 13
    ref = chem.parse_smiles("[N-]=[N+]=C(c1ccccc1)c1ccccc1")
    mol = chem.parse_smiles("c1ccc(cc1)[C]c1ccccc1")
    chem.layout_2d(ref, True)
    pairs = chem.correspondence(ref, mol)
    assert len(chem.stable_core(ref, mol, pairs)) == 6  # no maps: one phenyl only


def test_enamine_keeps_its_iminiums_prolyl_ring():
    """inbox 2026-12-07: the unmapped iminium -> enamine match stopped at the bonds whose order changed
    (N=C to N–C, C–CH3 to C=CH2), so only the diketone side was pinned and the prolyl ring was laid
    out afresh, turned over (CO2H on the other side); the adduct then followed it. The match grown
    across those bonds (chem.order_change_extension) pins every atom."""
    ref = chem.prepare(chem.parse_smiles("[O-]C(=O)[C@@H]1CCC[N+]1=C(C)CCC1(C)C(=O)CCC1=O"), "iminium", 14.4)
    p = chem.prepare(chem.parse_smiles("OC(=O)[C@@H]1CCCN1C(=C)CCC1(C)C(=O)CCC1=O"), "enamine", 14.4,
                     refs=[ref])
    assert p.aligned_to == "iminium" and len(p.matched) == p.mol.GetNumAtoms()
    for ri, mi in p.matched:
        r, m = ref.mol.GetConformer().GetAtomPosition(ri), p.mol.GetConformer().GetAtomPosition(mi)
        assert math.dist((r.x, r.y), (m.x, m.y)) < 0.01


def _bonds_on_grid(mol) -> bool:
    return all(chem._off(a, 30) < 0.5 for a in chem._bond_angles(mol, chem.coords(mol)))


def test_correspondence_seeds_mcs_with_maps():
    """Cyclohexene -> norcarane: the shared maps 7, 8 plus the four unmapped ring CH2s."""
    ref = chem.parse_smiles("[CH:7]1=[CH:8]CCCC1")
    mol = chem.parse_smiles("[Cl:2][C:1]1([Cl:3])[CH:7]2CCCC[CH:8]12")
    pairs = chem.correspondence(ref, mol)
    assert len(pairs) == 6
    maps = {(ref.GetAtomWithIdx(r).GetAtomMapNum(), mol.GetAtomWithIdx(m).GetAtomMapNum()) for r, m in pairs}
    assert {(7, 7), (8, 8)} <= maps


def test_norcarane_aligns_to_cyclohexene():
    """inbox 2026-10-29: norcarane was pinned to the carbene's bent Cl–C–Cl and drawn tilted."""
    p = scheme_prepared(load_spec(EX / "m4" / "m4_cyclopropanation_x1.0.yaml"), EX)["norcarane"]
    assert p.aligned_to == "cyclohexene"
    assert len(p.matched) >= 4
    ring = next(r for r in p.mol.GetRingInfo().BondRings() if len(r) == 6)
    angles = chem._bond_angles(p.mol, chem.coords(p.mol))
    assert all(chem._off(angles[b], 30) < 0.5 for b in ring)


@pytest.mark.parametrize("example, name, ref", [
    ("m3_radical_propagation_x1.0", "tbu", "isobutane"),
    ("m4_cyclopropanation_x1.0", "anion", "chloroform"),
])
def test_orient_mode(example, name, ref):
    """No unchanged core of 3 atoms: own layout turned to the reference, nothing pinned."""
    p = scheme_prepared(load_spec(EX / example[:2] / f"{example}.yaml"), EX)[name]
    assert p.aligned_to == ref and p.matched == []
    assert chem.uneven_bonds(p.mol) == []
    assert _bonds_on_grid(p.mol)


def test_overlaid_pin_falls_to_orient_mode():
    """Pinning 3-ethylpentane's core lays the tolyl that replaces Br across an ethyl
    (chem.overlaid_atoms, issues 2026-10-30): the pin is rejected and the species oriented."""
    spec = Spec.model_validate({"species": {"a": {"smiles": "BrC(CC)(CC)CC"},
                                            "b": {"smiles": "Cc1ccc(cc1)C(CC)(CC)CC"}},
                                "steps": [{"from": "a", "to": "b"}]})
    p = scheme_prepared(spec, REPO)["b"]
    assert p.aligned_to == "a" and p.matched == []
    assert chem.overlaid_atoms(p.mol) == []
    assert check_overlaid("b", p.molecule()) == []


@pytest.mark.parametrize("abbreviate", [True, False])
def test_aligned_product_keeps_acyclic_ch2_o(abbreviate):
    """inbox 2026-11-25 (protection): CH2-OH pointed up-right, the aligned CH2-OTBS straight down.
    The O is pinned now: as the OTBS label it was left out of the MCS (chem._attached_leaves),
    written out it gains a neighbor and was left out of the core (chem.terminal_extension)."""
    tbs = {"abbreviate": ["TBS"]} if abbreviate else {}
    spec = Spec.model_validate({"species": {
        "diol": {"smiles": "OCc1ccc(O)cc1"},
        "silyl": {"smiles": "CC(C)(C)[Si](C)(C)OCc1ccc(O)cc1", **tbs}},
        "steps": [{"from": "diol", "to": "silyl"}]})
    prepared = scheme_prepared(spec, REPO)
    p, ref = prepared["silyl"], prepared["diol"]
    assert p.aligned_to == "diol"

    def ch2_o(mol):  # direction of the CH2's bond to its O (or OTBS label)
        ch2 = next(a for a in mol.GetAtoms() if a.GetSymbol() == "C" and not a.IsInRing() and a.GetDegree() == 2)
        o = next(n for n in ch2.GetNeighbors() if not n.IsInRing())
        pts = chem.coords(mol)
        (x0, y0), (x1, y1) = pts[ch2.GetIdx()], pts[o.GetIdx()]
        return math.degrees(math.atan2(y1 - y0, x1 - x0))

    assert ch2_o(p.mol) == pytest.approx(ch2_o(ref.mol), abs=0.5)


def test_suzuki_trans_aligned_without_overlay():
    """The Suzuki cycle's trans, aligned to oxadd, no longer lays the tolyl over a PMe3."""
    spec = load_spec(EX / "m6" / "m6_suzuki_cycle_x1.0.yaml")
    assert spec.species["trans"].align
    p = scheme_prepared(spec, EX)["trans"]
    assert p.aligned_to == "oxadd" and p.matched
    assert check_overlaid("trans", p.molecule()) == []


def test_alignment_opt_out():
    spec = Spec.model_validate({"species": {"a": {"smiles": "OCc1ccccc1"},
                                            "b": {"smiles": "O=Cc1ccccc1", "align": False}},
                                "steps": [{"from": "a", "to": "b"}]})
    assert scheme_prepared(spec, REPO)["b"].aligned_to is None


def test_abbreviation_label():
    m = chem.from_smiles("COc1ccccc1", "anisole", 14.4, abbreviate=["OMe"])
    ab = [a for a in m.atoms if a.abbrev]
    assert len(ab) == 1 and ab[0].element == "O" and len(m.atoms) == 7
    with pytest.raises(ValueError, match="no such terminal group"):
        chem.from_smiles("CCO", "ethanol", 14.4, abbreviate=["OMe"])


@pytest.mark.parametrize("smiles, key, text, anchor", [("COc1ccccc1", "OMe", "MeO", "O"),
                                                       ("COC(=O)c1ccccc1", "CO2Me", "MeO2C", "C"),
                                                       ("C[Si](C)(C)c1ccccc1", "TMS", "TMS", "S")])
def test_right_justified_abbreviation(smiles, key, text, anchor):
    """A group with its bond leaving to the right is set in ChemDraw's reversed text, the last
    letter centered on the atom (abbrev_x*; formerly NotImplementedError)."""
    preset = load_preset("acs1996")
    m = chem.from_smiles(smiles, "a", 14.4, abbreviate=[key])
    i = next(a.idx for a in m.atoms if a.abbrev)
    ring = [a for a in m.atoms if not a.abbrev]
    if m.atoms[i].x > min(a.x for a in ring):  # put the group on the left of the ring
        for a in m.atoms:
            a.x = -a.x
    lab = Drawer(m, preset).labels[i]
    assert lab.h_side == "left" and "".join(r.text for r in lab.runs) == text and lab.element == anchor
    last = lab.runs[-1]
    end = last.x + last.advance()
    adv = lab.face.advance(text[-1], lab.size)
    assert end - adv / 2 == pytest.approx(m.atoms[i].x, abs=1e-9)
    draw_molecule(m, preset)


@pytest.mark.parametrize("stem", ["m1_smiles_x1.0", "m1_smiles_x0.8", "m1_smiles_x0.6"])
def test_m1_specs_unchanged(stem):
    """M1 specs (no steps) render byte-identical to the M1 layout code, with the 2026-12-07 spacing
    (the '+' pitch between ink boxes) and each species centered on its atom positions."""
    path = EX / stem[:2] / f"{stem}.yaml"
    spec = load_spec(path)
    preset = load_preset(spec.preset)
    gap = 2 * preset.scheme.plus_gap + face_plus_width(preset)
    groups, x = [], 0.0
    for mol in molecules(spec, path.parent):  # scripts/render.py as committed in M1
        g = draw_molecule(mol, preset)
        x0, _, x1, _ = g.bbox()
        ys = [a.y for a in mol.atoms]
        g.translate(x - x0, -(min(ys) + max(ys)) / 2)
        x += (x1 - x0) + gap
        groups.append(g)
    assert to_svg(render_spec(path))[0] == to_svg(Group(path.stem, groups))[0]


# ---------------------------------------------------------------- arrow heads and equilibrium arrows


def _step(arrow_type="forward", above="PCC", below=None, preset="acs1996", arrow_head=None):
    d = {"preset": preset, "species": {"a": {"smiles": "CCO"}, "b": {"smiles": "CC=O"}},
         "steps": [{"from": "a", "to": "b", "above": above, "below": below, "arrow_type": arrow_type}]}
    if arrow_head:
        d["arrow_head"] = arrow_head
    return build_scheme(Spec.model_validate(d), REPO, "t")


def _marker_ids(lay):
    return {m.id for leaf in lay.root.leaves() for m in (getattr(leaf, "marker_start", None),
                                                         getattr(leaf, "marker_end", None)) if m}


@pytest.mark.parametrize("preset, head", [("acs1996", "large"), ("acs1996_x0.8", "standard"),
                                          ("acs1996_x0.6", "standard")])
def test_default_head_per_preset(preset, head):
    p = load_preset(preset)
    assert p.arrow.default_head == head and p.head() == getattr(p.arrow.heads, head)
    assert _marker_ids(_step(preset=preset)) == {f"{preset}-head-{head}"}


def test_arrow_head_override():
    lay = _step(arrow_head="standard")
    assert _marker_ids(lay) == {"acs1996-head-standard"}
    p = lay.preset
    lay = _step("equilibrium", above="a much longer reagent description", arrow_head="standard")
    st = lay.steps[0]
    assert st.head[0] - st.tail[0] == pytest.approx(st.above[0].advance + 2 * p.scheme.conditions_pad
                                                     + 2 * p.head("standard").head_inset)
    with pytest.raises(ValueError, match="arrow_head"):
        Spec.model_validate({"species": {"a": {"smiles": "C"}}, "arrow_head": "huge"})


@pytest.mark.parametrize("arrow_type, lengths", [("equilibrium", "equal"), ("equilibrium_products", "forward"),
                                                 ("equilibrium_reactants", "back")])
def test_equilibrium_step(arrow_type, lengths):
    lay = _step(arrow_type, above="H2SO4", below="heat")
    p, st = lay.preset, lay.steps[0]
    fwd, back = st.group.children
    assert [m.marker_end.id for m in (fwd, back)] == ["acs1996-head-large-half-forward", "acs1996-head-large-half-back"]
    off = p.equilibrium.shaft_spacing / 2
    assert [q[1] for q in fwd.points + back.points] == pytest.approx([-off, -off, off, off])
    assert fwd.points[1][0] > fwd.points[0][0] and back.points[1][0] < back.points[0][0]
    # each shaft ends shaft_end_from_tip before its tip; the tips are the arrow's ends (or centered)
    tips = [h.points[0][0] for h in fwd.head_leaves() + back.head_leaves()]
    L = st.head[0] - st.tail[0]
    if lengths == "equal":
        assert tips == [pytest.approx(st.head[0]), pytest.approx(st.tail[0])]
        assert fwd.points[0][0] - st.tail[0] == pytest.approx(p.equilibrium.stagger)
    else:
        long, short = (fwd, back) if lengths == "forward" else (back, fwd)
        h = p.head()
        short_len = abs(short.head_leaves()[0].points[0][0] - short.points[0][0])
        assert short_len == pytest.approx(h.head_inset + (L - h.head_inset) / p.ratios.equilibrium_long_per_short)
        assert (short.head_leaves()[0].points[0][0] + short.points[0][0]) / 2 == pytest.approx((st.tail[0] + st.head[0]) / 2)
        assert long.head_leaves()[0].points[0][0] in (pytest.approx(st.tail[0]), pytest.approx(st.head[0]))
    # conditions: centered on the arrow, baselines from the outer shafts
    s = p.scheme
    for ln in st.above + st.below:
        assert ln.x0 + ln.advance / 2 == pytest.approx((st.tail[0] + st.head[0]) / 2)
    assert st.above[-1].baseline == pytest.approx(-off - s.conditions_above_baseline)
    assert st.below[0].baseline == pytest.approx(off + s.conditions_below_baseline)
    assert not check_scheme(lay)


def test_equilibrium_half_heads_barb_outward():
    """Half heads (style-spec.md §3.6): tip and notch on the shaft's inner edge, barb outward; the
    back shaft's back-edge control back_control_shift nearer its center line."""
    from chem_svg_cdxml.arrows import head_marker
    p = load_preset("acs1996_x0.8")
    h, w = p.head(), p.arrow.shaft_width
    for half, shift in (("forward", 0.0), ("back", p.equilibrium.back_control_shift)):
        m = head_marker(p, half=half)
        (_, tip), (_, notch), (_, ctl, corner, _) = m.segments
        e = h.shaft_end_from_tip
        assert tip == (e, w / 2) and notch == pytest.approx((e - h.head_inset, w / 2))
        assert corner == pytest.approx((e - h.head_length, -h.head_half_width))
        assert ctl[1] == pytest.approx(-(p.ratios.arrow_back_control_per_half_width * h.head_half_width - shift))


@pytest.mark.parametrize("preset", ["acs1996", "acs1996_x0.6", "presentation_x1.0"])
@pytest.mark.parametrize("arrow_head", [None, "standard", "large"])
def test_retro_step(preset, arrow_head):
    """⇒ (style-spec.md §3.8): two shafts shaft_spacing apart ending on the 45° arms, the arms
    arm_reach back and out from the tip; conditions centered on tail -> the arms' back ends, their
    baselines from the outer shafts, and the length leaves arm_reach to the chevron."""
    lay = _step("retro", above="a fairly long disconnection label", below="FGI", preset=preset, arrow_head=arrow_head)
    p, st = lay.preset, lay.steps[0]
    r, s = p.retro_head(arrow_head), p.scheme
    top, bottom, arm_a, arm_b = st.group.children
    assert [q[1] for q in top.points + bottom.points] == pytest.approx([-r.shaft_spacing / 2] * 2 + [r.shaft_spacing / 2] * 2)
    assert top.points[1][0] == pytest.approx(st.head[0] - r.shaft_spacing / 2)
    for arm, k in ((arm_a, -1), (arm_b, 1)):
        assert arm.points == [pytest.approx((st.head[0] - r.arm_reach, k * r.arm_reach)), pytest.approx(st.head)]
        assert arm.width == p.retro.chevron_width and arm.cap == "butt"
    notch = st.head[0] - r.arm_reach
    assert notch_x(st.tail, st.head, p, arrow_head, "retro") == pytest.approx(notch)
    for ln in st.above + st.below:
        assert ln.x0 + ln.advance / 2 == pytest.approx((st.tail[0] + notch) / 2)
    assert st.above[-1].baseline == pytest.approx(-r.shaft_spacing / 2 - s.conditions_above_baseline)
    assert st.below[0].baseline == pytest.approx(r.shaft_spacing / 2 + s.conditions_below_baseline)
    assert st.head[0] - st.tail[0] == pytest.approx(st.above[0].advance + 2 * s.conditions_pad + r.arm_reach)
    assert not check_scheme(lay)


@pytest.mark.parametrize("preset", ["acs1996", "acs1996_x0.6", "presentation_x1.0"])
@pytest.mark.parametrize("arrow_type", ["no_reaction", "no_reaction_hash"])
def test_no_reaction_step_conditions_clear_the_mark(preset, arrow_type):
    """No-reaction arrows (§3.8): the reaction arrow plus two bars centered on the middle of tail ->
    tip; the conditions' ink (subscripts and descenders included) clears the mark by at least the
    gap it keeps from a plain shaft: conditions_above_baseline less half a shaft above, minus the
    lines' own ink below the baseline."""
    lay = _step(arrow_type, above="K2CO3, py", below="Δ, (2 h)", preset=preset)
    p, st = lay.preset, lay.steps[0]
    mark = [g for g in st.group.children if isinstance(g, Group) and g.id.endswith("-mark")][0]
    assert len(mark.children) == 2
    mb = mark.ink_bbox()
    assert (mb[0] + mb[2]) / 2 == pytest.approx((st.tail[0] + st.head[0]) / 2)
    assert (mb[1] + mb[3]) / 2 == pytest.approx(st.tail[1])
    gap = p.scheme.conditions_above_baseline - p.arrow.shaft_width / 2
    above, below = st.above[-1], st.below[0]
    assert above.baseline == pytest.approx(mb[1] - gap)
    assert above.ink()[3] < mb[1] and below.ink()[1] > mb[3]
    assert not check_scheme(lay)


@pytest.mark.parametrize("stem,pairs", [
    ("m3_radical_propagation_x1.0", [("br", "isobutane", True), ("hbr", "tbu", False)]),
    ("m3_carbonyl_addition_x1.0", [("cyanide", "acetone", False)]),  # a two-electron arrow aims at the atom
])
def test_a_plus_that_fishhooks_meet_at_gets_meeting_plus_gap(stem, pairs):
    """User decision 2026-11-30: plus_gap 10 leaves no room for the Br· fishhook's short S."""
    lay = scheme(stem)
    s = lay.preset.scheme
    for left, right, meet in pairs:
        lb, rb = lay.species[left].group.ink_bbox(), lay.species[right].group.ink_bbox()
        (plus,) = [Group("p", [r]).ink_bbox() for r in lay.pluses if lb[2] < Group("p", [r]).ink_bbox()[0] < rb[0]]
        gap = s.meeting_plus_gap if meet else s.plus_gap
        assert plus[0] - lb[2] == pytest.approx(gap, abs=1e-6) and rb[0] - plus[2] == pytest.approx(gap, abs=1e-6)


def test_dihydrogen_gets_coordinates(tmp_path):
    """CoordGen leaves H-H unplaced (NaN): chem.layout_2d falls back to RDKit's own depiction,
    so [H][H] draws as H-H instead of an SVG full of nan (B2 sweep, 2026-12-01)."""
    p = tmp_path / "h2.yaml"
    p.write_text("species:\n  h2: {smiles: '[H][H]'}\n")
    svg = to_svg(render_spec(p))[0]
    assert "nan" not in svg and svg.count(">H</text>") == 2


def test_lone_labels_share_a_baseline():
    """H2O, Br- and HO- (one atom, no bonds) sit on one baseline in a scheme row: their subscripts and charges
    don't shift them (centered on the cap height of their own letters, not their ink)."""
    from chem_svg_cdxml.layout import build_scheme
    from chem_svg_cdxml.scene import TextRun
    from chem_svg_cdxml.spec import Spec
    spec = Spec.model_validate({"species": {"a": {"smiles": "CCBr"}, "b": {"smiles": "[OH-]"}, "c": {"smiles": "C=C"},
                                            "d": {"smiles": "O"}, "e": {"smiles": "[Br-]"}},
                                "steps": [{"from": ["a", "b"], "to": ["c", "d", "e"]}]})
    out = build_scheme(spec, Path("."))
    base = {nm: max((r for r in out.species[nm].group.leaves() if isinstance(r, TextRun)), key=lambda r: r.size).y
            for nm in ("b", "d", "e")}
    assert base["b"] == pytest.approx(base["d"], abs=1e-6) == pytest.approx(base["e"], abs=1e-6)
