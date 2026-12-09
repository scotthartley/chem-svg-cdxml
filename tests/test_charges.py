"""Charges (style-spec.md §2.2): clearance from lone pairs, circled signs, 2+ / override texts.
All placements here are unmeasured rules (user decision 2026-10-26)."""

from dataclasses import replace
from pathlib import Path

import pytest

from chem_svg_cdxml import chem
from chem_svg_cdxml.charges import CHARGE_DOT_CLEARANCE, CHARGE_SUP_GAP, parse_charge_text
from chem_svg_cdxml.draw_mol import Drawer
from chem_svg_cdxml.geometry import segment_box_dist
from chem_svg_cdxml.preset import load_preset
from chem_svg_cdxml.scene import Circle, Polyline, TextRun
from chem_svg_cdxml.spec import Spec
from chem_svg_cdxml.species import molecules
from chem_svg_cdxml.svg_writer import to_svg

PRESETS = ["acs1996", "acs1996_x0.8", "acs1996_x0.6"]
HERE = Path(__file__).parent


def drawer(smiles, preset, lone_pairs=False, circled=False):
    mol = chem.from_smiles(smiles, "m", preset.lengths.bond_length)
    mol.circled_charges = circled
    show = {a.idx for a in mol.atoms if a.charge} if lone_pairs else None
    return Drawer(mol, preset, show_lone_pairs=show)


def charged(d):
    return next(a.idx for a in d.mol.atoms if a.charge)


@pytest.mark.parametrize("name", PRESETS)
@pytest.mark.parametrize("smiles", ["[OH-]", "[Br-]", "OS(=O)(=O)[O-]"])
def test_labeled_charge_clears_its_lone_pairs(smiles, name):
    """HO⁻, Br⁻, bisulfate O⁻ (m3_sn2, m4_nitration): the sign moves out along its corner's
    diagonal until it is CHARGE_DOT_CLEARANCE from every dot, and stays off the label."""
    P = load_preset(name)
    d = drawer(smiles, P, lone_pairs=True)
    i = charged(d)
    assert d.dot_sets()[i]
    segs = d.charge_sign(i).clash_segments(d.charge_center(i))
    assert d.charge_clearance(i, segs) >= CHARGE_DOT_CLEARANCE - 1e-6
    for run in d.labels[i].runs:
        assert min(segment_box_dist(a, b, run.bbox()) - hw for a, b, hw in segs) > 0


@pytest.mark.parametrize("name", PRESETS)
def test_charged_label_without_dots_keeps_its_corner(name):
    P = load_preset(name)
    c = P.charge
    d = drawer("C[N+](=O)[O-]", P)
    i = next(a.idx for a in d.mol.atoms if a.charge < 0)
    x0, y0, x1, y1 = d.labels[i].elem_ink_box()
    assert d.charge_center(i) == pytest.approx((x1 + c.labeled_offset_x, y0 + c.labeled_offset_y))


def spec(**kw):
    sp = {"smiles": "C[N+](=O)[O-]", **kw.pop("species", {})}
    return Spec.model_validate({"species": {"nitro": sp}, **kw})


def rings(mol, preset=load_preset("acs1996")):
    return [p for p in Drawer(mol, preset).draw("x").leaves() if isinstance(p, Circle) and p.stroke]


def test_circled_off_by_default_on_per_spec_and_overridden_per_species():
    assert not rings(molecules(spec(), HERE)[0])
    assert len(rings(molecules(spec(charges={"circled": True}), HERE)[0])) == 2
    off = spec(charges={"circled": True}, species={"circled_charges": False})
    assert not rings(molecules(off, HERE)[0])
    assert len(rings(molecules(spec(species={"circled_charges": True}), HERE)[0])) == 2


def test_circled_ring_is_written_unfilled_in_the_charges_group():
    mol = molecules(spec(charges={"circled": True}), HERE)[0]
    svg = to_svg(Drawer(mol, load_preset("acs1996")).draw("nitro"))[0]
    group = svg.split('id="species-nitro-charges"')[1].split("</g>")[0]
    assert group.count('fill="none" stroke="#000"') >= 2 and "<circle" in group


@pytest.mark.parametrize("name", PRESETS)
def test_circled_charge_on_unlabeled_carbon_clears_its_bonds(name):
    P = load_preset(name)
    d = drawer("C[CH+]C", P, circled=True)
    i = charged(d)
    ring = d.charge_sign(i)
    assert ring.circled
    assert d.charge_clearance(i, ring.clash_segments(d.charge_center(i))) >= CHARGE_DOT_CLEARANCE - 1e-6


def parts(d, i):
    return d.charge_parts(i)


@pytest.mark.parametrize("smiles, bars", [("[Fe+2]", 2), ("[O-2]", 1)])
def test_multiple_charge_draws_digits_then_sign(smiles, bars):
    d = drawer(smiles, load_preset("acs1996"), circled=True)  # 2+ is never circled
    i = charged(d)
    ps = parts(d, i)
    runs = [p for p in ps if isinstance(p, TextRun)]
    lines = [p for p in ps if isinstance(p, Polyline)]
    assert [r.text for r in runs] == ["2"] and len(lines) == bars
    assert not any(isinstance(p, Circle) for p in ps)
    assert runs[0].bbox()[2] < min(min(q[0] for q in ln.points) for ln in lines)  # digit before the sign
    assert runs[0].bbox()[0] > d.labels[i].elem_ink_box()[2]


def test_charge_label_overrides_the_text():
    s = Spec.model_validate({"species": {"fe": {"smiles": "[Fe+2:1]", "charge_labels": {1: "+3"}}},
                             "charges": {"circled": True}})
    mol = molecules(s, HERE)[0]
    assert mol.atoms[0].charge == 2 and mol.atoms[0].charge_label == "+3"
    d = Drawer(mol, load_preset("acs1996"))
    ps = parts(d, 0)
    (run,) = [p for p in ps if isinstance(p, TextRun)]
    lines = [p for p in ps if isinstance(p, Polyline)]
    assert run.text == "3" and len(lines) == 2 and not any(isinstance(p, Circle) for p in ps)
    assert run.bbox()[0] > max(max(q[0] for q in ln.points) for ln in lines)  # sign before the digit


def test_charge_label_on_a_neutral_atom_is_drawn():
    s = Spec.model_validate({"species": {"fe": {"smiles": "[Fe:1]", "charge_labels": {1: "3+"}}}})
    d = Drawer(molecules(s, HERE)[0], load_preset("acs1996"))
    assert [p.text for p in parts(d, 0) if isinstance(p, TextRun)] == ["3"]


@pytest.mark.parametrize("text, parsed", [("+", (1, "", False)), ("-", (-1, "", False)), ("2+", (1, "2", True)),
                                          ("+3", (1, "3", False)), ("2−", (-1, "2", True))])
def test_parse_charge_text(text, parsed):
    assert parse_charge_text(text) == parsed


@pytest.mark.parametrize("text", ["", "2", "+2+", "3x", "++"])
def test_bad_charge_text_is_rejected(text):
    with pytest.raises(ValueError, match="charge_labels"):
        Spec.model_validate({"species": {"fe": {"smiles": "[Fe:1]", "charge_labels": {1: text}}}})


def test_d_block_metal_draws_no_radical_dot():
    """[Cu+2] is d9 (RDKit: one radical electron), but a metal's unpaired d electrons are not
    drawn as a dot (B1); a main-group radical still is."""
    (cu,) = chem.from_smiles("[Cu+2]", "cu", 14.4).atoms
    assert (cu.radicals, cu.singlet) == (0, False)
    (br,) = chem.from_smiles("[Br]", "br", 14.4).atoms
    assert br.radicals == 1


def label_drawer(smiles, rotate=0, circled=False, **species):
    sp = {"smiles": smiles, "orientation": {"rotate": rotate}, **species}
    s = Spec.model_validate({"species": {"x": sp}, "charges": {"circled": circled}})
    return Drawer(molecules(s, HERE)[0], load_preset("acs1996"))


@pytest.mark.parametrize("smiles, rotate", [("[Mn:4]=O", 90), ("[Mn:4]=O", -90), ("O[Ag:4]", 90), ("O[Ag:4]", -90),
                                            ("O=[Mn:4]=O", 90)])
def test_charge_label_goes_top_right_first(smiles, rotate):
    """A charge_labels text (+2) reads as a superscript: the upper right whenever it is clear,
    whatever bonds sit within the corner rules' 60° (user review 2026-12-02: m2_rows' MnO ⁺² sat
    lower right below a bond straight up)."""
    d = label_drawer(smiles, rotate, charge_labels={4: "+2"})
    i = next(a.idx for a in d.mol.atoms if a.map == 4)
    assert_superscript(d, i)


def sign_ink(d, i):
    segs = d.charge_sign(i).clash_segments(d.charge_center(i))
    return (min(min(a[0], b[0]) - hw for a, b, hw in segs), min(min(a[1], b[1]) - hw for a, b, hw in segs),
            max(max(a[0], b[0]) + hw for a, b, hw in segs), max(max(a[1], b[1]) + hw for a, b, hw in segs))


def assert_superscript(d, i):
    """Snug at the upper right, as a superscript (user review 2026-12-02, round 2): the ink
    CHARGE_SUP_GAP after the symbol's, raised but overlapping the symbol's height, and nearer its
    own symbol than any other label."""
    x0, y0, x1, y1 = d.labels[i].elem_ink_box()
    sx0, sy0, sx1, sy1 = sign_ink(d, i)
    assert sx0 == pytest.approx(x1 + CHARGE_SUP_GAP, abs=0.01)
    assert sy0 < y0 < sy1 < d.labels[i].elem_origin[1]
    assert d.charge_label_owner(i, d.charge_sign(i), d.charge_center(i)) == i


@pytest.mark.parametrize("dy, where", [(-7.2, "over"), (7.2, "upper right")])
def test_charge_label_goes_over_the_symbol_when_both_upper_corners_are_taken(dy, where):
    """Ranked spots (user rule 2026-12-02): upper right, then upper left, then below. C–Fe–C
    with both bonds 30° up from the Fe: both superscript places cross a bond and the 3+ goes just
    over the symbol's right half; with both bonds down, it is a superscript."""
    mol = chem.from_smiles("C[Fe+3]C", "m", 14.4)
    fe = next(a.idx for a in mol.atoms if a.element == "Fe")
    others = [a.idx for a in mol.atoms if a.idx != fe]
    mol.atoms[fe] = replace(mol.atoms[fe], x=0.0, y=0.0)
    for k, sx in zip(others, (-12.47, 12.47)):
        mol.atoms[k] = replace(mol.atoms[k], x=sx, y=dy)
    d = Drawer(mol, load_preset("acs1996"))
    x0, y0, x1, y1 = d.labels[fe].elem_ink_box()
    cx, cy = d.charge_center(fe)
    if where == "over":
        sx0, sy0, sx1, sy1 = sign_ink(d, fe)
        assert y0 - 3.0 < sy1 < y0 and x0 < sx0 < x1
        assert d.charge_label_owner(fe, d.charge_sign(fe), (cx, cy)) == fe
    else:
        assert_superscript(d, fe)


def test_charge_never_lands_on_an_h_run():
    """m3_silver_sn1's oxonium (H–O(H)⁺–tBu, HO drawn with the H on the left): the corner rules
    put the ⊕ on the H run; it moves to a clear ranked spot (user review 2026-12-02)."""
    from layouts import example, scheme
    d = scheme(example("m3_silver_sn1_x1.0")).species["oxonium"].drawer
    i = next(a.idx for a in d.mol.atoms if a.map == 4)
    sign = d.charge_sign(i)
    assert d.charge_ink_gap(i, sign, d.charge_center(i)) >= 0.5 - 1e-6
    assert d.charge_ink_gap(i, sign, d._rule_charge_center(i)) < 0  # the case this covers


def test_validate_flags_a_charge_on_a_label(monkeypatch):
    """label_checks.check_labels, given the Drawer, reports a sign drawn over another label."""
    from chem_svg_cdxml.label_checks import check_labels
    d = label_drawer("C[N+](C)(C)Br")
    br = next(a.idx for a in d.mol.atoms if a.element == "Br")
    assert check_labels("x", d.draw("x"), d.mol, d) == []
    monkeypatch.setattr(Drawer, "charge_center", lambda self, i: self.mol.atoms[br].p)
    assert any("charge overlaps" in p for p in check_labels("x", d.draw("x"), d.mol, d))


def test_charge_label_beside_a_near_label_reads_as_its_own():
    """m6_atrp_cycle's Br–Cu–L: L's label leaves no superscript room right of Cu, and the +1 had
    stepped out until it sat between Cu and L, looking like the neighbor's (user review 2026-12-02,
    round 2). It now sits just over Cu's right half, nearer Cu's symbol than any other label, and
    validate reports a digit charge nearer another atom's label."""
    from layouts import example
    from validate import validate
    from chem_svg_cdxml.cycle import build_cycle
    from chem_svg_cdxml.label_checks import check_labels
    from chem_svg_cdxml.spec import load_spec
    path = example("m6_atrp_cycle_x1.0")
    lay = build_cycle(load_spec(path), path.parent)
    for name in ("cu1", "cu2"):
        d = lay.species[name].drawer
        (i,) = [a.idx for a in d.mol.atoms if a.charge_label]
        x0, y0, x1, y1 = d.labels[i].elem_ink_box()
        sx0, sy0, sx1, sy1 = sign_ink(d, i)
        assert sx0 < x1 + CHARGE_SUP_GAP + 0.01 and sy1 < y0 + 0.01
        assert d.charge_label_owner(i, d.charge_sign(i), d.charge_center(i)) == i
    assert validate(path) == []
    d = lay.species["cu1"].drawer
    (i,) = [a.idx for a in d.mol.atoms if a.charge_label]
    (l,) = [j for j, lab in d.labels.items() if lab.element == "L" or "L" in "".join(r.text for r in lab.runs)]
    lb = d.labels[l].elem_ink_box()
    d.charge_center = lambda k: ((lb[0] + lb[2]) / 2 + 3.0, lb[1] - 4.0) if k == i else Drawer.charge_center(d, k)
    assert any("nearer the label" in p for p in check_labels("cu1", d.draw("cu1"), d.mol, d))


@pytest.mark.parametrize("smiles", ["O=[Cr:1](=O)([O-])[O-]", "O=[Cr:1](=O)(Cl)[O-]", "Cl[Cr:1](Cl)(Cl)Cl",
                                    "CO[Cr:1](=O)(=O)O"])
def test_charge_label_on_a_crowded_four_coordinate_centre(smiles):
    """A 4-coordinate Cr with bonds up, down and to both sides (inbox 2026-12-02): no superscript
    or over-the-symbol spot cleared, and the +6 fell back to the corner rules, nearer an O than the
    Cr; CrCl4's +4 sat level with the left Cl. It now sits over the symbol, moved right off the
    upper bond, nearer its own symbol than any other label by CHARGE_SUP_OWNER_MARGIN."""
    from chem_svg_cdxml.charges import CHARGE_SUP_OWNER_MARGIN
    from chem_svg_cdxml.label_checks import check_labels
    d = label_drawer(smiles, charge_labels={1: "+6"})
    i = next(a.idx for a in d.mol.atoms if a.map == 1)
    sign = d.charge_sign(i)
    assert d._ranked_charge_spot(i, sign, need_own=False) is not None
    x0, y0, x1, y1 = d.labels[i].elem_ink_box()
    sx0, sy0, sx1, sy1 = sign_ink(d, i)
    assert sy1 < y0 and d.mol.atoms[i].x < sx0 < x1
    assert d.charge_label_owner(i, sign, d.charge_center(i), CHARGE_SUP_OWNER_MARGIN) == i
    assert check_labels("x", d.draw("x"), d.mol, d) == []
