"""Formula check (release 1.0 C1): validate.py prints each species' formula and checks `formula:`."""

from pathlib import Path

import pytest
import validate as v
from pydantic import ValidationError

from chem_svg_cdxml import formula
from chem_svg_cdxml.spec import Spec

ROOT = Path(__file__).resolve().parents[1]


def spec(species: dict, **top) -> Spec:
    return Spec.model_validate({"species": species, **top})


@pytest.mark.parametrize("text, counts, charge", [
    ("C8H8O2", {"C": 8, "H": 8, "O": 2}, None),
    ("C2H3O2-", {"C": 2, "H": 3, "O": 2}, -1),
    ("C2H3O2−", {"C": 2, "H": 3, "O": 2}, -1),
    ("C2O4-2", {"C": 2, "O": 4}, -2),
    ("C2O4^2-", {"C": 2, "O": 4}, -2),
    ("C2O4 2-", {"C": 2, "O": 4}, -2),
    ("H4N+", {"H": 4, "N": 1}, 1),
    ("CH5N·HCl", {"C": 1, "H": 6, "N": 1, "Cl": 1}, None),
    ("CuSO4·5H2O", {"Cu": 1, "S": 1, "O": 9, "H": 10}, None),
    ("Pd(C6H5)2", {"Pd": 1, "C": 12, "H": 10}, None),
])
def test_parse(text, counts, charge):
    assert formula.parse(text) == (counts, charge)


@pytest.mark.parametrize("text, msg", [("C2H6Q", "'Q' is not an element"), ("c2h6o", "can't read"),
                                       ("C2(H6", "unbalanced"), ("", "empty")])
def test_parse_refuses(text, msg):
    with pytest.raises(ValueError, match=msg):
        formula.parse(text)


def test_passing_formula_is_printed_and_matches():
    s = spec({"ester": {"smiles": "COC(=O)c1ccc(O)cc1", "formula": "C8H8O3"}})
    assert v.formula_problems(s, ROOT) == []
    assert v.formula_lines(s, ROOT) == ["formula: ester: C8H8O3 (matches formula:)"]


def test_every_species_formula_is_printed_without_the_key():
    s = spec({"a": {"smiles": "CCO"}, "b": {"smiles": "[NH4+]"}})
    assert v.formula_lines(s, ROOT) == ["formula: a: C2H6O", "formula: b: H4N+"]


def test_mismatch_names_species_given_and_drawn():
    s = spec({"ester": {"smiles": "COC(=O)c1ccccc1", "formula": "C8H8O3"}})
    (p,) = v.formula_problems(s, ROOT)
    assert p.startswith("formula: species ester: formula C8H8O3 given, the structure is C8H8O2")
    assert "O: 3 given, 2 drawn" in p


def test_charge_compared_only_when_stated():
    ok = spec({"ac": {"smiles": "CC(=O)[O-]", "formula": "C2H3O2-"},
               "neutral_text": {"smiles": "CC(=O)[O-]", "formula": "C2H3O2"}})
    assert v.formula_problems(ok, ROOT) == []
    bad = spec({"ac": {"smiles": "CC(=O)[O-]", "formula": "C2H3O2+"}})
    (p,) = v.formula_problems(bad, ROOT)
    assert "charge: +1 given, -1 drawn" in p


def test_salt_in_smiles_counts_every_fragment():
    s = spec({"mehcl": {"smiles": "C[NH3+].[Cl-]", "formula": "CH5N·HCl"}})
    assert v.formula_problems(s, ROOT) == []
    assert v.formula_lines(s, ROOT) == ["formula: mehcl: CH6ClN (fragments CH6N+, Cl-) (matches formula:)"]


def test_salt_key_is_display_text_not_counted():
    s = spec({"bnam": {"smiles": "NCc1ccccc1", "salt": "HCl", "formula": "C7H9N"}})
    assert v.formula_problems(s, ROOT) == []
    assert "salt: HCl (display text; not counted)" in v.formula_lines(s, ROOT)[0]


def test_molfile_species():
    s = spec({"m": {"molfile": "templates/m1/m1_set_x1.0__3.mol"}})
    (line,) = v.formula_lines(s, ROOT)
    assert line.startswith("formula: m: C")


def test_homopolymer_formula_is_the_repeat_unit():
    s = spec({"ps": {"polymer": {"units": ["*CC(*)c1ccccc1"], "start": "C*", "end": "*Br"}, "formula": "C8H8"}})
    assert v.formula_problems(s, ROOT) == []
    assert v.formula_lines(s, ROOT) == ["formula: ps: repeat unit C8H8 (matches formula:)"]


def test_copolymer_formula_refused():
    with pytest.raises(ValidationError, match="random copolymer has no single repeat unit"):
        spec({"r": {"polymer": {"units": ["*CC(*)c1ccccc1", "*CC(*)C"], "kind": "random"}, "formula": "C8H8"}})


@pytest.mark.parametrize("species, top", [
    ({"smiles": "c1ccccc1[*:1]"}, {}),
    ({"smiles": "c1ccccc1[Cl:9]"}, {"labels": {9: "X"}}),
])
def test_generic_atoms_refuse_formula(species, top):
    with pytest.raises(ValidationError, match="formula can't be checked: the structure has 1 generic atom"):
        spec({"r": {**species, "formula": "C6H5"}}, **top)


def test_generic_atoms_printed_not_counted():
    s = spec({"r": {"smiles": "c1ccccc1[Cl:9]"}}, labels={9: "X"})
    assert v.formula_lines(s, ROOT) == ["formula: r: C6H5 + 1 generic atom (*, R or a labels: atom; not counted)"]


def test_validate_prints_formula_lines(capsys):
    assert v.main([str(ROOT / "examples/m3/m3_silver_sn1_x1.0.yaml")]) == 0
    assert "formula: oxonium: C4H11O+ (matches formula:)" in capsys.readouterr().out


def test_isotope_note_says_the_mass_number_is_not_drawn():
    """[18O] passes the checks but its mass number is not drawn: validate.py says so and how to mark the atom
    (M5 r7 fischer_label). An unlabelled spec gets no note."""
    (n,) = v.notes(spec({"me": {"smiles": "[CH3:2][18OH:1]"}}))
    assert n.startswith("note: species me: the mass number of 18O (1) is not drawn") and "highlight" in n
    assert v.notes(spec({"me": {"smiles": "CO"}})) == []
