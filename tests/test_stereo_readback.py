"""validate.py's `stereo:` info lines: RDKit's CIP labels per species by atom id (M5 r5, 2026-12-16:
inversion and bicyclic agents checked R/S and exo/endo with RDKit by hand)."""

from pathlib import Path

import validate as v

from chem_svg_cdxml.spec import Spec

ROOT = Path(__file__).resolve().parents[1]


def lines(species: dict) -> list[str]:
    return v.stereo_lines(Spec.model_validate({"species": species}), ROOT)


def test_centres_by_map_number_else_index():
    assert lines({"a": {"smiles": "C[C@H](N)C(=O)O"}, "b": {"smiles": "[CH3:7][C@@H:3]([NH2:1])C(=O)O"}}) == [
        "stereo: a: C2 S", "stereo: b: C3 R"]


def test_double_bond_and_unspecified():
    assert lines({"e": {"smiles": "C/C=C/C"}, "u": {"smiles": "CC=CC"}, "ala": {"smiles": "CC(N)C(=O)O"}}) == [
        "stereo: e: C2=C3 E", "stereo: u: C2=C3 ?", "stereo: ala: C2 ?"]


def test_no_line_without_stereo_or_for_cage_bridgeheads():
    assert lines({"eth": {"smiles": "CCO"}, "nb": {"smiles": "C1CC2CCC1C2"}, "trop": {"smiles": "CN1C2CCC1CC(C2)"},
                  "benz": {"smiles": "c1ccccc1"}}) == []


def test_camphor_unspecified_is_reported():
    assert lines({"c": {"smiles": "CC1(C)C2CCC1(C)C(=O)C2"}}) == ["stereo: c: C4 ?, C7 ?"]


def test_exo_endo_differ():
    exo = "O[C@@H]1C[C@@H]2CC[C@H]1C2"
    endo = "O[C@H]1C[C@@H]2CC[C@H]1C2"
    (a,), (b,) = lines({"x": {"smiles": exo}}), lines({"n": {"smiles": endo}})
    assert a.split(": ")[2].split(", ")[0] != b.split(": ")[2].split(", ")[0]


def test_printed_by_main(capsys, tmp_path):
    p = tmp_path / "s.yaml"
    p.write_text('preset: acs1996\nspecies:\n  a: {smiles: "C[C@H](N)C(=O)O"}\n')
    assert v.main([str(p)]) == 0
    assert "  stereo: a: C2 S" in capsys.readouterr().out
