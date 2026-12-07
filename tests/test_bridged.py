"""Bridged ring systems (inbox 2026-12-04/05, reserpine_woodward_retro): a scrambled cage from
SMILES gets a molfile hint, and `front:` names a crossing bond by atom ids, so a hand-drawn
molfile without map numbers can accept its bridge's crossing."""
from pathlib import Path

import pytest
from validate import validate

from chem_svg_cdxml import chem

SPECS = Path(__file__).parent / "specs"


@pytest.mark.parametrize("smiles, bridged", [
    ("C1CC2CCC1C2", True),                          # norbornane
    ("C1CN2CCC1CC2", True),                         # quinuclidine
    ("c1ccc2ccccc2c1", False),                      # naphthalene: fused, two shared atoms
    ("C1CCC2(CC1)CCCC2", False),                    # spiro: one shared atom
])
def test_bridged_atoms(smiles, bridged):
    mol = chem.parse_smiles(smiles)
    chem.layout_2d(mol)
    m = chem.to_molecule(mol, "x", 14.4)
    assert bool(chem.bridged_atoms(m)) == bridged


def test_front_names_molfile_atoms_by_index():
    """The lactone molfile has no map numbers: front: ["24-26"] (1-based indices) names its
    bridge bond, and the crossing is then accepted."""
    assert [p for p in validate(SPECS / "reserpine_lactone_x0.8.yaml") if p.startswith("geometry")] == []


def test_front_on_unmapped_smiles_and_no_bridged_hint_for_a_crossing_alone(tmp_path):
    """Adamantane's crossing is CoordGen's perspective drawing: no bridged-system hint for it, and
    front: by atom ids accepts it."""
    base = 'preset: acs1996_x0.8\nspecies:\n  adamantane: {smiles: "C1C2CC3CC1CC(C2)C3"%s}\n'
    plain, accepted = tmp_path / "a.yaml", tmp_path / "b.yaml"
    plain.write_text(base % "")
    accepted.write_text(base % ', front: ["8-9"]')
    problems = validate(plain)
    assert any("cross" in p for p in problems) and not any("bridged ring system" in p for p in problems)
    assert [p for p in validate(accepted) if p.startswith("geometry")] == []
