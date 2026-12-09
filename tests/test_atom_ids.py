"""Atom.id: the map number, else idx + 1, unique within a species (inbox 2026-12-02)."""
from pathlib import Path

import pytest
from rdkit import Chem

from chem_svg_cdxml import chem
from chem_svg_cdxml.draw_mol import Drawer
from chem_svg_cdxml.label_checks import check_labels
from chem_svg_cdxml.parts import species_parts
from chem_svg_cdxml.preset import load_preset
from chem_svg_cdxml.spec import Spec
from chem_svg_cdxml.species import molecules

HERE = Path(__file__).parent
MIXED = ["C[C:1](C)(C)[Br:2]", "FB(F)[F:1]", "F[B:3](F)F", "Cl[C:2](Cl)(Cl)[Cl:1]", "CC(C)=[O+:2][B-:3](F)(F)F"]


@pytest.mark.parametrize("smiles, ids", [("C[C:1](C)(C)[Br:2]", ["5", "1", "3", "4", "2"]),
                                         ("CCO", ["1", "2", "3"]),
                                         ("[CH3:2][OH:1]", ["2", "1"])])
def test_atom_ids_keep_maps_and_idx(smiles, ids):
    """Maps and free idx + 1 numbers are kept; an unmapped atom whose idx + 1 is a map number
    takes the next free number (the unmapped CH3 of C[C:1]… used to be id 1, like [C:1])."""
    assert chem.atom_ids(Chem.MolFromSmiles(smiles)) == ids


@pytest.mark.parametrize("smiles", MIXED)
def test_mixed_maps_give_unique_label_sources(smiles):
    """Mixed mapped / unmapped atoms: every atom id, and so every label's atom: source, is unique,
    and each label's source finds its own atom (check_labels looks up the label's own bonds by
    it; a shared id gave it another atom's bonds, a false 'label overlaps bond', and skipped the
    overlap test between the two labels)."""
    s = Spec.model_validate({"species": {"x": {"smiles": smiles, "show_carbons": "terminal"}}})
    d = Drawer(molecules(s, HERE)[0], load_preset("acs1996"))
    ids = [a.id for a in d.mol.atoms]
    assert len(set(ids)) == len(ids)
    group = d.draw("x")
    srcs = {src for _, _, src in species_parts(group).labels}  # a label's runs share its source
    assert srcs == {f"atom:{d.mol.atoms[i].id}" for i in d.labels}
    assert len(srcs) == len(d.labels)
    for i in d.labels:
        assert d.mol.by_id(d.mol.atoms[i].id).idx == i
    assert check_labels("x", group, d.mol, d) == []
