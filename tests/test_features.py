"""The species-feature table (features.py): the parse order and the resonance refusals keep the
order the code had before the table (pre-1.1 consolidation, docs/refactor-1.1.md stages 6–7)."""

import pytest

from chem_svg_cdxml import features
from chem_svg_cdxml.spec import Spec


def _spec(contrib: dict) -> dict:
    return {"preset": "acs1996",
            "species": {"a": {"smiles": "[O:1]=[C:2][C-:3]", **contrib}, "b": {"smiles": "[O-:1][C:2]=[C:3]"}},
            "steps": [{"resonance": ["a", "b"]}]}


@pytest.mark.parametrize("contrib, want", [
    ({"chair": True, "bracket": True}, "bracket species 'a'"),  # bracket is checked before chair
    ({"chair": True, "loop": {"text": "x"}}, "chair species 'a'"),  # chair before loop
])
def test_first_refusal_keeps_its_order(contrib, want):
    with pytest.raises(ValueError, match=want):
        Spec.model_validate(_spec(contrib))


def test_every_refusal_has_a_place_in_the_order():
    named = {f.name for f in features.FEATURES if f.resonance} | set(features.NOT_CONTRIBUTORS)
    assert set(features.RESONANCE_ORDER) == named


def test_marks_follow_the_table():
    """haptic, aromatic_circles, coordination, atrop: the order spec.parse_species marked them in."""
    marks = [f.name for f in features.FEATURES if f.mark is not None]
    assert marks == ["haptic", "aromatic_circles", "coordination", "atrop"]
    assert [f.name for f in features.FEATURES if f.source is not None] == ["polymer", "transition_state"]


def test_layouts_follow_chem_layouts_old_order():
    """chem._layout's branches before the table: the first that takes the mol wins."""
    assert [f.name for f in features.FEATURES if f.layout is not None] == [
        "polymer", "chain_end", "haptic", "coordination", "transition_state", "chair", "bicyclic"]
    assert {f.name for f in features.FEATURES if f.own_layout} == {"haptic", "coordination", "transition_state"}
    assert [f.name for f in features.FEATURES if f.finish is not None] == ["haptic", "atrop"]
