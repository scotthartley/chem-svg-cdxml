"""The spec's `schema:` version and deprecated keys (spec.py; references/scheme-schema.md, Compatibility)."""

from pathlib import Path

import pytest
import yaml
from pydantic import ValidationError

import chem_svg_cdxml.spec as spec_mod
from chem_svg_cdxml.spec import Spec

ROOT = Path(__file__).resolve().parents[1]
SPECIES = {"a": {"smiles": "CCO"}, "b": {"smiles": "CC=O"}}
STEPS = [{"from": "a", "to": "b", "above": "PCC"}]

# one example per spec kind: M1 species, scheme, mechanism, resonance, cycle, polymers
KINDS = ["m1/m1_smiles_x1.0", "m2/m2_scheme_multi_x1.0", "m3/m3_sn2_x0.8", "m4/m4_resonance_x1.0",
         "m6/m6_enamine_cycle_x1.0", "m7/m7_polymers_x1.0"]


def load(raw: dict, base: Path = ROOT) -> Spec:
    return Spec.model_validate(raw, context={"base_dir": base})


def test_missing_schema_means_1():
    assert load({"species": SPECIES, "steps": STEPS}).order() == ["a", "b"]


@pytest.mark.parametrize("kind", KINDS)
def test_every_spec_kind_accepts_schema_1(kind):
    path = ROOT / "examples" / f"{kind}.yaml"
    raw = yaml.safe_load(path.read_text())
    assert "schema" not in raw
    assert load({"schema": 1, **raw}, path.parent).model_dump() == load(raw, path.parent).model_dump()


def test_newer_schema_names_the_version_needed():
    with pytest.raises(ValidationError, match="this spec needs schema 2; this chem-svg-cdxml supports schema 1"):
        load({"schema": 2, "species": SPECIES, "steps": STEPS, "some_new_key": True})


@pytest.mark.parametrize("bad", [0, -1, 1.5, 1.0, "1", True, None])
def test_schema_must_be_a_whole_number_from_1(bad):
    with pytest.raises(ValidationError, match="must be a whole number ≥ 1"):
        load({"schema": bad, "species": SPECIES, "steps": STEPS})


def test_production_has_no_deprecated_keys():
    assert spec_mod.DEPRECATED_KEYS == {}  # schema 1: nothing renamed yet (a rename adds a CHANGELOG line)


def test_deprecated_key_is_accepted_and_reported(monkeypatch, tmp_path, capsys):
    import validate as v
    monkeypatch.setattr(spec_mod, "DEPRECATED_KEYS", {"arrow_heads": "arrow_head", "steps.*.over_text": "steps.*.above"})
    f = tmp_path / "old.yaml"
    f.write_text(yaml.safe_dump({"arrow_heads": "standard", "species": SPECIES,
                                 "steps": [{"from": "a", "to": "b", "over_text": "PCC"}]}))
    s = spec_mod.load_spec(f)
    assert s.arrow_head == "standard" and s.steps[0].lines()[0] == ["PCC"]
    assert v.main([str(f)]) == 0
    out = capsys.readouterr().out
    assert "OK" in out
    assert "deprecated: arrow_heads → use arrow_head" in out
    assert "deprecated: steps.1.over_text → use steps.1.above" in out


def test_deprecated_and_new_key_together_is_an_error(monkeypatch):
    monkeypatch.setattr(spec_mod, "DEPRECATED_KEYS", {"arrow_heads": "arrow_head"})
    with pytest.raises(ValidationError, match="arrow_heads is deprecated and arrow_head is also given"):
        load({"arrow_heads": "standard", "arrow_head": "large", "species": SPECIES, "steps": STEPS})
