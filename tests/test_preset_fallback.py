"""A preset written before a release added sections loads, with the missing values derived from acs1996
and a warning (derive.fill_missing, preset.load_preset; README "Adding a style")."""

from __future__ import annotations

import shutil
from pathlib import Path

import pytest
import yaml
from validate import main as validate_main

from chem_svg_cdxml import derive
from chem_svg_cdxml.derive import flat
from chem_svg_cdxml.preset import PRESET_DIR, available, load_preset, stale_warning

ROOT = Path(__file__).resolve().parents[1]
NEW_IN_1_0 = ("retro", "no_reaction", "ts")  # sections and keys 1.0 added (Phase C)
NEW_CDXML_KEYS = ("retro_heads", "mark_box_pad", "retro_box_tip")


@pytest.mark.parametrize("name", available())
def test_shipped_presets_are_complete(name):
    assert load_preset(name).filled == []
    assert stale_warning(load_preset(name), name) is None


def _older(tmp_path: Path, name: str) -> Path:
    """`name`'s preset as a 0.5 user preset would be: without the 1.0 sections, with its CDXML files."""
    raw = yaml.safe_load((PRESET_DIR / f"{name}.yaml").read_text())
    for k in NEW_IN_1_0:
        raw.pop(k)
    for k in NEW_CDXML_KEYS:
        raw["cdxml"].pop(k)
    (tmp_path / "cdxml").mkdir()
    for suffix in (".xml", ".nicknames.xml"):
        shutil.copy(PRESET_DIR / "cdxml" / f"{name}{suffix}", tmp_path / "cdxml" / f"old{suffix}")
    path = tmp_path / "old.yaml"
    path.write_text(yaml.safe_dump(raw, sort_keys=False, allow_unicode=True))
    return path


@pytest.mark.parametrize("name", ["presentation_x1.0", "acs1996_x0.6"])
def test_older_preset_filled_by_the_new_preset_rules(name, tmp_path, capsys):
    path = _older(tmp_path, name)
    p = load_preset(str(path))
    assert "WARNING: preset" in capsys.readouterr().err  # on stderr when it loads
    assert {k.split(".")[0] for k in p.filled} == {*NEW_IN_1_0, "cdxml"}
    assert set(p.filled) <= set(p.derived)
    # the rules new_preset.py derives these with: the shipped presets' values (measured ones within 0.02 pt)
    real, got = flat(load_preset(name).model_dump()), flat(p.model_dump())
    for key in p.filled:
        a, b = real[key], got[key]
        if isinstance(a, list):
            assert a == b, key
        else:
            assert b == pytest.approx(a, abs=0.02), key
    msg = stale_warning(p, "old")
    assert "17 values" in msg and "retro (5)" in msg and "Rebuild the preset from a new style probe" in msg


def test_validate_prints_the_warning(tmp_path, capsys):
    _older(tmp_path, "presentation_x1.0")
    spec = tmp_path / "s.yaml"
    spec.write_text((ROOT / "examples/m2/m2_retro_x1.0.yaml").read_text().replace("preset: acs1996", "preset: old.yaml"))
    assert validate_main([str(spec)]) == 0
    out = capsys.readouterr().out
    assert "  warning: preset" in out and "is older than this version" in out


def test_no_rule_scales_by_the_bond_length():
    known = {k: derive.Value(v, "preset", "") for k, v in derive.base_values()[1].items()}
    known["lengths.bond_length"] = derive.Value(2 * derive.BASE_BOND_LENGTH, "preset", "")
    base = dict(derive.base_values()[1]) | {"future.size": 1.5, "future.pair": [1, 2], "future.name": "x"}
    out = derive.derive(base, [], known, strict=False)
    assert (out["future.size"].value, out["future.pair"].value, out["future.name"].value) == (3.0, [2, 4], "x")
    with pytest.raises(ValueError, match="no source for preset value 'future.size'"):
        derive.derive(base, [], known)
