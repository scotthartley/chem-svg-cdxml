"""The style probe's version in generated presets (F7, style-spec.md §16): new_preset.py records it, and a preset
built before a later probe version measured some of its derived values loads with a warning naming them
(derive.PROBE_VERSIONS, derive.probe_stale, preset.stale_warning)."""

from __future__ import annotations

import re
import shutil
import sys
from fnmatch import fnmatchcase
from pathlib import Path

import pytest
import yaml
from validate import main as validate_main

from chem_svg_cdxml import derive
from chem_svg_cdxml import preset as preset_mod
from chem_svg_cdxml.derive import PROBE_VERSION, PROBE_VERSIONS, ProbeVersion, base_values
from chem_svg_cdxml.preset import PRESET_DIR, available, load_preset, stale_warning

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
import new_preset as np  # noqa: E402
from chemdraw_refs import probe  # noqa: E402

PROBES = REPO / "reference_renders" / "probes"
GENERATED = {"presentation_x1.0"}  # shipped presets built from a probe; the ACS presets are measured from references


def _future(*keys: str) -> tuple[ProbeVersion, ...]:
    return (*PROBE_VERSIONS, ProbeVersion(PROBE_VERSION + 1, "2027-01-01", "a future specimen", keys))


def _copy(tmp_path: Path, name: str, edit=lambda raw: raw) -> Path:
    """`name`'s preset as a user's file, with its CDXML header and nicknames, after `edit` on its YAML."""
    raw = edit(yaml.safe_load((PRESET_DIR / f"{name}.yaml").read_text()))
    (tmp_path / "cdxml").mkdir(exist_ok=True)
    for suffix in (".xml", ".nicknames.xml"):
        shutil.copy(PRESET_DIR / "cdxml" / f"{name}{suffix}", tmp_path / "cdxml" / f"mine{suffix}")
    path = tmp_path / "mine.yaml"
    path.write_text(yaml.safe_dump(raw, sort_keys=False, allow_unicode=True))
    return path


@pytest.fixture
def fresh():
    load_preset.cache_clear()
    yield
    load_preset.cache_clear()


def test_versions_are_ordered_and_name_real_keys():
    assert [v.version for v in PROBE_VERSIONS] == list(range(1, len(PROBE_VERSIONS) + 1))
    assert [v.date for v in PROBE_VERSIONS] == sorted(v.date for v in PROBE_VERSIONS)
    assert PROBE_VERSION == PROBE_VERSIONS[-1].version and derive.RELEASED_PROBE <= PROBE_VERSION
    keys = base_values()[1]
    for v in PROBE_VERSIONS:
        for pat in v.keys:
            assert any(fnmatchcase(k, pat) for k in keys), f"probe version {v.version}: {pat!r} matches no acs1996 key"


@pytest.mark.parametrize("name", available())
def test_shipped_presets_record_their_probe(name):
    p = load_preset(name)
    assert (p.probe_version is not None) == (name in GENERATED)
    assert stale_warning(p, name) is None


def test_generated_yaml_records_the_version():
    values = {"lengths.bond_length": derive.Value(14.4, "settings", ""), "font_family": derive.Value("Helvetica", "settings", "")}
    head = np.preset_yaml("mine", values | _all_values(), "probe.cdxml").splitlines()[:8]
    assert f"probe_version: {PROBE_VERSION}  # the style probe version this preset was built from (derive.PROBE_VERSIONS)" in head
    assert yaml.safe_load("\n".join(head))["probe_version"] == PROBE_VERSION


def _all_values() -> dict:
    return {k: derive.Value(v, "derived", "test") for k, v in base_values()[1].items() if k != "lengths.bond_length"}


def test_presentation_lists_every_value_it_carries_over():
    """Its `derived` list covers every key the build would carry over, but those its comments say were taken from the probe
    by hand (the hydrogen bond's stroke and dash) and the wrap width given as an option."""
    path = PROBES / "style_probe_presentation_x1.0.cdxml"
    if not path.exists():
        pytest.skip(f"no {path.name}")
    text = (PRESET_DIR / "presentation_x1.0.yaml").read_text()
    by_hand = {f"ts.{k}" for k in re.findall(r"^  (\w+): .*# probe:", text.split("\nts:")[1].split("\n\n")[0], re.M)}
    assert by_hand == {"ts.hbond_width", "ts.hbond_dash"}
    built = np.collect(probe.single_file(path), {"scheme.wrap_width": 900.0})
    carried = {k for k, v in built.items() if v.source == "derived"} - by_hand
    assert carried <= set(load_preset("presentation_x1.0").derived)


def test_a_later_probe_measuring_a_derived_value_warns(monkeypatch, tmp_path, capsys, fresh):
    monkeypatch.setattr(derive, "PROBE_VERSIONS", _future("bracket.lip_length", "ts.hbond_*", "haptic.ellipse_*"))
    path = _copy(tmp_path, "presentation_x1.0")
    p = load_preset(str(path))
    assert "WARNING: preset" in capsys.readouterr().err
    msg = stale_warning(p, "mine")
    assert f"It was built from style probe version 2; version {PROBE_VERSION + 1} (2027-01-01) measures 5 of its values" in msg
    # the hydrogen bond's values were measured by hand from the probe (not derived): not named
    assert "bracket.lip_length, haptic.ellipse_a_5, haptic.ellipse_a_6, haptic.ellipse_b_5, haptic.ellipse_b_6." in msg
    assert "ts.hbond" not in msg and "lacks" not in msg and "Rebuild the preset from a new style probe" in msg


def test_built_from_the_current_probe_no_warning(monkeypatch, tmp_path, fresh):
    monkeypatch.setattr(derive, "PROBE_VERSIONS", _future("bracket.lip_length"))
    path = _copy(tmp_path, "presentation_x1.0", lambda raw: raw | {"probe_version": PROBE_VERSION + 1})
    assert stale_warning(load_preset(str(path)), "mine") is None


def test_measured_presets_never_warn(monkeypatch, fresh):
    monkeypatch.setattr(derive, "PROBE_VERSIONS", _future("bracket.*", "scheme.*"))
    assert stale_warning(load_preset("acs1996_x0.8"), "acs1996_x0.8") is None


def test_a_preset_from_before_the_version_was_recorded(monkeypatch, tmp_path, fresh):
    """A 1.0.x build has no probe_version: it was built from the probe 1.0 shipped."""
    monkeypatch.setattr(derive, "PROBE_VERSIONS", _future("bracket.lip_length"))
    path = _copy(tmp_path, "presentation_x1.0", lambda raw: {k: v for k, v in raw.items() if k != "probe_version"})
    msg = stale_warning(load_preset(str(path)), "mine")
    assert "built from style probe version 2 (chem-svg-cdxml 1.0); version 3 (2027-01-01) measures 1 of its values" in msg


def test_several_later_versions(monkeypatch):
    monkeypatch.setattr(derive, "PROBE_VERSIONS", (*_future("bracket.lip_length"),
                                                    ProbeVersion(PROBE_VERSION + 2, "2027-02-01", "another", ("scheme.arrow_gap",))))
    later, keys = derive.probe_stale(PROBE_VERSION, ["bracket.lip_length", "scheme.arrow_gap", "scheme.plus_gap"])
    assert [v.version for v in later] == [PROBE_VERSION + 1, PROBE_VERSION + 2]
    assert keys == ["bracket.lip_length", "scheme.arrow_gap"]
    p = preset_mod.Preset.model_validate(load_preset("presentation_x1.0").model_dump() | {"probe_version": PROBE_VERSION})
    assert f"versions {PROBE_VERSION + 1} (2027-01-01), {PROBE_VERSION + 2} (2027-02-01) measure 2 of its values" in stale_warning(p, "x")


def test_a_preset_from_a_newer_probe(tmp_path, fresh):
    path = _copy(tmp_path, "presentation_x1.0", lambda raw: raw | {"probe_version": PROBE_VERSION + 1})
    msg = stale_warning(load_preset(str(path)), "mine")
    assert f"style probe version {PROBE_VERSION + 1}, newer than this version of chem-svg-cdxml knows ({PROBE_VERSION})" in msg


def test_stale_with_missing_sections_says_both(monkeypatch, tmp_path, fresh):
    monkeypatch.setattr(derive, "PROBE_VERSIONS", _future("bracket.lip_length"))
    path = _copy(tmp_path, "presentation_x1.0", lambda raw: {k: v for k, v in raw.items() if k != "ts"})
    msg = stale_warning(load_preset(str(path)), "mine")
    assert "It lacks 4 values (ts (4))" in msg and "measures 1 of its values" in msg
    assert "ts.dash_length" not in msg  # filled values aren't named twice


def test_validate_prints_the_probe_warning(monkeypatch, tmp_path, capsys, fresh):
    monkeypatch.setattr(derive, "PROBE_VERSIONS", _future("bracket.lip_length"))
    _copy(tmp_path, "presentation_x1.0")
    spec = tmp_path / "s.yaml"
    spec.write_text((REPO / "examples/m2/m2_retro_x1.0.yaml").read_text().replace("preset: acs1996", "preset: mine.yaml"))
    assert validate_main([str(spec)]) == 0
    out = capsys.readouterr().out
    assert "  warning: preset" in out and "mine.yaml' is older than this version" in out and "measures 1 of its values" in out


def test_build_names_the_version(tmp_path, capsys):
    path = PROBES / "style_probe_x0.8.cdxml"
    if not path.exists():
        pytest.skip(f"no {path.name}: one ChemDraw round on the probe")
    assert np.main(["build", "--name", "mine", "--probe", str(path), "--out-dir", str(tmp_path)]) == 0
    assert capsys.readouterr().out.startswith(f"style probe version {PROBE_VERSION}\n")
    assert yaml.safe_load((tmp_path / "mine.yaml").read_text())["probe_version"] == PROBE_VERSION


def test_old_probe_refused_with_the_version(tmp_path, capsys):
    bad = tmp_path / "old_probe.cdxml"
    assert np.main(["build", "--name", "mine", "--probe", str(bad)]) == 1
    assert f"A probe saved before version {PROBE_VERSION} lacks its newer specimens" in capsys.readouterr().err
