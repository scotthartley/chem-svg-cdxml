"""Font fallback order without system Helvetica: system Arial, then the bundled Heros
(fontmetrics.load_face, preview.default_font_files, svg_writer.FONT_FAMILY; style-spec.md "Fallback font")."""

from __future__ import annotations

from pathlib import Path

import pytest

from chem_svg_cdxml import fontmetrics, preview
from chem_svg_cdxml.svg_writer import FONT_FAMILY

MISSING = Path("/nonexistent/Helvetica.ttc")
HAS_ARIAL = all(fontmetrics.system_arial_path(s) for s in ("Regular", "Bold", "Oblique"))


@pytest.fixture
def no_helvetica(monkeypatch):
    """SYSTEM_HELVETICA moved away, with the face caches cleared before and after."""
    def clear():
        fontmetrics.load_system_helvetica.cache_clear()
        fontmetrics.load_system_arial.cache_clear()
    monkeypatch.setattr(fontmetrics, "SYSTEM_HELVETICA", MISSING)
    monkeypatch.setattr(preview, "SYSTEM_HELVETICA", MISSING)
    clear()
    yield monkeypatch
    clear()


@pytest.mark.skipif(not HAS_ARIAL, reason="system Arial not installed")
@pytest.mark.parametrize("sub", ["Regular", "Bold", "Oblique"])
def test_arial_before_heros(no_helvetica, sub):
    with pytest.warns(UserWarning, match=r"System Helvetica unavailable; measuring with Arial"):
        face = fontmetrics.load_face(sub)
    assert face.family == "Arial" and face.path == fontmetrics.system_arial_path(sub)
    assert face.is_fallback  # faces_used marks it [FALLBACK]
    assert face.has_char("′")  # R′ needs no glyph fallback in Arial


def test_heros_without_arial(no_helvetica):
    no_helvetica.setattr(fontmetrics, "SYSTEM_ARIAL", {s: (MISSING,) for s in fontmetrics.SYSTEM_ARIAL})
    no_helvetica.setattr(preview, "system_arial_path", fontmetrics.system_arial_path)
    with pytest.warns(UserWarning, match=r"measuring with TeXGyreHeros Regular"):
        face = fontmetrics.load_face("Regular")
    assert face.path == fontmetrics.FALLBACK_FILES["Regular"]
    assert preview.default_font_files()[0] == str(fontmetrics.FALLBACK_FILES["Regular"])


def test_no_fallback_means_helvetica_only(no_helvetica):
    with pytest.raises((OSError, LookupError)):
        fontmetrics.load_face("Regular", allow_fallback=False)


@pytest.mark.skipif(not HAS_ARIAL, reason="system Arial not installed")
def test_font_files_arial_before_heros(no_helvetica):
    files = preview.default_font_files()
    arial = [str(fontmetrics.system_arial_path(s)) for s in ("Regular", "Bold", "Oblique")]
    assert files[:3] == arial
    assert files.index(str(fontmetrics.FALLBACK_FILES["Regular"])) > 2


@pytest.mark.skipif(not fontmetrics.SYSTEM_HELVETICA.exists(), reason="system Helvetica not installed")
def test_font_files_with_helvetica_skip_arial():
    files = preview.default_font_files()
    assert files[0] == str(fontmetrics.SYSTEM_HELVETICA)
    assert not any("Arial" in f or "arial" in f for f in files)  # resvg can't pick Arial over the face measured


def test_family_order():
    families = [f.strip().strip("'") for f in FONT_FAMILY.split(",")]
    assert families[:3] == ["Helvetica", "Arial", "TeX Gyre Heros"]
