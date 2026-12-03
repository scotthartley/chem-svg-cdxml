"""A generic label's apostrophe is drawn as a prime: `labels: {6: "R'"}` shows R′ (U+2032) in the
SVG and the CDXML label text, and the TeX Gyre Heros fallback measures and draws ′ from
fonts/prime-fallback.ttf (inbox 2026-12-02)."""

from __future__ import annotations

import io
from pathlib import Path

import numpy as np
from cdxml_helpers import exported
from lxml import etree
from PIL import Image

from chem_svg_cdxml import fontmetrics
from chem_svg_cdxml.figure import render_spec
from chem_svg_cdxml.preview import rasterize
from chem_svg_cdxml.svg_writer import to_svg

PRIME = "′"
REPO = Path(__file__).resolve().parents[1]
BF3 = "examples/m3/m3_bf3_x1.0.yaml"


def test_generic_label_draws_a_prime():
    svg = to_svg(render_spec(REPO / BF3))[0]
    texts = "".join(etree.fromstring(svg.encode()).itertext())
    assert f"R{PRIME}" in texts
    assert "R'" not in texts


def test_cdxml_label_text_is_the_prime_and_the_nickname_as_typed():
    root = etree.fromstring(exported(BF3).encode())
    nodes = [n for n in root.iter("n") if n.get("NodeType") == "GenericNickname" and n.get("GenericNickname") != "R"]
    assert nodes and all(n.get("GenericNickname") == "R'" for n in nodes)
    assert all("".join(s.text for s in n.iter("s")) == f"R{PRIME}" for n in nodes)


def test_heros_measures_the_prime_as_helveticas():
    face = fontmetrics.load_fallback("Regular")
    assert not face._owns(PRIME) and face.has_char(PRIME)
    assert abs(face.advance(PRIME, 10) - 10 * 682 / 2048) < 0.01  # Helvetica Regular's ′ advance
    x0, y0, x1, y1 = face.ink_bounds(PRIME, 10)
    assert y0 > 4 and y1 > 7  # a raised mark, as the glyph
    assert face.advance(f"R{PRIME}", 10) == face.advance("R", 10) + face.advance(PRIME, 10)  # no kerning across fonts
    assert not fontmetrics.load_fallback("Bold").has_char(PRIME)  # Regular labels only


def _ink(text: str) -> np.ndarray:
    svg = (f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 30 16" width="30pt" height="16pt">'
           f'<text x="2" y="13" font-family="Helvetica, \'TeX Gyre Heros\'" font-size="12">{text}</text></svg>')
    files = [str(p) for p in fontmetrics.FALLBACK_FILES.values()] + [str(fontmetrics.GLYPH_FALLBACK_FILE)]
    return np.asarray(Image.open(io.BytesIO(rasterize(svg, 8, font_files=files))).convert("RGBA"))[:, :, 3]


def test_heros_preview_draws_the_prime():
    face = fontmetrics.load_fallback("Regular")
    extra = _ink(f"R{PRIME}").astype(int) - _ink("R").astype(int)
    ys, xs = np.nonzero(extra > 128)
    assert len(xs) > 20
    px = 8
    x0, y0, x1, y1 = face.ink_bounds(PRIME, 12)
    left = (2 + face.advance("R", 12) + x0) * px
    assert abs(xs.min() - left) < 2 and ys.max() < (13 - y0) * px + 2  # where fontmetrics puts it
