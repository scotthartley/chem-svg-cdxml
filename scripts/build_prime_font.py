"""Write fonts/prime-fallback.ttf: one glyph, the prime ′ (U+2032), for the TeX Gyre Heros fallback.

Heros has no ′, so a generic label R′ (spec `labels: {6: "R'"}`) would lose its prime wherever
system Helvetica is missing (claude.ai chat, Linux). fontmetrics measures ′ from this font
when a Heros face lacks it, and preview.rasterize loads it, so resvg's glyph fallback draws it.
The SVG and CDXML still say U+2032, which Helvetica draws with its own glyph.

The glyph is system Helvetica Regular's "minute" (U+2032), measured from
/System/Library/Fonts/Helvetica.ttc (2048 upm: advance 682, the wedge (598, 1502) (331, 913)
(193, 913) (376, 1502)), scaled to Heros' 1000 upm. Run it again only to change the glyph:

    uv run python scripts/build_prime_font.py
"""

from __future__ import annotations

from pathlib import Path

from fontTools.fontBuilder import FontBuilder
from fontTools.pens.ttGlyphPen import TTGlyphPen

OUT = Path(__file__).resolve().parents[1] / "fonts" / "prime-fallback.ttf"
UPM = 1000
HELVETICA_UPM = 2048
ADVANCE = 682  # Helvetica Regular units
WEDGE = [(598, 1502), (331, 913), (193, 913), (376, 1502)]
FAMILY = "Prime Fallback"


def build(out: Path = OUT) -> Path:
    s = UPM / HELVETICA_UPM
    pts = [(round(x * s), round(y * s)) for x, y in WEDGE]
    pen = TTGlyphPen(None)
    pen.moveTo(pts[0])
    for p in pts[1:]:
        pen.lineTo(p)
    pen.closePath()
    fb = FontBuilder(UPM, isTTF=True)
    fb.setupGlyphOrder([".notdef", "minute"])
    fb.setupCharacterMap({0x2032: "minute"})
    fb.setupGlyf({".notdef": TTGlyphPen(None).glyph(), "minute": pen.glyph()})
    fb.setupHorizontalMetrics({".notdef": (500, 0), "minute": (round(ADVANCE * s), min(x for x, _ in pts))})
    fb.setupHorizontalHeader(ascent=800, descent=-200)
    # resvg (fontdb) skips a face without a full name table
    fb.setupNameTable({"familyName": FAMILY, "styleName": "Regular", "uniqueFontIdentifier": "PrimeFallback-Regular",
                       "fullName": f"{FAMILY} Regular", "psName": "PrimeFallback-Regular", "version": "Version 1.000"})
    fb.setupOS2(sTypoAscender=800, sTypoDescender=-200, sTypoLineGap=0, usWinAscent=800, usWinDescent=200,
                sxHeight=500, sCapHeight=700)
    fb.setupPost()
    fb.save(str(out))
    return out


if __name__ == "__main__":
    print(build())
