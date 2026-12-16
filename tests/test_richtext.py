"""Rich-text parsing and line layout (richtext.py, style-spec.md §3)."""

import re

import pytest

from chem_svg_cdxml import fontmetrics, richtext
from chem_svg_cdxml.preset import load_preset

needs_helvetica = pytest.mark.skipif(not fontmetrics.SYSTEM_HELVETICA.exists(), reason="Helvetica's metrics and glyphs")

P = load_preset("acs1996")


def runs(s):
    return [(r.text, r.style, r.script) for r in richtext.parse(s)]


@pytest.mark.parametrize("text, expected", [
    ("K2CO3", [("K", "regular", "base"), ("2", "regular", "sub"), ("CO", "regular", "base"), ("3", "regular", "sub")]),
    ("Pd(PPh3)4", [("Pd(PPh", "regular", "base"), ("3", "regular", "sub"), (")", "regular", "base"),
                   ("4", "regular", "sub")]),
    ("CH2Cl2", [("CH", "regular", "base"), ("2", "regular", "sub"), ("Cl", "regular", "base"), ("2", "regular", "sub")]),
    ("C12H25", [("C", "regular", "base"), ("12", "regular", "sub"), ("H", "regular", "base"), ("25", "regular", "sub")]),
    ("H3O+", [("H", "regular", "base"), ("3", "regular", "sub"), ("O", "regular", "base"), ("+", "regular", "sup")]),
    ("Cl−", [("Cl", "regular", "base"), ("−", "regular", "sup")]),
    ("2–4 h", [("2–4 h", "regular", "base")]),
    ("Br\\–", [("Br–", "regular", "base")]),  # escaped: a dash on purpose
    ("*n*-BuLi", [("n", "italic", "base"), ("-BuLi", "regular", "base")]),
])
def test_auto_sub_sup_italic(text, expected):
    assert runs(text) == expected


@pytest.mark.parametrize("text", ["B(OH)3, Br–", "Br-", "Cl- ion", "(Ph3P)2Pd–"])
def test_charge_needs_a_true_minus(text):
    """A hyphen or en dash where a charge sign goes is a typo for − (U+2212): an error."""
    with pytest.raises(ValueError, match="true minus"):
        richtext.parse(text)


@pytest.mark.parametrize("text", ["0 °C", "−78 °C", "(4:1)", "1,4-dioxane", "12 h", "90 °C, 12 h", "acetone, reflux",
                                  "THF, 0 °C", "n-BuLi", "65%"])
def test_untouched(text):
    assert runs(text) == [(text, "regular", "base")]


def test_escapes():
    assert runs("SN\\2") == [("SN2", "regular", "base")]
    assert runs("\\*") == [("*", "regular", "base")]
    assert runs("NH\\4+") == [("NH4+", "regular", "base")]


@pytest.mark.parametrize("text, expected", [
    ("hν", [("hν", "italic", "base")]),
    ("hν, ISC", [("hν", "italic", "base"), (", ISC", "regular", "base")]),
    ("*hν*", [("hν", "italic", "base")]),
    ("\\hν", [("hν", "regular", "base")]),
    ("Chν", [("Chν", "regular", "base")]),
    ("hνx", [("hνx", "regular", "base")]),
])
def test_h_nu_is_always_italic(text, expected):
    """Light, hν, is set italic by convention without markup (user review 2026-12-02)."""
    assert runs(text) == expected


def test_h_nu_is_italic_in_svg_and_cdxml():
    """m4_carbene's "hν" above its arrow: an oblique run in the SVG, face 2 in the CDXML."""
    from pathlib import Path

    from chem_svg_cdxml import build_figure, to_svg
    fig = build_figure(Path(__file__).parents[1] / "examples" / "m4" / "m4_carbene_x1.0.yaml")
    svg, off = to_svg(fig.root)
    assert re.search(r'font-style="italic"[^>]*>hν<', svg) or re.search(r'<tspan[^>]*italic[^>]*>hν', svg)
    assert re.search(r'<s [^>]*face="2"[^>]*>hν</s>', fig.cdxml(off))


def test_unclosed_italic():
    with pytest.raises(ValueError, match="unclosed"):
        richtext.parse("*n-BuLi")


def test_bold_base_style():
    assert runs("11") == [("11", "regular", "base")]
    assert [(r.text, r.style) for r in richtext.parse("4a", style="bold")] == [("4a", "bold")]


def test_layout_offsets():
    """Sub- and superscripts: 0.75 x size, dropped 0.23 / raised 0.3586 x size; runs are
    consecutive (each starts at the previous origin + advance)."""
    ln = richtext.layout_line("H3O+", 10.0, 50.0, 10.0, P)
    h, three, o, plus = ln.runs
    assert (three.size, three.y) == (pytest.approx(7.5), pytest.approx(52.3))
    assert (plus.size, plus.y) == (pytest.approx(7.5), pytest.approx(50 - 3.586))
    assert three.x == pytest.approx(h.x + h.advance())
    assert plus.x == pytest.approx(o.x + o.advance())
    assert ln.advance == pytest.approx(sum(r.advance() for r in ln.runs))


@needs_helvetica
def test_italic_run_face():
    ln = richtext.layout_line("*n*-BuLi", 0.0, 0.0, 10.0, P)
    assert ln.runs[0].style == "italic" and ln.runs[0].face.subfamily in ("Oblique", "Italic")
    assert ln.runs[1].x == pytest.approx(5.562, abs=0.002)  # scheme_multi_x1.0: n advance, no kern across


def test_line_pitch_rule():
    plain = richtext.layout_line("90 °C, 12 h", 0, 0, 10.0, P)
    sub = richtext.layout_line("1,4-dioxane/H2O (4:1)", 0, 0, 10.0, P)
    sub2 = richtext.layout_line("Pd(PPh3)4", 0, 0, 10.0, P)
    assert richtext.line_pitch(plain, plain, 10.0, P) == pytest.approx(10.05)  # scheme_basic_x1.0
    assert richtext.line_pitch(sub, plain, 10.0, P) == pytest.approx(10.825)  # scheme_multi_x1.0
    assert richtext.line_pitch(sub, sub2, 10.0, P) == pytest.approx(10.975)


@pytest.mark.parametrize("text, code", [
    ("C≡C", "U+2261"),  # in neither font
    pytest.param("A → B", "U+2192", marks=needs_helvetica),  # in Heros only: rejected so a spec passes or fails the same everywhere
])
def test_layout_line_rejects_characters_the_fonts_cannot_set(text, code):
    with pytest.raises(ValueError, match=re.escape(code)) as err:
        richtext.layout_line(text, 0.0, 0.0, 10.0, P, "cycle-in:0")
    assert str(err.value).startswith(f"cycle-in:0: {text}: ")


@pytest.mark.parametrize("text, expected", [
    ("Ru(bpy)3^2+", [("Ru(bpy)", "regular", "base"), ("3", "regular", "sub"), ("2+", "regular", "sup")]),
    ("Fe^3+", [("Fe", "regular", "base"), ("3+", "regular", "sup")]),
    ("Cu^+", [("Cu", "regular", "base"), ("+", "regular", "sup")]),
    ("*Ru(bpy)3^2+", None),  # an unclosed italic, not a ^ error: checked below
])
def test_caret_superscript(text, expected):
    """`^` sets the digits and sign after it as a superscript: a charge on a whole label (F2)."""
    if expected is None:
        with pytest.raises(ValueError, match="unclosed"):
            richtext.parse(text)
        return
    assert runs(text) == expected


@pytest.mark.parametrize("text, match", [("Fe^", "takes digits and a sign"), ("Fe^x", "takes digits and a sign"),
                                         ("Fe^2-", "true minus"), ("Fe^2–", "true minus")])
def test_caret_superscript_errors(text, match):
    with pytest.raises(ValueError, match=match):
        richtext.parse(text)


def test_caret_superscript_in_cdxml():
    """The photoredox example's Ru(bpy)3^2+: a superscript run, face 64 in the CDXML (§13.1)."""
    from pathlib import Path

    from chem_svg_cdxml import build_figure, to_svg
    fig = build_figure(Path(__file__).parents[1] / "examples" / "m6" / "m6_photoredox_cycles_x1.0.yaml")
    _, off = to_svg(fig.root)
    assert re.search(r'<s [^>]*face="64"[^>]*>2\+</s>', fig.cdxml(off))


@pytest.mark.parametrize("text, expected", [
    ("*k*_{act}", [("k", "italic", "base"), ("act", "regular", "sub")]),        # inbox 2026-12-16
    ("*k*_a_c_t", [("k", "italic", "base"), ("act", "regular", "sub")]),        # the old workaround, same runs
    ("*k*_{*app*}", [("k", "italic", "base"), ("app", "italic", "sub")]),
    ("*k*_{obs} = 2 s^−", [("k", "italic", "base"), ("obs", "regular", "sub"), (" = 2 s", "regular", "base"),
                          ("−", "regular", "sup")]),
    ("T_{\\}}", [("T", "regular", "base"), ("}", "regular", "sub")]),
])
def test_subscript_group(text, expected):
    """`_{…}` subscripts every character up to the `}`; `_x` still takes one character."""
    assert runs(text) == expected


def test_subscript_group_unclosed():
    with pytest.raises(ValueError, match="unclosed '_\\{'"):
        richtext.parse("*k*_{act")


def test_no_break_inside_subscript_group():
    assert richtext.break_points("*k*_{rate const} high") == [(16, False)]
