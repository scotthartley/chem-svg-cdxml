"""Captions under species (C18, release-1.1.md stage 7): `captions:` beside `numbers:`, richtext markup
with `**…**` bold, a list for several lines; numbers without steps. The text under a species (placed.Tag):
its bold number, then its caption lines, each ink-centered under the species and stacked at line_pitch; the
first lines of a row on one baseline (number_gap below the row's lowest ink)."""

import pytest
from lxml import etree
from pydantic import ValidationError

from chem_svg_cdxml import richtext
from chem_svg_cdxml.figure import build_figure, spec_cdxml
from chem_svg_cdxml.preset import load_preset
from chem_svg_cdxml.spec import load_spec

PRESET = load_preset("acs1996")
SIZE = PRESET.text.caption_size


def _write(tmp_path, text):
    path = tmp_path / "spec.yaml"
    path.write_text(text)
    return path


def _center(box):
    return (box[0] + box[2]) / 2


# ---------------------------------------------------------------- richtext


def test_bold_markup():
    assert richtext.parse("from **12** (2 h)") == [
        richtext.Run("from "), richtext.Run("12", "bold"), richtext.Run(" (2 h)")]
    assert [r.style for r in richtext.parse("*R*-**3**")] == ["italic", "regular", "bold"]


@pytest.mark.parametrize("text, msg", [
    ("**3", r"unclosed '\*\*'"),
    ("***R***", "bold italic"),
    ("*a **b** c*", "bold italic"),
])
def test_bold_markup_refused(text, msg):
    with pytest.raises(ValueError, match=msg):
        richtext.parse(text)


# ---------------------------------------------------------------- species side by side

M1 = """preset: acs1996
species:
  a: {smiles: "c1ccccc1O"}
  b: {smiles: "CCCC"}
  c: {smiles: "C"}
numbers: {a: 1}
captions: {a: ["(*R*)", "two"], b: "plain", c: "a caption much wider than methane"}
"""


def test_m1_number_then_caption(tmp_path):
    fig = build_figure(_write(tmp_path, M1))
    tags = fig.m1.tags
    a, b, c = fig.placed
    ta = tags["a"]
    assert [ln.text for ln in ta.lines] == ["1", "(R)", "two"]
    bases = [ln.baseline for ln in ta.lines]
    for upper, lower, (y0, y1) in zip(ta.lines, ta.lines[1:], zip(bases, bases[1:])):
        assert y1 - y0 == pytest.approx(richtext.line_pitch(upper, lower, SIZE, PRESET))
    for ln in ta.lines:  # each line ink-centered under its species
        assert _center(ln.ink()) == pytest.approx(_center(a.group.ink_bbox()), abs=1e-6)
    # a caption with no number takes the number's baseline
    assert tags["b"].number is None and tags["b"].caption[0].baseline == pytest.approx(ta.number.baseline)
    low = max(p.group.ink_bbox()[3] for p in fig.placed)
    top = min(t.lines[0].ink()[1] for t in tags.values())  # the tallest first line sets the baseline
    assert top - low == pytest.approx(PRESET.scheme.number_gap)


def test_m1_wide_caption_widens_its_place(tmp_path):
    fig = build_figure(_write(tmp_path, M1))
    b, c = fig.placed[1:]
    cap = fig.m1.tags["c"].ink()
    assert cap[2] - cap[0] > c.group.bbox()[2] - c.group.bbox()[0]
    assert cap[0] - max(b.group.bbox()[2], fig.m1.tags["b"].ink()[2]) > 10.0  # clear of its neighbour


def test_m1_groups_and_cdxml(tmp_path):
    path = _write(tmp_path, M1)
    def ids(g):
        return {g.id} | {i for c in getattr(g, "children", []) for i in ids(c)} if hasattr(g, "children") else set()

    ids = ids(build_figure(path).root)
    assert {"numbers", "number-a", "captions", "caption-a", "caption-b", "caption-c"} <= ids
    root = etree.fromstring(spec_cdxml(path, warn=lambda m: None).encode())
    texts = {"".join(x.text for x in t.iter("s")): t for t in root.iter("t") if t.getparent().tag == "page"}
    assert texts["1"].find("s").get("face") == "1"  # bold, a Left <t> as 1.0 wrote numbers
    two = texts["(R)\ntwo"]  # several lines: one centered <t>
    assert two.get("Justification") == "Center" and two.get("LineStarts")
    assert texts["plain"].get("Justification") is None  # one line: Left, as a number


# ---------------------------------------------------------------- schemes and cycles

SCHEME = """preset: acs1996
species:
  a: {smiles: "CCO"}
  b: {smiles: "CC=O"}
  w: {smiles: "O"}
steps:
  - {from: a, to: [b, w], omit: [w], above: "PCC"}
numbers: {a: 1, b: 2}
captions: {b: "92% (from **1**)"}
"""


def test_scheme_caption_under_number(tmp_path):
    fig = build_figure(_write(tmp_path, SCHEME))
    tag = fig.scheme.numbers["b"]
    assert tag.number.text == "2" and tag.caption[0].text == "92% (from 1)"
    assert tag.caption[0].parts[-2] == richtext.Run("1", "bold")
    assert tag.caption[0].baseline > tag.number.baseline
    assert not fig.problems()


def test_caption_on_an_omitted_product_refused(tmp_path):
    with pytest.raises(ValidationError, match="w has a caption, but an omitted product is not drawn"):
        load_spec(_write(tmp_path, SCHEME.replace("captions: {b:", "captions: {w:")))


CYCLE = """preset: acs1996
species:
  cat: {smiles: "[Pd]"}
  int: {smiles: "Br[Pd]C"}
  sub: {smiles: "CBr"}
  prod: {smiles: "CC"}
cycle:
  steps:
    - {from: cat, to: int, label: addition, in: {species: sub}}
    - {from: int, to: cat, label: elimination, out: {species: prod}}
numbers: {cat: I, prod: 3}
captions: {int: "(*cis*)", prod: ["product", "from **I**"]}
"""


def test_cycle_tail_species_number_and_caption(tmp_path):
    """A tail species' number and caption are drawn under it (numbers on a tail species were dropped before)."""
    fig = build_figure(_write(tmp_path, CYCLE))
    tags = fig.cycles.numbers
    assert set(tags) == {"cat", "int", "prod"}
    prod = fig.species["prod"].group.ink_bbox()
    t = tags["prod"]
    assert [ln.text for ln in t.lines] == ["3", "product", "from I"]
    assert t.ink()[1] > prod[3] and _center(t.ink()) == pytest.approx(_center(prod), abs=1e-6)
    assert not fig.problems()
