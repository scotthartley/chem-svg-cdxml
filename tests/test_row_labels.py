"""Row labels in schemes (C19, release-1.1.md stage 8): a `label` on the first step or a `new_row` step names
its row ("Initiation", "Propagation"). The labels (regular, caption size, richtext; a list stacks lines) share a
left margin: left-aligned, the widest ending arrow_gap before the rows' leftmost ink; each block's ink center
on its row's axis where a '+' has its. A row the scheme wraps onto has none; the margin counts in layout.width."""

import pytest
from lxml import etree
from pydantic import ValidationError

from chem_svg_cdxml import richtext
from chem_svg_cdxml.figure import build_figure, spec_cdxml
from chem_svg_cdxml.spec import load_spec

CHAIN = "examples/m3/m3_radical_chain_x1.0.yaml"

SEQ = """preset: acs1996
species:
  a: {smiles: "CCO"}
  b: {smiles: "CC=O"}
  c: {smiles: "CC(=O)O"}
  d: {smiles: "CCCO"}
  e: {smiles: "CCC=O"}
steps:
  - {from: a, to: b, above: PCC, label: LABEL}
  - {to: c, above: "KMnO4"}
  - {new_row: true, from: d, to: e, above: PCC}
"""


def _write(tmp_path, text):
    path = tmp_path / "spec.yaml"
    path.write_text(text)
    return path


def _axis_y(lay, step):
    st = next(s for s in lay.steps if s.n == step)
    return st.tail[1]


def test_labels_share_a_margin_and_sit_on_their_axes():
    fig = build_figure(CHAIN)
    lay = fig.scheme
    assert sorted(lay.row_labels) == [0, 1, 3]  # the second propagation row has none
    boxes = {r: richtext.lines_box(ls) for r, ls in lay.row_labels.items()}
    assert len({round(b[0], 6) for b in boxes.values()}) == 1  # left-aligned
    rows_left = min(min(p.group.ink_bbox()[0] for p in lay.species.values()),
                    min(st.group.ink_bbox()[0] for st in lay.steps))
    widest = max(b[2] for b in boxes.values())
    assert rows_left - widest == pytest.approx(lay.preset.scheme.arrow_gap, abs=1e-6)
    for r, step in ((0, 1), (1, 2), (3, 4)):
        b = boxes[r]
        assert (b[1] + b[3]) / 2 == pytest.approx(_axis_y(lay, step) - lay.preset.scheme.center_above_axis, abs=1e-6)
    assert [ln.text for ln in lay.row_labels[0]] == ["Initiation"]
    assert not fig.problems()


def test_wrapped_row_has_no_label_and_the_margin_counts_in_the_width(tmp_path):
    label = ', label: ["Route A", "(**1** to **3**)"]'
    text = SEQ.replace(", label: LABEL", label)
    plain = SEQ.replace(", label: LABEL", "")
    full = build_figure(_write(tmp_path, plain)).scheme
    row1 = full.rows[0].group.ink_bbox()
    labelled = build_figure(_write(tmp_path, text)).scheme
    margin = row1[0] - richtext.lines_box(labelled.row_labels[0])[0]
    width = f"layout: {{width: {row1[2] - row1[0] + margin / 2:.1f}}}\n"  # fits the row, not the row and the margin
    assert len(build_figure(_write(tmp_path, plain + width)).scheme.rows) == 2
    narrow = build_figure(_write(tmp_path, text + width)).scheme
    assert len(narrow.rows) == 3 and sorted(narrow.row_labels) == [0]  # a wrapped row 2 has no label
    assert [ln.text for ln in narrow.row_labels[0]] == ["Route A", "(1 to 3)"]
    assert narrow.row_labels[0][1].parts[1] == richtext.Run("1", "bold")


def test_groups_and_cdxml(tmp_path):
    path = _write(tmp_path, SEQ.replace("LABEL", "Route A"))
    fig = build_figure(path)

    def ids(g):
        return {g.id} | {i for c in getattr(g, "children", []) for i in ids(c)} if hasattr(g, "children") else set()

    assert "row-label-1" in ids(fig.root) and "row-label-2" not in ids(fig.root)
    root = etree.fromstring(spec_cdxml(path, warn=lambda m: None).encode())
    texts = ["".join(s.text for s in t.iter("s")) for t in root.iter("t") if t.getparent().tag == "page"]
    assert "Route A" in texts


@pytest.mark.parametrize("change, msg", [
    (("{to: c, above: \"KMnO4\"}", "{to: c, above: \"KMnO4\", label: X}"), "step 2: label .* goes on the step that starts a row"),
    (("label: LABEL", "label: []"), "label: give at least one line"),
    (("label: LABEL", "label: [x, \" \"]"), "label: line 2 is empty"),
])
def test_label_refused(tmp_path, change, msg):
    with pytest.raises(ValidationError, match=msg):
        load_spec(_write(tmp_path, SEQ.replace(*change)))


def test_label_on_a_resonance_step_refused(tmp_path):
    text = """preset: acs1996
species:
  a: {smiles: "[O-:1][N+:2](=[O:3])C"}
  b: {smiles: "[O:1]=[N+:2]([O-:3])C"}
steps:
  - {resonance: [a, b], label: Nitro}
"""
    with pytest.raises(ValidationError, match="not on a resonance step"):
        load_spec(_write(tmp_path, text))


def test_multi_line_caption_pins_its_line_height(tmp_path):
    """ChemDraw's LineHeight "auto" depends on the glyphs (gate phase 23: 10.46 for "Route A" / "(1 to 3)"), so a
    multi-line <t> carries our drawn pitch; a one-line <t> stays "auto"."""
    path = _write(tmp_path, SEQ.replace("LABEL", '["Route A", "(1 to 3)"]'))
    lay = build_figure(path).scheme
    a, b = lay.row_labels[0]
    root = etree.fromstring(spec_cdxml(path, warn=lambda m: None).encode())
    heights = {"".join(s.text for s in t.iter("s")): t.get("LineHeight") for t in root.iter("t") if t.getparent().tag == "page"}
    assert heights["Route A\n(1 to 3)"] == f"{round(b.baseline - a.baseline, 2):g}" == "10.05"
    assert heights["PCC"] == "auto"
