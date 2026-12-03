"""cdxml_gate.py's --diff: a layout that moved as a whole since the re-save is compared after the translation."""

from __future__ import annotations

import copy

from lxml import etree

import cdxml_gate

DOC = """<CDXML BoundingBox="2.00 2.00 50.00 30.00"><page>
<fragment id="1" BoundingBox="2.00 2.00 40.00 30.00">
<n id="2" p="10.00 10.00"/><n id="3" p="22.47 17.20"/><n id="4" p="34.94 10.00"/><n id="5" p="22.47 31.60"/>
</fragment>
<curve id="6" CurvePoints="10.00 10.00 12.00 5.00 20.00 5.00 22.47 17.20"/>
<arrow id="7" Head3D="40.00 20.00 0" Tail3D="20.00 20.00 0"/>
</page></CDXML>"""


def _shifted(dx, dy):
    root = etree.fromstring(DOC)
    cdxml_gate.shift_root(root, (dx, dy))
    return root


def test_canvas_shift_found_and_undone():
    ours, theirs = etree.fromstring(DOC), _shifted(0.3, 7.96)  # a mechanism's canvas: ~8 pt
    shift = cdxml_gate.canvas_shift(ours, theirs)
    assert abs(shift[0] - 0.3) < 1e-6 and abs(shift[1] - 7.96) < 1e-6
    cdxml_gate.shift_root(ours, shift)
    assert etree.tostring(ours) == etree.tostring(theirs)
    n = ours.find(".//n")
    assert n.get("p") == "10.30 17.96"  # two decimals, as the writer's, so string comparisons hold
    assert ours.find(".//arrow").get("Head3D") == "40.30 27.96 0"


def test_no_shift_when_unmoved_or_rearranged():
    ours = etree.fromstring(DOC)
    assert cdxml_gate.canvas_shift(ours, copy.deepcopy(ours)) == (0.0, 0.0)
    theirs = copy.deepcopy(ours)
    for n, p in zip(theirs.iter("n"), ["10.00 10.00", "22.47 17.20", "50.00 10.00", "22.47 50.00"]):
        n.set("p", p)  # half the nodes moved by different amounts: not a canvas change
    assert cdxml_gate.canvas_shift(ours, theirs) == (0.0, 0.0)
    empty = etree.fromstring("<CDXML><page/></CDXML>")  # arrows only (arrows_retro_x1.0)
    assert cdxml_gate.canvas_shift(empty, empty) == (0.0, 0.0)
