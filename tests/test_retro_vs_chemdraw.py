"""Retrosynthetic and no-reaction arrows vs ChemDraw (style-spec.md §3.8), within 0.1 pt.

arrows_retro_x1.0 is redrawn on ChemDraw's page (compare.render_reference): our arrows on
ChemDraw's Tail3D / Head3D (compare.ref_arrow, the head variant from each arrow's HeadSize), and
both drawings are measured by the same code (measure_refs.retro_summary): the retrosynthetic
arrows' shafts, chevron strokes, tip and arm ends; the no-reaction arrows' shaft, head and every
bar of the cross or hash (center-line ends, width, angle). The reference has no text.
"""

from functools import lru_cache

import pytest
from compare import render_reference

import measure_refs as mr

pytestmark = pytest.mark.skipif(not mr.REF_DIR.exists(),
                                reason="ChemDraw references (reference_renders/) are local only")

TOL = 0.1


@lru_cache(maxsize=None)
def pairs():
    r = render_reference("arrows_retro_x1.0")
    theirs, ours = mr.retro_summary(r.ref)["arrows"], mr.retro_summary(r.ours)["arrows"]
    assert len(theirs) == len(ours) == 12
    return list(zip(theirs, ours))


def _close(a, b, what):
    assert a == pytest.approx(b, abs=TOL), what


def test_retro_shafts_and_chevron():
    n = 0
    for c, o in pairs():
        if c["kind"] != "retro":
            continue
        assert o["kind"] == "retro" and "error" not in o and "error" not in c
        for key in ("spacing", "center_v", "chevron_width"):
            _close(o[key], c[key], key)
        for sc, so in zip(c["shafts"], o["shafts"]):
            for key in ("v", "width", "butt_u", "end_from_tip"):
                _close(so[key], sc[key], ("shaft", key))
        for key in ("u_from_head", "v"):
            _close(o["tip"][key], c["tip"][key], ("tip", key))
        for ac, ao in zip(c["arms"], o["arms"]):
            assert ao["side"] == ac["side"]
            for key in ("back", "out"):
                _close(ao[key], ac[key], ("arm", key))
        assert max(o["shaft_end_off_arm_line"]) < TOL
        n += 1
    assert n == 4  # HeadSize 600 and 1200, two lengths each


def test_no_reaction_marks_heads_and_shafts():
    n = 0
    for c, o in pairs():
        if not c["kind"].startswith("no_reaction"):
            continue
        assert o["kind"] == c["kind"] and "error" not in o and "error" not in c
        for key in ("length", "inset_from_tip", "half_width_left", "half_width_right"):
            _close(o["head"][key], c["head"][key], ("head", key))
        for key in ("width", "u_start", "u_end_from_tip"):
            _close(o["shaft"][key], c["shaft"][key], ("shaft", key))
        _close(o["mark_reach_v"], c["mark_reach_v"], "mark reach")
        for k in range(2):
            _close(o["center"][k], c["center"][k], "mark center")
        for bc, bo in zip(c["bars"], o["bars"]):
            _close(bo["width"], bc["width"], "bar width")
            assert bo["angle_deg"] == pytest.approx(bc["angle_deg"], abs=0.5)
            for end in ("from", "to"):
                for k in range(2):
                    _close(bo[end][k], bc[end][k], ("bar", end))
        n += 1
    assert n == 8  # cross and hash, HeadSize 1000 and 1500, two lengths each
