"""Highlight colours (spec `highlight:` and a curved arrow's `color:`; style-spec.md §18).

A colour is a palette name or a hex `#RRGGBB`. The palette is Okabe and Ito's eight colours,
which stay distinct under the common colour-vision deficiencies (user decision 2026-12-02);
names as in their paper, in snake case. Colour doesn't vary by style, so no preset holds these.
Black is the drawing's own ink: a highlight in black draws as if it had none (it undoes a
spec-wide highlight on one species).
"""

from __future__ import annotations

import re

PALETTE = {
    "black": "#000000",
    "orange": "#E69F00",
    "sky_blue": "#56B4E9",
    "bluish_green": "#009E73",
    "yellow": "#F0E442",
    "blue": "#0072B2",
    "vermillion": "#D55E00",
    "reddish_purple": "#CC79A7",
}
DEFAULT = "vermillion"  # a highlight without a color
BLACK = PALETTE["black"]

# common names that aren't in the palette: the error suggests the palette's nearest
HINTS = {"red": "vermillion", "green": "bluish_green", "purple": "reddish_purple", "pink": "reddish_purple",
         "magenta": "reddish_purple", "cyan": "sky_blue", "light_blue": "sky_blue", "lightblue": "sky_blue",
         "vermilion": "vermillion", "skyblue": "sky_blue"}
HEX = re.compile(r"^#[0-9A-Fa-f]{6}$")


def parse(value) -> str:
    """The colour `value` names, as an upper-case "#RRGGBB"; ValueError for anything else."""
    v = str(value).strip()
    key = v.lower().replace(" ", "_").replace("-", "_")
    if key in PALETTE:
        return PALETTE[key]
    if HEX.match(v):
        return v.upper()
    hint = f" (did you mean {HINTS[key]}?)" if key in HINTS else ""
    raise ValueError(f"unknown colour {value!r}{hint}: give a palette name ({', '.join(PALETTE)}) "
                     "or a hex colour '#RRGGBB' (quoted in YAML)")


def ink(hex_color: str | None) -> str | None:
    """A parsed colour as the drawing stores it: None for black (the default ink)."""
    return None if hex_color is None or hex_color == BLACK else hex_color


def rgb(hex_color: str) -> tuple[float, float, float]:
    """#RRGGBB as three 0-1 floats (a CDXML <color r g b>)."""
    return tuple(int(hex_color[k:k + 2], 16) / 255 for k in (1, 3, 5))
