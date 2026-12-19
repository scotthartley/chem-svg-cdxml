"""Render the README's example images into docs/images/ (PNG on white, so they read in GitHub's
dark mode too).

Usage: uv run python scripts/readme_images.py
"""

from __future__ import annotations

import sys
from pathlib import Path

from chem_svg_cdxml.figure import render_spec
from chem_svg_cdxml.preview import rasterize
from chem_svg_cdxml.svg_writer import to_svg

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "docs" / "images"
SPECS = {
    "photoredox_cycles": "examples/m6/m6_photoredox_cycles_x1.0.yaml",
    "radical_chain": "examples/m3/m3_radical_chain_x1.0.yaml",
    "stereo": "docs/images/stereo.yaml",
    "metals": "docs/images/metals.yaml",
    "heck_cycle": "examples/m6/m6_heck_precat_cycle_x1.0.yaml",
    "raft": "examples/m7/m7_raft_main_x1.0.yaml",
}


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    for name, spec in SPECS.items():
        svg, _ = to_svg(render_spec(ROOT / spec))
        path = OUT / f"{name}.png"
        path.write_bytes(rasterize(svg, 3.0, background="white"))
        print(path.relative_to(ROOT))
    return 0


if __name__ == "__main__":
    sys.exit(main())
