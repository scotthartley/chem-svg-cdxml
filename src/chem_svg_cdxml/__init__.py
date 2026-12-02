"""Chemical structure, scheme, and mechanism rendering to SVG and CDXML (see README.md and docs/design.md).

The public API for 1.x is `__all__` (references/extending.md, "Scripts"): these names are removed or
changed incompatibly only in 2.0. Everything else in the package is internal.

The names are imported lazily (module `__getattr__`): every `import chem_svg_cdxml.<module>` runs this
file first, and importing `figure` eagerly would pull RDKit and the whole layout into light imports
such as `fontmetrics` or `preview` (about 0.18 s instead of 0.02 s).
"""

from __future__ import annotations

from importlib import import_module
from typing import TYPE_CHECKING

__all__ = ["Figure", "build_figure", "load_spec", "rasterize", "to_svg"]

_HOME = {
    "Figure": "figure",
    "build_figure": "figure",
    "load_spec": "spec",
    "rasterize": "preview",
    "to_svg": "svg_writer",
}

if TYPE_CHECKING:
    from .figure import Figure, build_figure
    from .preview import rasterize
    from .spec import load_spec
    from .svg_writer import to_svg


def __getattr__(name: str):
    if name in _HOME:
        value = getattr(import_module(f".{_HOME[name]}", __name__), name)
        globals()[name] = value
        return value
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


def __dir__() -> list[str]:
    return sorted(set(globals()) | set(__all__))
