"""No module of the package reaches into another's private names (`_name`): a name used across
modules is public, so a change to it shows up as an API change (pre-1.1 refactor, stage 2)."""

from __future__ import annotations

import ast
from pathlib import Path

SRC = Path(__file__).resolve().parents[1] / "src" / "chem_svg_cdxml"


def _private(name: str) -> bool:
    return name.startswith("_") and not name.startswith("__")


def violations(path: Path) -> list[str]:
    tree = ast.parse(path.read_text())
    out, modules = [], set()  # names bound to sibling modules (from . import chem)
    for node in ast.walk(tree):
        if isinstance(node, ast.ImportFrom) and node.level >= 1:
            for a in node.names:
                if node.module is None:
                    modules.add(a.asname or a.name)
                elif _private(a.name):
                    out.append(f"{path.name}:{node.lineno}: from .{node.module} import {a.name}")
    for node in ast.walk(tree):
        if (isinstance(node, ast.Attribute) and isinstance(node.value, ast.Name) and node.value.id in modules
                and _private(node.attr)):
            out.append(f"{path.name}:{node.lineno}: {node.value.id}.{node.attr}")
    return out


def test_no_private_names_across_modules():
    found = [v for p in sorted(SRC.glob("*.py")) for v in violations(p)]
    assert found == []
