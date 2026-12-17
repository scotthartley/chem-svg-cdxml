"""Disk cache of slow figure layouts, shared by the pytest-xdist workers (conftest.py installs it).

Each worker is its own process, so tests/layouts.py's lru_cache still built a slow layout
(m6_photoredox_cycles, m4_perkin: ~10 s each) once in every worker that asked for it: about
half the suite's CPU time. This wraps each figure.KINDS[kind].build (and the build functions
tests import by name, install()): a build of a spec in the
repo that takes over MIN_SECONDS is pickled to build/test_cache/<fingerprint>/ (other
fingerprints' folders are removed), and the next call in any
worker loads it (a few ms). A file lock per entry makes the other workers wait for the first
build instead of repeating it.

The key covers everything a layout can depend on: the spec (as loaded), its folder and name,
the contents of src/, presets/, templates/, fonts/, examples/ and the non-Python files under
tests/, uv.lock, the Python version, and the module paths tests patch (preset and header
folders, system fonts). Specs outside the repo (tmp_path) are never cached. Loading gives a
fresh object each time, as a build does. CHEM_TEST_NO_CACHE=1 turns the cache off.
"""

from __future__ import annotations

import dataclasses
import fcntl
import functools
import inspect
import hashlib
import os
import pickle
import shutil
import sys
import time
from functools import lru_cache
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
CACHE = REPO / "build" / "test_cache"
MIN_SECONDS = 0.5  # faster builds aren't worth a file
_TREES = ("src", "presets", "templates", "fonts", "examples", "tests")
_CACHED_DIRS = (REPO / "examples", REPO / "tests")


def _inputs():
    for top in _TREES:
        for p in sorted((REPO / top).rglob("*")):
            if not p.is_file() or "__pycache__" in p.parts or (top == "tests" and p.suffix == ".py"):
                continue
            if top == "tests" and p.is_relative_to(REPO / "tests" / "gallery"):
                continue  # approved renders, not inputs
            yield p
    yield REPO / "uv.lock"


@lru_cache(maxsize=1)
def fingerprint() -> str:
    """Hash of the inputs on disk, taken once per worker."""
    h = hashlib.sha256(sys.version.encode())
    for p in _inputs():
        h.update(str(p.relative_to(REPO)).encode() + b"\0" + p.read_bytes() + b"\0")
    return h.hexdigest()


def _patched() -> str:
    """The module paths tests swap with monkeypatch, read at call time."""
    from chem_svg_cdxml import cdxml_writer, fontmetrics
    from chem_svg_cdxml import preset as preset_mod
    return repr((preset_mod.PRESET_DIR, cdxml_writer.HEADER_DIR, fontmetrics.SYSTEM_HELVETICA,
                 fontmetrics.SYSTEM_ARIAL))


def _cacheable(base_dir: Path) -> bool:
    b = Path(base_dir).resolve()
    return any(b.is_relative_to(d) for d in _CACHED_DIRS)


def cached(kind: str, build):
    """build(spec, base_dir, name), through the disk cache."""

    @functools.wraps(build)
    def wrapper(spec, base_dir, *rest):
        if rest:
            (name,) = rest
        else:  # the build's own default (build_scheme's "scheme")
            name = inspect.signature(build).parameters["name"].default
        if not _cacheable(base_dir):
            return build(spec, base_dir, name)
        key = hashlib.sha256("\0".join([_patched(), kind, str(Path(base_dir).resolve()), name,
                                        spec.model_dump_json()]).encode()).hexdigest()
        folder = CACHE / fingerprint()[:16]
        folder.mkdir(parents=True, exist_ok=True)
        entry, skip = folder / f"{key}.pickle", folder / f"{key}.fast"
        if skip.exists():
            return build(spec, base_dir, name)
        with open(folder / f"{key}.lock", "w") as lock:
            fcntl.flock(lock, fcntl.LOCK_EX)  # another worker building it: wait, then load its file
            if entry.exists():
                return pickle.loads(entry.read_bytes())
            if skip.exists():
                return build(spec, base_dir, name)
            t = time.perf_counter()
            lay = build(spec, base_dir, name)
            if time.perf_counter() - t < MIN_SECONDS:
                skip.touch()
            else:
                tmp = entry.with_suffix(f".{os.getpid()}.tmp")
                tmp.write_bytes(pickle.dumps(lay, protocol=pickle.HIGHEST_PROTOCOL))
                os.replace(tmp, entry)
            return lay

    return wrapper


def install() -> None:
    """Route every figure.KINDS build, and layout.build_scheme and cycles.build_cycles as test
    modules import them, through the cache (unless CHEM_TEST_NO_CACHE is set). conftest.py runs
    this before any test module imports those names."""
    if os.environ.get("CHEM_TEST_NO_CACHE"):
        return
    from chem_svg_cdxml import cycles, figure, layout
    if CACHE.exists():  # entries of earlier sources
        for old in CACHE.iterdir():
            if old.name != fingerprint()[:16]:
                shutil.rmtree(old, ignore_errors=True)
    for kind, k in figure.KINDS.items():
        figure.KINDS[kind] = dataclasses.replace(k, build=cached(kind, k.build))
    layout.build_scheme = cached("scheme", layout.build_scheme)
    cycles.build_cycles = cached("cycles", cycles.build_cycles)
