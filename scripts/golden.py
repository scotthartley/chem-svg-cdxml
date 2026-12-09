"""Golden baseline for refactors: every output byte for byte, before and after a change.

The regression gallery allows a little pixel drift; a refactor that should change nothing needs
an exact check. This script writes, to build/golden/<LABEL>/:

- spec/<path>.svg and .cdxml: every spec under examples/, tests/specs/ and tests/broken/ (as
  render.py would write them: figure.build_figure, svg_writer.to_svg, Figure.cdxml), with the
  CDXML warnings in .warn; a spec that doesn't build gets .error instead;
- validate/<path>.txt: scripts/validate.py --suggest's output for each of those specs;
- ref/<name>.svg: our drawing of every ChemDraw reference (compare.render_reference), when
  reference_renders/ exists;
- gate/...: every phase of scripts/cdxml_gate.py's gate files.

--compare LABEL writes the current outputs to a temporary folder and lists the files that differ
from build/golden/<LABEL>/ (or are missing on either side). Exit 1 if any differ.

build/golden/ is disposable: check out the baseline commit and --write it again.

Usage: uv run python scripts/golden.py --write LABEL | --compare LABEL [-j N]
"""

from __future__ import annotations

import argparse
import contextlib
import io
import os
import shutil
import sys
import tempfile
import traceback
import multiprocessing
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import measure_refs as mr  # noqa: E402

GOLDEN = mr.REPO / "build" / "golden"
SPEC_DIRS = ["examples", "tests/specs", "tests/broken"]
GATE_PHASES = ["1", "2", "3", "4a", "4b", "4c", "5", "6", "7", "8", "9", "10", "11", "12", "13"]


def spec_paths() -> list[Path]:
    out = []
    for d in SPEC_DIRS:
        out += sorted(p for p in (mr.REPO / d).rglob("*.yaml") if p.name != "prompts.yaml")
    return out


def _err() -> bytes:
    """The exception, without the traceback's file paths and line numbers (they move in a refactor)."""
    etype, value, _ = sys.exc_info()
    return f"{etype.__name__}: {value}\n".encode()


def job_spec(path: str) -> dict[str, bytes]:
    from chem_svg_cdxml.figure import build_figure
    from chem_svg_cdxml.svg_writer import svg_offset, to_svg
    rel = Path(path).relative_to(mr.REPO)
    out: dict[str, bytes] = {}
    try:
        f = build_figure(Path(path))
        out[f"spec/{rel}.svg"] = to_svg(f.root)[0].encode()
        warnings: list[str] = []
        out[f"spec/{rel}.cdxml"] = f.cdxml(svg_offset(f.root), warnings.append).encode()
        if warnings:
            out[f"spec/{rel}.warn"] = "\n".join(warnings).encode()
    except Exception:  # noqa: BLE001 - recorded as an output
        out[f"spec/{rel}.error"] = _err()
    return out


def job_validate(path: str) -> dict[str, bytes]:
    import validate
    rel = Path(path).relative_to(mr.REPO)
    buf = io.StringIO()
    try:
        with contextlib.redirect_stdout(buf):
            code = validate.main(["--suggest", str(rel)])
        text = buf.getvalue() + f"exit {code}\n"
    except Exception:  # noqa: BLE001
        text = buf.getvalue() + _err().decode()
    return {f"validate/{rel}.txt": text.encode()}


def job_ref(name: str) -> dict[str, bytes]:
    from compare import render_reference
    try:
        return {f"ref/{name}.svg": render_reference(name).svg.encode()}
    except Exception:  # noqa: BLE001
        return {f"ref/{name}.error": _err()}


def job_gate(phase: str) -> dict[str, bytes]:
    import cdxml_gate as cg
    with tempfile.TemporaryDirectory() as tmp:
        cg.OUT = Path(tmp)
        try:
            with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
                paths = cg.write(phase)
        except Exception:  # noqa: BLE001
            return {f"gate/phase{phase}.error": _err()}
        return {f"gate/{p.relative_to(tmp)}": p.read_bytes() for p in paths}


def run(job: tuple[str, str]) -> dict[str, bytes]:
    kind, arg = job
    os.chdir(mr.REPO)
    with contextlib.redirect_stderr(io.StringIO()):
        try:
            return {"spec": job_spec, "validate": job_validate, "ref": job_ref, "gate": job_gate}[kind](arg)
        except Exception:  # noqa: BLE001
            return {f"crash/{kind}/{Path(arg).name}.txt": traceback.format_exc().encode()}


def jobs() -> list[tuple[str, str]]:
    out = []
    for p in spec_paths():
        out += [("spec", str(p)), ("validate", str(p))]
    if mr.REF_DIR.exists():
        out += [("ref", p.stem) for p in sorted(mr.REF_DIR.glob("*.svg"))]
    out += [("gate", ph) for ph in GATE_PHASES]
    return out


def write(dest: Path, workers: int) -> None:
    if dest.exists():
        shutil.rmtree(dest)
    # multiprocessing.Pool, not ProcessPoolExecutor: the sandbox refuses the latter's sysconf check
    with multiprocessing.Pool(workers) as pool:
        for files in pool.imap_unordered(run, jobs()):
            for rel, data in files.items():
                p = dest / rel
                p.parent.mkdir(parents=True, exist_ok=True)
                p.write_bytes(data)


def files(root: Path) -> dict[str, Path]:
    return {str(p.relative_to(root)): p for p in root.rglob("*") if p.is_file()}


def compare(label: str, workers: int) -> int:
    base = GOLDEN / label
    if not base.exists():
        print(f"no baseline {base.relative_to(mr.REPO)}: --write {label} on the baseline commit")
        return 2
    with tempfile.TemporaryDirectory() as tmp:
        new = Path(tmp) / "new"
        write(new, workers)
        a, b = files(base), files(new)
        bad = sorted(k for k in a.keys() & b.keys() if a[k].read_bytes() != b[k].read_bytes())
        only_a, only_b = sorted(a.keys() - b.keys()), sorted(b.keys() - a.keys())
        for k in bad:
            print(f"DIFFERS  {k}")
        for k in only_a:
            print(f"MISSING  {k}")
        for k in only_b:
            print(f"NEW      {k}")
        if bad or only_a or only_b:
            keep = GOLDEN / f"{label}.new"
            if keep.exists():
                shutil.rmtree(keep)
            shutil.copytree(new, keep)
            print(f"{len(bad) + len(only_a) + len(only_b)} of {len(a)} files differ; "
                  f"the new outputs are in {keep.relative_to(mr.REPO)}")
            return 1
    print(f"identical: {len(a)} files")
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--write", metavar="LABEL")
    g.add_argument("--compare", metavar="LABEL")
    ap.add_argument("-j", type=int, default=os.cpu_count())
    args = ap.parse_args(argv)
    if args.write:
        dest = GOLDEN / args.write
        write(dest, args.j)
        print(f"wrote {len(files(dest))} files to {dest.relative_to(mr.REPO)}")
        return 0
    return compare(args.compare, args.j)


if __name__ == "__main__":
    sys.exit(main())
