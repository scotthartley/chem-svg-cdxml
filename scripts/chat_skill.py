"""Build the skill as a zip for claude.ai chat (Settings > Capabilities > Skills, code execution on).

The chat sandbox has no uv and a read-only skill folder, so the zip carries a chat SKILL.md
(made from SKILL.md by the edits below: pip setup, PYTHONPATH commands, a /tmp work folder,
delivery to /mnt/user-data/outputs, problems reported in the reply), requirements.txt (the
runtime dependencies from pyproject.toml), and only what a use session needs: src/, validate.py,
render.py, presets/, fonts/, the use-time references and the example specs. A package-metadata
stub in src/ gives cdxml_writer the version it writes into CDXML (CreationProgram).

The zip is reproducible: tracked files only, sorted, fixed timestamps. If SKILL.md changes so
that an edit no longer applies, the build stops and names it; update CHAT_EDITS.

--check unpacks the zip into a read-only folder and renders every example spec from it with
this Python, outside the repo (PYTHONPATH only), and compares each SVG with the repo's own.

Usage: uv run python scripts/chat_skill.py [--out DIR] [--check]
"""

from __future__ import annotations

import argparse
import contextlib
import io
import os
import re
import shutil
import stat
import subprocess
import sys
import tempfile
import tomllib
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
NAME = "chem-svg-cdxml"
DEFAULT_OUT = ROOT / "build" / "chat_skill"

KEEP_PREFIXES = ("src/chem_svg_cdxml/", "presets/", "fonts/", "examples/")
KEEP_FILES = {"LICENSE", "scripts/validate.py", "scripts/render.py",
              "references/scheme-schema.md", "references/feature-matrix.md", "references/workflow.md"}
SKIP_PREFIXES = ("presets/probe/",)
SKIP_FILES = {"examples/benchmarks/prompts.yaml"}   # benchmark prompts, not a spec
DEV_ONLY_DEPENDENCIES = {"pypdfium2"}               # scripts/chemdraw_refs only

SETUP = """`<skill>` is this skill's folder (the one holding this SKILL.md, e.g. `/mnt/skills/user/chem-svg-cdxml`).
It may be read-only: write specs and renders in a work folder (`/tmp/chem/`), never inside `<skill>`.

**Setup, once per conversation** (Python 3.12+; check with `python3 --version`):
```bash
pip install -q -r <skill>/requirements.txt   # add --break-system-packages if pip refuses
```
Run every command as `PYTHONPATH=<skill>/src python3 <skill>/scripts/<script> ...`.
If setup fails (no network for pip, Python too old), stop and tell the user what failed; do not
draw the structure another way. Worked example specs: `<skill>/examples/`."""

# (file, old, new): each old must occur exactly once in the repo's file.
CHAT_EDITS = [
    ("SKILL.md",
     "`<repo>` is this skill's directory: the target of the project's `.claude/skills/chem-svg-cdxml` symlink.\n"
     "Run every command as `uv run --project <repo> python <repo>/scripts/<script> ...`.\n"
     "If the Read tool refuses `<repo>` files (outside the working directory, symlink or not), read them with `cat` / `sed`.",
     SETUP),
    ("SKILL.md",
     "4. **Inspect** the PNG (and crops):",
     "4. **Inspect** the PNG (and crops) by viewing the image file itself, not only the script output:"),
    ("SKILL.md",
     "6. **Deliver** `.svg`",
     "6. **Deliver**: copy the files to the outputs folder (`/mnt/user-data/outputs/` when it exists) and\n"
     "   show the PNG in the reply. Files: `.svg`"),
    ("SKILL.md",
     "- Never edit `src/`, `scripts/`, `presets/`, or `references/` from a use session.\n"
     "  A project's own style, shared groups, molfiles and scripts go in the project: `references/extending.md`.\n",
     "- Never edit `<skill>` files; everything a drawing needs goes in the spec.\n"),
    ("SKILL.md",
     "- Problems and workarounds go to `<repo>/issues/inbox.md` (create it if missing), appended, with:\n",
     "- At the end of the reply, list problems and workarounds (for the skill's author) with:\n"),
    ("references/workflow.md",
     "Commands are `uv run --project <repo> python\n<repo>/scripts/<script>`.",
     "Commands are `PYTHONPATH=<skill>/src python3\n<skill>/scripts/<script>`."),
]
NO_LEFTOVERS = ("<repo>", "uv run", "issues/inbox.md")


class BuildError(Exception):
    pass


def project() -> dict:
    return tomllib.loads((ROOT / "pyproject.toml").read_text())["project"]


def requirements() -> str:
    deps = [d for d in project()["dependencies"]
            if re.match(r"[A-Za-z0-9_.-]+", d).group(0).lower() not in DEV_ONLY_DEPENDENCIES]
    return "\n".join(deps) + "\n"


def tracked_files() -> list[str]:
    out = subprocess.run(["git", "-C", str(ROOT), "ls-files"], capture_output=True, text=True, check=True)
    return sorted(out.stdout.splitlines())


def included(path: str) -> bool:
    if path in KEEP_FILES:
        return True
    if path in SKIP_FILES or path.startswith(SKIP_PREFIXES) or not path.startswith(KEEP_PREFIXES):
        return False
    if path.startswith("examples/"):
        # specs that load ChemDraw reference molfiles (templates/, not shipped) are left out
        return path.endswith(".yaml") and "molfile:" not in (ROOT / path).read_text()
    return True


def chat_text(path: str, text: str) -> str:
    for file, old, new in CHAT_EDITS:
        if file != path:
            continue
        n = text.count(old)
        if n != 1:
            raise BuildError(f"{path}: chat edit expects 1 occurrence of {old[:70]!r}, found {n}; update CHAT_EDITS")
        text = text.replace(old, new)
    if path == "SKILL.md":
        left = [s for s in NO_LEFTOVERS if s in text]
        if left:
            raise BuildError(f"SKILL.md: {left} left after the chat edits; update CHAT_EDITS")
    return text


def _entry(z: zipfile.ZipFile, name: str, data: bytes) -> None:
    info = zipfile.ZipInfo(f"{NAME}/{name}", date_time=(2000, 1, 1, 0, 0, 0))
    info.compress_type = zipfile.ZIP_DEFLATED
    info.external_attr = (stat.S_IFREG | 0o644) << 16
    z.writestr(info, data)


def build(out_dir: Path) -> Path:
    version = project()["version"]
    edited = {file for file, _, _ in CHAT_EDITS}
    out_dir.mkdir(parents=True, exist_ok=True)
    zip_path = out_dir / f"{NAME}-{version}.zip"
    entries: dict[str, bytes] = {
        "SKILL.md": chat_text("SKILL.md", (ROOT / "SKILL.md").read_text()).encode(),
        "requirements.txt": requirements().encode(),
        f"src/chem_svg_cdxml-{version}.dist-info/METADATA":
            f"Metadata-Version: 2.1\nName: {NAME}\nVersion: {version}\n".encode(),
    }
    for path in tracked_files():
        if included(path):
            src = ROOT / path
            entries[path] = chat_text(path, src.read_text()).encode() if path in edited else src.read_bytes()
    tmp = zip_path.with_suffix(".zip.part")
    with zipfile.ZipFile(tmp, "w") as z:
        for name in sorted(entries):
            _entry(z, name, entries[name])
    tmp.replace(zip_path)
    return zip_path


def unpack_read_only(zip_path: Path, dest: Path) -> Path:
    with zipfile.ZipFile(zip_path) as z:
        z.extractall(dest)
    skill = dest / NAME
    for p in [skill, *skill.rglob("*")]:
        p.chmod(p.stat().st_mode & ~0o222)
    return skill


def run_from(skill: Path, script: str, args: list[str], cwd: Path) -> subprocess.CompletedProcess:
    """Run a script of the unpacked skill as chat does: this Python, PYTHONPATH=<skill>/src, cwd outside the repo."""
    env = {k: v for k, v in os.environ.items() if k not in ("PYTHONPATH", "VIRTUAL_ENV")}
    env["PYTHONPATH"] = str(skill / "src")
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    return subprocess.run([sys.executable, str(skill / "scripts" / script), *args],
                          cwd=cwd, env=env, capture_output=True, text=True)


def check(zip_path: Path) -> int:
    sys.path.insert(0, str(ROOT / "scripts"))
    import render  # the repo's own render, for the comparison

    failures = 0
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        skill = unpack_read_only(zip_path, tmp / "skill")
        try:
            specs = sorted((skill / "examples").rglob("*.yaml"))
            for spec in specs:
                work = tmp / "work" / spec.stem
                work.mkdir(parents=True)
                shutil.copy(spec, work / spec.name)
                result = run_from(skill, "render.py", [spec.name, "--out", "out"], work)
                ours = work / "out" / f"{spec.stem}.svg"
                if result.returncode != 0 or not ours.exists():
                    failures += 1
                    print(f"FAIL {spec.relative_to(skill)}: {result.stderr.strip().splitlines()[-1:]}")
                    continue
                with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
                    repo_svg = render.render(spec, work / "repo", with_cdxml=False)[0]
                if repo_svg.read_text() != ours.read_text():
                    failures += 1
                    print(f"DIFF {spec.relative_to(skill)}: SVG differs from the repo's render")
            print(f"{len(specs)} example specs rendered from the zip, {failures} failed or differed")
        finally:
            for p in [skill, *skill.rglob("*")]:
                p.chmod(p.stat().st_mode | 0o200)
    return 1 if failures else 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", type=Path, default=DEFAULT_OUT, help="output folder (default build/chat_skill/)")
    ap.add_argument("--check", action="store_true", help="render every example from the unpacked zip")
    args = ap.parse_args(argv)
    try:
        zip_path = build(args.out)
    except BuildError as e:
        print(f"error: {e}", file=sys.stderr)
        return 1
    with zipfile.ZipFile(zip_path) as z:
        n = len(z.namelist())
    print(f"{zip_path}: {n} files, {zip_path.stat().st_size / 1e6:.2f} MB")
    return check(zip_path) if args.check else 0


if __name__ == "__main__":
    sys.exit(main())
