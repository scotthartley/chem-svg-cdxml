"""Build the skill for distribution: a zip for claude.ai chat, or a Claude Code plugin folder.

Both carry only what a use session needs (src/, validate.py, render.py, presets/, fonts/, the
use-time references and the example specs) and a SKILL.md made from the repo's by a list of
edits: CHAT_EDITS or PLUGIN_EDITS. If SKILL.md changes so that an edit no longer applies, the
build stops and names it; update that list. Builds are reproducible: tracked files only, sorted
(and in the zip, fixed timestamps).

chat (default): build/chat_skill/chem-svg-cdxml-<version>.zip, for claude.ai (Settings >
Capabilities > Skills, code execution on). The chat sandbox has no uv and a read-only skill
folder, so the zip carries a chat SKILL.md (pip setup, PYTHONPATH commands, a /tmp work folder,
delivery to /mnt/user-data/outputs, problems reported in the reply), requirements.txt (the
runtime dependencies from pyproject.toml), and a package-metadata stub in src/ that gives
cdxml_writer the version it writes into CDXML (CreationProgram).

plugin: build/plugin/chem-svg-cdxml/, a Claude Code plugin (.claude-plugin/plugin.json and
SKILL.md at the root, which loads as one skill). Commands run with uv from the plugin folder,
which Claude Code replaces on every update, so the environment lives in ${CLAUDE_PLUGIN_DATA}.
pyproject.toml and uv.lock ship with it (uv run --frozen); README.md is a stub pointing at the
source repo. The GitHub workflow .github/workflows/release.yml commits this folder to the
`plugin` branch, which .claude-plugin/marketplace.json on main points at. --out names the folder
itself; an existing folder is emptied first (all but .git), and only if it holds an earlier build.

--check renders every example spec from the build, outside the repo, and compares each SVG with
the repo's own: the zip unpacked read-only with this Python and PYTHONPATH; the plugin copied
read-only and run with uv run as SKILL.md says, in a fresh environment.

Usage: uv run python scripts/chat_skill.py [--target chat|plugin] [--out PATH] [--check]
"""

from __future__ import annotations

import argparse
import contextlib
import io
import json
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
REPO = "scotthartley/chem-svg-cdxml"                # GitHub owner/name: plugin.json, README stub
PLUGIN_BRANCH = "plugin"                            # where release.yml commits the plugin build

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
     "- Problems and workarounds go to `<repo>/issues/inbox.md` (create it if missing), appended, with\n"
     "  the date, a spec excerpt, the symptom and the workaround.\n",
     "- If the drawing needed a workaround or something is left undone, say so in a sentence in the reply.\n"),
    ("references/workflow.md",
     "Commands are `uv run --project <repo> python\n<repo>/scripts/<script>`.",
     "Commands are `PYTHONPATH=<skill>/src python3\n<skill>/scripts/<script>`."),
]
CHAT_LEFTOVERS = ("<repo>", "uv run", "issues/inbox.md")

UV_RUN = ("UV_PROJECT_ENVIRONMENT=${CLAUDE_PLUGIN_DATA}/venv "
          "uv run --frozen --no-dev --project <skill> python <skill>/scripts/<script>")

PLUGIN_SETUP = f"""`<skill>` is `${{CLAUDE_PLUGIN_ROOT}}`, this plugin's folder (if that is not an absolute path, the folder
holding this SKILL.md). Never write inside it: specs and renders go in the user's project.
Run every command as `{UV_RUN} ...`.
The first command after an install or update takes a minute or two while uv installs the packages (RDKit).
If `uv` is missing, stop and ask the user to install it (https://docs.astral.sh/uv/); do not draw the
structure another way. If the Read tool refuses `<skill>` files, read them with `cat` / `sed`."""

# (file, old, new): each old must occur exactly once in the repo's file.
PLUGIN_EDITS = [
    ("SKILL.md", CHAT_EDITS[0][1], PLUGIN_SETUP),
    ("SKILL.md",
     "- Never edit `src/`, `scripts/`, `presets/`, or `references/` from a use session.\n"
     "  A project's own style, shared groups, molfiles and scripts go in the project: `references/extending.md`.\n",
     "- Never edit `<skill>` files; everything a drawing needs goes in the spec.\n"),
    ("SKILL.md",
     "- Problems and workarounds go to `<repo>/issues/inbox.md` (create it if missing), appended, with\n"
     "  the date, a spec excerpt, the symptom and the workaround.\n",
     "- If the drawing needed a workaround or something is left undone, say so in a sentence in the reply.\n"),
    ("references/workflow.md",
     "Commands are `uv run --project <repo> python\n<repo>/scripts/<script>`.",
     "Commands are run as the top of SKILL.md\nsays, with `<skill>/scripts/<script>`."),
]
PLUGIN_LEFTOVERS = ("<repo>", "issues/inbox.md")
PLUGIN_FILES = {"pyproject.toml", "uv.lock"}         # for uv run --frozen

TARGETS = {"chat": ("CHAT_EDITS", CHAT_LEFTOVERS), "plugin": ("PLUGIN_EDITS", PLUGIN_LEFTOVERS)}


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
        # specs that load ChemDraw reference molfiles (templates/, not shipped) are left out; an
        # example's own molfiles beside it (m3_bf3, m6_sensitizer_cycle) ship with it
        if path.endswith(".mol"):
            return True
        return path.endswith(".yaml") and "molfile: templates/" not in (ROOT / path).read_text()
    return True


def edited_text(target: str, path: str, text: str) -> str:
    list_name, leftovers = TARGETS[target]
    for file, old, new in globals()[list_name]:
        if file != path:
            continue
        n = text.count(old)
        if n != 1:
            raise BuildError(f"{path}: {target} edit expects 1 occurrence of {old[:70]!r}, found {n}; "
                             f"update {list_name}")
        text = text.replace(old, new)
    if path == "SKILL.md":
        left = [s for s in leftovers if s in text]
        if left:
            raise BuildError(f"SKILL.md: {left} left after the {target} edits; update {list_name}")
    return text


def chat_text(path: str, text: str) -> str:
    return edited_text("chat", path, text)


def contents(target: str) -> dict[str, bytes]:
    """Every file of the build, by its path inside the skill folder."""
    edited = {file for file, _, _ in globals()[TARGETS[target][0]]}
    files: dict[str, bytes] = {"SKILL.md": edited_text(target, "SKILL.md", (ROOT / "SKILL.md").read_text()).encode()}
    for path in tracked_files():
        if included(path) or (target == "plugin" and path in PLUGIN_FILES):
            src = ROOT / path
            files[path] = edited_text(target, path, src.read_text()).encode() if path in edited else src.read_bytes()
    version = project()["version"]
    if target == "chat":
        files["requirements.txt"] = requirements().encode()
        files[f"src/chem_svg_cdxml-{version}.dist-info/METADATA"] = \
            f"Metadata-Version: 2.1\nName: {NAME}\nVersion: {version}\n".encode()
    else:
        files[".claude-plugin/plugin.json"] = (json.dumps(plugin_manifest(), indent=2) + "\n").encode()
        files["README.md"] = plugin_readme().encode()
    return files


def plugin_manifest() -> dict:
    meta = project()
    return {
        "name": NAME,
        "version": meta["version"],
        "description": meta["description"],
        "author": {"name": meta["authors"][0]["name"]},
        "homepage": f"https://github.com/{REPO}",
        "repository": f"https://github.com/{REPO}",
        "license": meta["license"],
        "keywords": ["chemistry", "chemdraw", "cdxml", "svg", "mechanism", "reaction-scheme"],
    }


def plugin_readme() -> str:
    """README.md of the plugin build (pyproject.toml names it; uv builds the package with it)."""
    return f"""# {NAME} (Claude Code plugin build)

This branch is built from `main` by `.github/workflows/release.yml`; don't edit it here.
Documentation, source and issues: https://github.com/{REPO}

Install in Claude Code (needs [uv](https://docs.astral.sh/uv/)):

```
/plugin marketplace add {REPO}
/plugin install {NAME}@{NAME}
```
"""


def _entry(z: zipfile.ZipFile, name: str, data: bytes) -> None:
    info = zipfile.ZipInfo(f"{NAME}/{name}", date_time=(2000, 1, 1, 0, 0, 0))
    info.compress_type = zipfile.ZIP_DEFLATED
    info.external_attr = (stat.S_IFREG | 0o644) << 16
    z.writestr(info, data)


def build(out_dir: Path) -> Path:
    """The chat zip, in out_dir."""
    files = contents("chat")
    out_dir.mkdir(parents=True, exist_ok=True)
    zip_path = out_dir / f"{NAME}-{project()['version']}.zip"
    tmp = zip_path.with_suffix(".zip.part")
    with zipfile.ZipFile(tmp, "w") as z:
        for name in sorted(files):
            _entry(z, name, files[name])
    tmp.replace(zip_path)
    return zip_path


def build_plugin(out: Path) -> Path:
    """The plugin folder at out: emptied first (all but .git) if it holds an earlier build."""
    files = contents("plugin")
    if out.exists():
        present = [p for p in out.iterdir() if p.name != ".git"]
        if present and not (out / ".claude-plugin" / "plugin.json").exists():
            raise BuildError(f"{out} is not empty and holds no plugin build; not clearing it")
        for p in present:
            shutil.rmtree(p) if p.is_dir() and not p.is_symlink() else p.unlink()
    out.mkdir(parents=True, exist_ok=True)
    for name in sorted(files):
        dest = out / name
        dest.parent.mkdir(parents=True, exist_ok=True)
        dest.write_bytes(files[name])
    return out


def unpack_read_only(zip_path: Path, dest: Path) -> Path:
    with zipfile.ZipFile(zip_path) as z:
        z.extractall(dest)
    skill = dest / NAME
    _read_only(skill)
    return skill


def copy_read_only(plugin: Path, dest: Path) -> Path:
    skill = dest / NAME
    shutil.copytree(plugin, skill, ignore=shutil.ignore_patterns(".git"))
    _read_only(skill)
    return skill


def _read_only(skill: Path) -> None:
    for p in [skill, *skill.rglob("*")]:
        p.chmod(p.stat().st_mode & ~0o222)


def writable(skill: Path) -> None:
    for p in [skill, *skill.rglob("*")]:
        p.chmod(p.stat().st_mode | 0o200)


def run_from(skill: Path, script: str, args: list[str], cwd: Path) -> subprocess.CompletedProcess:
    """Run a script of the unpacked zip as chat does: this Python, PYTHONPATH=<skill>/src, cwd outside the repo."""
    env = {k: v for k, v in os.environ.items() if k not in ("PYTHONPATH", "VIRTUAL_ENV")}
    env["PYTHONPATH"] = str(skill / "src")
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    return subprocess.run([sys.executable, str(skill / "scripts" / script), *args],
                          cwd=cwd, env=env, capture_output=True, text=True)


def plugin_command(skill: Path, data: Path, script: str) -> tuple[list[str], dict[str, str]]:
    """SKILL.md's command line for the plugin, with ${CLAUDE_PLUGIN_ROOT/DATA} and <skill> filled in."""
    line = UV_RUN.replace("<skill>", str(skill)).replace("<script>", script)
    assign, *argv = line.split()
    key, value = assign.split("=", 1)
    env = {k: v for k, v in os.environ.items() if k not in ("PYTHONPATH", "VIRTUAL_ENV", "UV_PROJECT_ENVIRONMENT")}
    env[key] = value.replace("${CLAUDE_PLUGIN_DATA}", str(data))
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    return argv, env


def run_plugin(skill: Path, data: Path, script: str, args: list[str], cwd: Path) -> subprocess.CompletedProcess:
    """Run a script of the plugin copy as Claude Code would: uv run, environment in data, cwd outside the repo."""
    argv, env = plugin_command(skill, data, script)
    return subprocess.run([*argv, *args], cwd=cwd, env=env, capture_output=True, text=True)


def comparable_svg(svg: str) -> str:
    """The SVG without the folder of the font files in its "text measured with" comment. Without
    system Helvetica (Linux) that names the bundled fonts/, which is the repo's in one render and
    the build's in the other; everything else must match."""
    return re.sub(r"\([^()]*/(fonts/[^()/]+)\)", r"(\1)", svg)


def check(build_path: Path, target: str = "chat") -> int:
    sys.path.insert(0, str(ROOT / "scripts"))
    import render  # the repo's own render, for the comparison

    failures = 0
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        if target == "chat":
            skill = unpack_read_only(build_path, tmp / "skill")
            def run(spec_name, work):
                return run_from(skill, "render.py", [spec_name, "--out", "out"], work)
        else:
            skill = copy_read_only(build_path, tmp / "skill")
            data = tmp / "data"
            def run(spec_name, work):
                return run_plugin(skill, data, "render.py", [spec_name, "--out", "out"], work)
        try:
            specs = sorted((skill / "examples").rglob("*.yaml"))
            for spec in specs:
                work = tmp / "work" / spec.stem
                work.mkdir(parents=True)
                shutil.copy(spec, work / spec.name)
                result = run(spec.name, work)
                ours = work / "out" / f"{spec.stem}.svg"
                if result.returncode != 0 or not ours.exists():
                    failures += 1
                    print(f"FAIL {spec.relative_to(skill)}: {result.stderr.strip().splitlines()[-1:]}")
                    continue
                with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
                    repo_svg = render.render(spec, work / "repo", with_cdxml=False)[0]
                if comparable_svg(repo_svg.read_text()) != comparable_svg(ours.read_text()):
                    failures += 1
                    print(f"DIFF {spec.relative_to(skill)}: SVG differs from the repo's render")
            print(f"{len(specs)} example specs rendered from the {target} build, {failures} failed or differed")
        finally:
            writable(skill)
    return 1 if failures else 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--target", choices=sorted(TARGETS), default="chat")
    ap.add_argument("--out", type=Path, help="chat: the folder for the zip (default build/chat_skill/); "
                                             "plugin: the plugin folder (default build/plugin/chem-svg-cdxml/)")
    ap.add_argument("--check", action="store_true", help="render every example from the build")
    args = ap.parse_args(argv)
    try:
        if args.target == "chat":
            path = build(args.out or ROOT / "build" / "chat_skill")
            with zipfile.ZipFile(path) as z:
                n = len(z.namelist())
            print(f"{path}: {n} files, {path.stat().st_size / 1e6:.2f} MB")
        else:
            path = build_plugin(args.out or ROOT / "build" / "plugin" / NAME)
            n = sum(1 for p in path.rglob("*") if p.is_file() and ".git" not in p.relative_to(path).parts)
            print(f"{path}: {n} files, version {project()['version']}")
    except BuildError as e:
        print(f"error: {e}", file=sys.stderr)
        return 1
    return check(path, args.target) if args.check else 0


if __name__ == "__main__":
    sys.exit(main())
