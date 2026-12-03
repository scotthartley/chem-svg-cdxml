"""scripts/chat_skill.py: the claude.ai chat zip and the Claude Code plugin build carry what a use session needs and run."""

import json
import re
import zipfile

import chat_skill
import pytest

NAME = chat_skill.NAME


@pytest.fixture(scope="module")
def zip_path(tmp_path_factory):
    return chat_skill.build(tmp_path_factory.mktemp("chat"))


def names(zip_path):
    with zipfile.ZipFile(zip_path) as z:
        return z.namelist()


def read(zip_path, name):
    with zipfile.ZipFile(zip_path) as z:
        return z.read(f"{NAME}/{name}").decode()


def test_layout_and_contents(zip_path):
    files = names(zip_path)
    assert all(f.startswith(f"{NAME}/") for f in files)
    rel = {f[len(NAME) + 1:] for f in files}
    for needed in ("SKILL.md", "requirements.txt", "LICENSE", "scripts/render.py", "scripts/validate.py",
                   "src/chem_svg_cdxml/__init__.py", "src/chem_svg_cdxml/data/abbreviations.yaml",
                   "presets/acs1996.yaml", "presets/cdxml/acs1996.xml", "fonts/texgyreheros-regular.otf"):
        assert needed in rel, needed
    assert not any(f.startswith(("tests/", "templates/", "reference_renders/", "build/", "docs/")) for f in rel)
    assert not any("__pycache__" in f for f in rel)
    examples = [f for f in rel if f.startswith("examples/")]
    assert examples and all(f.endswith((".yaml", ".mol")) for f in examples)
    assert not any("molfile: templates/" in read(zip_path, f) for f in examples if f.endswith(".yaml"))
    # an example's own molfiles ship with it
    assert {"examples/m3/m3_bf3_x1.0.yaml", "examples/m3/m3_bf3_ketone.mol",
            "examples/m6/m6_sensitizer_cycle_x1.0.yaml", "examples/m6/m6_sensitizer_benzophenone.mol"} <= rel


def test_chat_skill_md(zip_path):
    text = read(zip_path, "SKILL.md")
    repo = (chat_skill.ROOT / "SKILL.md").read_text()
    assert text.split("---")[1] == repo.split("---")[1]  # same name and description
    for left in chat_skill.CHAT_LEFTOVERS:
        assert left not in text
    assert "pip install -q -r <skill>/requirements.txt" in text
    assert "PYTHONPATH=<skill>/src" in text
    for ref in set(re.findall(r"references/[\w-]+\.md", text)):  # every reference it names is shipped
        assert f"{NAME}/{ref}" in names(zip_path), ref


def test_requirements_follow_pyproject(zip_path):
    reqs = read(zip_path, "requirements.txt").split()
    deps = chat_skill.project()["dependencies"]
    assert reqs == [d for d in deps if not d.startswith(tuple(chat_skill.DEV_ONLY_DEPENDENCIES))]
    for dev_only in chat_skill.DEV_ONLY_DEPENDENCIES:  # the shipped code never imports it
        for py in (chat_skill.ROOT / "src").rglob("*.py"):
            assert f"import {dev_only}" not in py.read_text(), py


def test_stale_edit_stops_the_build(tmp_path, monkeypatch):
    monkeypatch.setattr(chat_skill, "CHAT_EDITS", [*chat_skill.CHAT_EDITS, ("SKILL.md", "no such text", "x")])
    with pytest.raises(chat_skill.BuildError, match="update CHAT_EDITS"):
        chat_skill.build(tmp_path)


def test_reproducible(zip_path, tmp_path):
    assert chat_skill.build(tmp_path).read_bytes() == zip_path.read_bytes()


def test_renders_unpacked(zip_path, tmp_path):
    skill = chat_skill.unpack_read_only(zip_path, tmp_path / "skill")
    try:
        work = tmp_path / "work"
        work.mkdir()
        spec = work / "sn2.yaml"
        spec.write_text((skill / "examples" / "m3" / "m3_sn2_x1.0.yaml").read_text())
        where = chat_skill.run_from(skill, "validate.py", [spec.name], work)
        assert where.returncode == 0, where.stderr
        result = chat_skill.run_from(skill, "render.py", [spec.name, "--out", "out"], work)
        assert result.returncode == 0, result.stderr
        assert [p.suffix for p in sorted((work / "out").iterdir())] == [".cdxml", ".png", ".svg"]
        assert f'CreationProgram="{NAME} {chat_skill.project()["version"]}"' in (work / "out" / "sn2.cdxml").read_text()
    finally:
        for p in [skill, *skill.rglob("*")]:
            p.chmod(p.stat().st_mode | 0o200)


# --- the Claude Code plugin build (--target plugin) ---

@pytest.fixture(scope="module")
def plugin(tmp_path_factory):
    return chat_skill.build_plugin(tmp_path_factory.mktemp("plugin") / NAME)


def plugin_files(plugin):
    return {p.relative_to(plugin).as_posix() for p in plugin.rglob("*") if p.is_file()}


def test_plugin_layout(plugin, zip_path):
    rel = plugin_files(plugin)
    for needed in (".claude-plugin/plugin.json", "SKILL.md", "README.md", "LICENSE", "pyproject.toml", "uv.lock",
                   "scripts/render.py", "scripts/validate.py", "src/chem_svg_cdxml/__init__.py",
                   "presets/acs1996.yaml", "fonts/texgyreheros-regular.otf"):
        assert needed in rel, needed
    assert not any(f.startswith(("tests/", "templates/", "reference_renders/", "build/", "docs/", "skills/"))
                   for f in rel)
    assert "requirements.txt" not in rel and not any(".dist-info" in f for f in rel)  # chat only
    shared = {f[len(NAME) + 1:] for f in names(zip_path)} - {"SKILL.md", "requirements.txt", "references/workflow.md"}
    shared = {f for f in shared if ".dist-info" not in f}
    assert shared <= rel  # the same runtime files as the zip


def test_plugin_manifest(plugin):
    manifest = json.loads((plugin / ".claude-plugin" / "plugin.json").read_text())
    assert manifest["name"] == NAME
    assert manifest["version"] == chat_skill.project()["version"]
    assert not manifest["name"].startswith(("claude-", "anthropic-"))  # reserved prefixes


def test_plugin_skill_md(plugin):
    text = (plugin / "SKILL.md").read_text()
    repo = (chat_skill.ROOT / "SKILL.md").read_text()
    assert text.split("---")[1] == repo.split("---")[1]
    for left in chat_skill.PLUGIN_LEFTOVERS:
        assert left not in text
    assert chat_skill.UV_RUN in text and "${CLAUDE_PLUGIN_ROOT}" in text
    for ref in set(re.findall(r"references/[\w-]+\.md", text)):
        assert (plugin / ref).exists(), ref


def test_stale_plugin_edit_stops_the_build(tmp_path, monkeypatch):
    monkeypatch.setattr(chat_skill, "PLUGIN_EDITS", [*chat_skill.PLUGIN_EDITS, ("SKILL.md", "no such text", "x")])
    with pytest.raises(chat_skill.BuildError, match="update PLUGIN_EDITS"):
        chat_skill.build_plugin(tmp_path / NAME)


def test_plugin_rebuild_keeps_git_and_drops_stale_files(plugin, tmp_path):
    out = chat_skill.build_plugin(tmp_path / NAME)
    (out / ".git").write_text("gitdir: elsewhere\n")  # a worktree's .git file
    (out / "examples" / "gone.yaml").write_text("x")
    chat_skill.build_plugin(out)
    assert (out / ".git").read_text() == "gitdir: elsewhere\n"
    assert not (out / "examples" / "gone.yaml").exists()
    assert plugin_files(out) - {".git"} == plugin_files(plugin)
    for f in plugin_files(plugin):
        assert (out / f).read_bytes() == (plugin / f).read_bytes(), f


def test_plugin_build_refuses_a_foreign_folder(tmp_path):
    (tmp_path / "notes.txt").write_text("mine")
    with pytest.raises(chat_skill.BuildError, match="not clearing"):
        chat_skill.build_plugin(tmp_path)
    assert (tmp_path / "notes.txt").read_text() == "mine"


def test_marketplace_points_at_the_plugin_branch():
    market = json.loads((chat_skill.ROOT / ".claude-plugin" / "marketplace.json").read_text())
    [entry] = market["plugins"]
    assert entry["name"] == NAME
    assert entry["source"] == {"source": "github", "repo": chat_skill.REPO, "ref": chat_skill.PLUGIN_BRANCH}


def test_plugin_renders_read_only(plugin, tmp_path):
    """SKILL.md's uv command from a read-only copy, the environment in a separate data folder."""
    skill = chat_skill.copy_read_only(plugin, tmp_path / "skill")
    try:
        work = tmp_path / "work"
        work.mkdir()
        (work / "sn2.yaml").write_text((skill / "examples" / "m3" / "m3_sn2_x1.0.yaml").read_text())
        data = tmp_path / "data"
        where = chat_skill.run_plugin(skill, data, "validate.py", ["sn2.yaml"], work)
        assert where.returncode == 0, where.stderr
        result = chat_skill.run_plugin(skill, data, "render.py", ["sn2.yaml", "--out", "out"], work)
        assert result.returncode == 0, result.stderr
        assert [p.suffix for p in sorted((work / "out").iterdir())] == [".cdxml", ".png", ".svg"]
        assert (data / "venv").is_dir()
        assert f'CreationProgram="{NAME} {chat_skill.project()["version"]}"' in (work / "out" / "sn2.cdxml").read_text()
    finally:
        chat_skill.writable(skill)


def test_check_ignores_only_the_font_folder():
    """Without system Helvetica the SVG names the bundled font by path: the repo's or the build's."""
    def svg(folder, width="10"):
        return (f'<svg width="{width}">\n  <!-- chem-svg-cdxml: text measured with TeXGyreHeros Regular '
                f'({folder}/fonts/texgyreheros-regular.otf) [FALLBACK]; TeXGyreHeros Bold '
                f'({folder}/fonts/texgyreheros-bold.otf) [FALLBACK] -->\n</svg>')
    same = chat_skill.comparable_svg
    assert same(svg("/home/runner/repo")) == same(svg("/tmp/x/skill/chem-svg-cdxml"))
    assert same(svg("/a")) != same(svg("/a", width="11"))
    helvetica = "<!-- chem-svg-cdxml: text measured with Helvetica Regular (/System/Library/Fonts/Helvetica.ttc) -->"
    assert same(helvetica) == helvetica
