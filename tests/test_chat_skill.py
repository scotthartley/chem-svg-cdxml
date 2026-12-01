"""scripts/chat_skill.py: the claude.ai chat zip builds, carries what a use session needs, and runs unpacked."""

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
    assert examples and all(f.endswith(".yaml") for f in examples)
    assert not any("molfile:" in read(zip_path, f) for f in examples)


def test_chat_skill_md(zip_path):
    text = read(zip_path, "SKILL.md")
    repo = (chat_skill.ROOT / "SKILL.md").read_text()
    assert text.split("---")[1] == repo.split("---")[1]  # same name and description
    for left in chat_skill.NO_LEFTOVERS:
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
