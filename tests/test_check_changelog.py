"""scripts/check_changelog.py: the release workflow's CHANGELOG check."""

from check_changelog import CHANGELOG, check, main

TEXT = """# Changelog

## Unreleased

## 1.1.0 (2027-01-10)

- Something.

## 1.0.0 (unreleased)

- First.
"""


def test_dated_section_passes():
    assert check(TEXT, "1.1.0") is None
    assert check(TEXT, "v1.1.0") is None


def test_undated_section_fails():
    error = check(TEXT, "1.0.0")
    assert error and "no release date" in error and "## 1.0.0 (YYYY-MM-DD)" in error


def test_missing_section_fails():
    error = check(TEXT, "1.2.0")
    assert error and "no section for 1.2.0" in error
    # a version that is only a prefix of another heading's is not a match
    assert "no section for 1.1" in check(TEXT, "1.1")
    assert check(TEXT, "1.0.0rc1") and "no section" in check(TEXT, "1.0.0rc1")


def test_main_exit_codes(tmp_path, capsys):
    path = tmp_path / "CHANGELOG.md"
    path.write_text(TEXT)
    assert main(["1.1.0", "--file", str(path)]) == 0
    assert main(["1.2.0", "--file", str(path)]) == 1
    assert "error: CHANGELOG.md has no section for 1.2.0" in capsys.readouterr().err


def test_repo_changelog_has_unreleased_section():
    text = CHANGELOG.read_text(encoding="utf-8")
    assert "\n## Unreleased\n" in text
