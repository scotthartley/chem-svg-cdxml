"""Check that CHANGELOG.md has a dated section for a release version.

A release section is the heading `## <version> (<YYYY-MM-DD>)`, for example `## 1.0.0 (2026-12-15)`.
The release workflow runs this on the tag's version, so a tag fails before anything is built when
its CHANGELOG entry is missing or still undated.

Usage: python scripts/check_changelog.py <version> [--file CHANGELOG.md]
"""

from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

CHANGELOG = Path(__file__).resolve().parents[1] / "CHANGELOG.md"


def check(text: str, version: str) -> str | None:
    """None when `text` has a dated `## <version> (<YYYY-MM-DD>)` heading, else the error message."""
    version = version.removeprefix("v")
    if re.search(rf"^## {re.escape(version)} \(\d{{4}}-\d{{2}}-\d{{2}}\)[ \t]*$", text, re.M):
        return None
    if re.search(rf"^## {re.escape(version)}(?:[ \t].*)?$", text, re.M):
        return (
            f"CHANGELOG.md's section for {version} has no release date: "
            f"write its heading as '## {version} (YYYY-MM-DD)'"
        )
    return (
        f"CHANGELOG.md has no section for {version}: rename '## Unreleased' to "
        f"'## {version} (YYYY-MM-DD)' and start a new empty '## Unreleased' above it"
    )


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("version", help="release version, e.g. 1.0.0 (a leading v is ignored)")
    parser.add_argument("--file", type=Path, default=CHANGELOG)
    args = parser.parse_args(argv)
    error = check(args.file.read_text(encoding="utf-8"), args.version)
    if error:
        print(f"error: {error}", file=sys.stderr)
        return 1
    print(f"CHANGELOG.md: section for {args.version.removeprefix('v')} found")
    return 0


if __name__ == "__main__":
    sys.exit(main())
