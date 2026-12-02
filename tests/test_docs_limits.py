"""README "Limits" names every refused combination and exclusion in references/feature-matrix.md
(docs/release-1.0.md B3)."""

import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
MATRIX = ROOT / "references" / "feature-matrix.md"
README = ROOT / "README.md"

# A ✗ column's context, as README Limits words it.
CONTEXT_WORDS = {"single species": "single species", "scheme step": "scheme", "mechanism": "mechanism",
                 "resonance": "resonance", "cycle": "cycle"}


def _section(text, heading):
    """The body of a `## heading` section, up to the next `## `."""
    m = re.search(rf"^## {re.escape(heading)}[^\n]*\n(.*?)(?=^## |\Z)", text, re.M | re.S)
    assert m, f"no '## {heading}' section"
    return m.group(1)


def _feature(cell):
    """The feature key of a first-column cell: its first `code` span (`arrow_type: equilibrium`)."""
    m = re.search(r"`([^`]+)`", cell)
    assert m, f"feature cell without a `key`: {cell!r}"
    return m.group(1)


def matrix_refusals(text):
    """{feature: [context, ...]} for every ✗ cell of the table."""
    rows = [line for line in text.splitlines() if line.startswith("|")]
    header = [c.strip() for c in rows[0].strip("|").split("|")]
    out = {}
    for line in rows[1:]:
        cells = [c.strip() for c in line.strip("|").split("|")]
        if set("".join(cells)) <= set("-: "):
            continue  # the |---| rule
        for col, cell in zip(header[1:], cells[1:]):
            if cell.startswith("✗"):
                context = next(w for k, w in CONTEXT_WORDS.items() if col.lower().startswith(k))
                out.setdefault(_feature(cells[0]), []).append(context)
    return out


def matrix_exclusions(text):
    """The keys of the "Exclusions on one species" bullets."""
    return [m.group(1) for m in re.finditer(r"^- `([^`]+)`:", _section(text, "Exclusions on one species"), re.M)]


def limit_bullets(readme):
    """{key: bullet text} for README Limits bullets that start with a `key`:."""
    body = _section(readme, "Limits")
    bullets = re.split(r"^- ", body, flags=re.M)[1:]
    out = {}
    for b in bullets:
        m = re.match(r"`([^`]+)`:", b)
        if m:
            out[m.group(1)] = " ".join(b.split())
    return out


def missing_limits(matrix, readme):
    bullets = limit_bullets(readme)
    missing = []
    for feature, contexts in matrix_refusals(matrix).items():
        if feature not in bullets:
            missing.append(f"{feature} (✗ in {', '.join(contexts)})")
            continue
        missing += [f"{feature} in {c}" for c in contexts if c not in bullets[feature].lower()]
    missing += [f"{key} (exclusions)" for key in matrix_exclusions(matrix) if key not in bullets]
    return missing


def test_matrix_parses():
    refusals = matrix_refusals(MATRIX.read_text())
    assert refusals["lewis"] == ["scheme", "mechanism", "resonance", "cycle"]
    assert "chair" in refusals and "arrow_type: equilibrium" in refusals
    assert "salt" in matrix_exclusions(MATRIX.read_text())


def test_readme_limits_name_every_refusal():
    assert missing_limits(MATRIX.read_text(), README.read_text()) == []


def test_missing_entry_is_caught():
    readme = README.read_text()
    without_chair = re.sub(r"^- `chair`:.*?(?=^- )", "", readme, count=1, flags=re.M | re.S)
    assert without_chair != readme
    assert "chair (✗ in resonance)" in missing_limits(MATRIX.read_text(), without_chair)
    no_resonance = readme.replace("or\n  as a resonance contributor", "")
    assert no_resonance != readme
    assert "polymer in resonance" in missing_limits(MATRIX.read_text(), no_resonance)
