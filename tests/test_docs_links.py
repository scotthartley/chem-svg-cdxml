"""The docs a use session reads (SKILL.md, references/) point only at files the install has: every
path they cite exists, and in the chat and plugin builds it is shipped. They cite no development
docs (style-spec.md, tests/) — a use session can't open those."""

import re

import chat_skill
import pytest

ROOT = chat_skill.ROOT
ROOTS = ("references/", "examples/", "scripts/", "presets/", "src/", "fonts/")
FORBIDDEN = ("style-spec", "tests/", "scheme-schema")


def docs(files):
    """{path: text} of the shipped Markdown docs in a {path: text} file map."""
    return {p: t for p, t in files.items() if p == "SKILL.md" or (p.startswith("references/") and p.endswith(".md"))}


def cited(text):
    """Paths in `code` spans: repo-rooted, `schema/…`, or a bare `name.md` (beside the citing doc)."""
    for span in re.findall(r"`([^`\n]+)`", text):
        token = re.sub(r"^<(repo|skill)>/", "", span.split()[0]).rstrip(".,:;")
        if any(c in token for c in "<>*…{}"):
            continue  # a pattern (examples/mN/<name>_x1.0.yaml), not a path
        if token.startswith(ROOTS) or token.startswith("schema/") or re.fullmatch(r"[\w-]+\.md", token):
            yield token


def resolve(doc, token):
    if token.startswith("schema/"):
        return "references/" + token
    if token.startswith(ROOTS):
        return token
    return doc.rsplit("/", 1)[0] + "/" + token if "/" in doc else token


def missing(files):
    out = []
    for doc, text in docs(files).items():
        for token in cited(text):
            path = resolve(doc, token).rstrip("/")
            if path not in files and not any(f.startswith(path + "/") for f in files):
                out.append(f"{doc}: `{token}`")
    return out


def forbidden(files):
    return [f"{doc}: {word}" for doc, text in docs(files).items() for word in FORBIDDEN if word in text]


def repo_files():
    return {p: (ROOT / p).read_text() if p.endswith(".md") else "" for p in chat_skill.tracked_files()
            if (ROOT / p).exists()}


def test_repo_docs_cite_existing_files():
    assert missing(repo_files()) == []


@pytest.mark.parametrize("target", ["chat", "plugin"])
def test_built_docs_cite_shipped_files(target):
    files = {p: b.decode() if p.endswith(".md") else "" for p, b in chat_skill.contents(target).items()}
    assert missing(files) == []
    assert forbidden(files) == []


def test_repo_docs_cite_no_dev_docs():
    """Every use-session doc, shipped in the builds or read only through a symlinked repo (extending.md)."""
    assert forbidden(repo_files()) == []


def test_checks_catch_a_bad_citation():
    files = {"SKILL.md": "see `references/schema/nope.md` and `style-spec.md` §3",
             "references/schema/a.md": "see `b.md`", "references/schema/b.md": ""}
    assert missing(files) == ["SKILL.md: `references/schema/nope.md`", "SKILL.md: `style-spec.md`"]
    assert forbidden(files) == ["SKILL.md: style-spec"]
