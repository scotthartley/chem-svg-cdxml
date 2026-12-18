"""Rich text for conditions, compound numbers and abbreviation labels (style-spec.md §3).

`parse` turns a plain string into styled runs:
- digits right after a letter, `)` or a subscripted digit are subscripts (K2CO3, Pd(PPh3)4,
  CH2Cl2, C12H25);
- a `+` or `−` (U+2212) right after a formula token, and before a space, punctuation or the
  end, is a superscript (H3O+, Cl−). An ASCII `-` or en dash `–` there is an error (Br-, Br–: a
  charge typed with the wrong character; `\\-` keeps it); elsewhere `-` is a hyphen (n-BuLi,
  1,4-dioxane) and `–` a dash (2–4 h);
- `*…*` is italic (*n*-BuLi), `**…**` bold (a compound number cited in text: from **3**); not both at once;
- `hν` (Greek nu) standing alone is always italic, as the convention sets it (`\\hν` keeps it upright);
- `_` makes the next character a subscript (L_*n*: Lₙ with an italic n), `_{…}` everything up to the `}`
  (*k*_{act}: a three-letter subscript; inbox 2026-12-16);
- `^` makes the digits and the sign after it a superscript (Ru(bpy)3^2+, Fe^3+: a charge on a
  whole label or formula);
- `\\` escapes the next character, which is then set plain (SN\\2, a literal \\*).
Everything else is untouched: °C, −78, (4:1), 1,4-, 12 h.

`layout_line` sets runs as consecutive TextRuns, as ChemDraw does: each style or script change
starts a new run at the previous run's origin + advance, with no kerning across the boundary
(scheme_multi_x*: K|2|CO|3, 1. |n|-BuLi). Pair kerning applies within a run (bold "11",
style-spec.md §5). Sub- and superscript sizes and offsets are preset ratios.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from functools import lru_cache

from .fontmetrics import FontFace, load_face, load_fallback
from .geometry import union_box
from .preset import Preset
from .scene import Group, TextRun

STYLES = ("regular", "italic", "bold")
SCRIPTS = ("base", "sub", "sup")
_SUP_SIGNS = "+−"
_SUP_FOLLOW = " ,;:)]/"
_NOT_MINUS = "-–"  # where a charge sign goes, these are typos for − (parse raises)


@dataclass(frozen=True)
class Run:
    text: str
    style: str = "regular"  # regular | italic | bold
    script: str = "base"  # base | sub | sup


def parse(s: str, style: str = "regular") -> list[Run]:
    """Split `s` into runs (see the module docstring). `style` is the base style ("bold" for
    compound numbers); `*…*` switches to italic, `**…**` to bold."""
    chars: list[tuple[str, str, str]] = []  # (char, style, script)
    italic = bold = False
    prev_kind = ""  # "letter", "paren", "sub", "" (anything else) for the previous character
    sub_next = False  # `_`: the next character is a subscript
    sub_group = False  # `_{`: every character up to `}` is a subscript
    i = 0
    while i < len(s):
        ch = s[i]
        st = "italic" if italic else "bold" if bold else style
        if sub_group and ch == "}":
            sub_group = False
            prev_kind = ""
            i += 1
            continue
        if ch == "\\" and i + 1 < len(s):
            chars.append((s[i + 1], st, "sub" if sub_group else "base"))
            prev_kind = ""
            i += 2
            continue
        if s.startswith("**", i):
            if italic:
                raise ValueError(f"'**' (bold) inside '*…*' (italic) in {s!r}: bold italic is not drawn")
            bold = not bold
            i += 2
            continue
        if ch == "*":
            if bold:
                raise ValueError(f"'*' (italic) inside '**…**' (bold) in {s!r}: bold italic is not drawn")
            italic = not italic
            i += 1
            continue
        if ch == "_" and not sub_group:
            if s[i + 1:i + 2] == "{":
                sub_group = True
                i += 2
                continue
            sub_next = True
            i += 1
            continue
        if ch == "^":
            j = i + 1
            while j < len(s) and s[j].isdigit():
                j += 1
            if j < len(s) and s[j] in _SUP_SIGNS + _NOT_MINUS:
                if s[j] in _NOT_MINUS:
                    raise ValueError(f"{s!r}: {s[j]!r} in a ^ charge; write a true minus '−' (U+2212)")
                j += 1
            if j == i + 1:
                raise ValueError(f"'^' (superscript) takes digits and a sign after it (^2+, ^−) in {s!r}")
            chars += [(c, st, "sup") for c in s[i + 1:j]]
            prev_kind = ""
            i = j
            continue
        nxt = s[i + 1] if i + 1 < len(s) else ""
        if (not italic and not sub_next and not sub_group and s.startswith("hν", i) and not (i and s[i - 1].isalpha())
                and not s[i + 2:i + 3].isalpha()):
            chars += [("h", "italic", "base"), ("ν", "italic", "base")]  # light: hν, always italic
            prev_kind = ""
            i += 2
            continue
        if sub_next or sub_group:
            chars.append((ch, st, "sub"))
            prev_kind = "sub"
            sub_next = False
        elif ch.isdigit() and prev_kind in ("letter", "paren", "sub"):
            chars.append((ch, st, "sub"))
            prev_kind = "sub"
        elif ch in _SUP_SIGNS + _NOT_MINUS and prev_kind in ("letter", "paren", "sub") and (nxt == "" or nxt in _SUP_FOLLOW):
            if ch in _NOT_MINUS:
                raise ValueError(f"{s!r}: {ch!r} after a formula reads as a charge; write a true minus "
                                 f"'−' (U+2212), or escape it ('\\{ch}') to keep it as a dash")
            chars.append((ch, st, "sup"))
            prev_kind = ""
        else:
            chars.append((ch, st, "base"))
            prev_kind = "letter" if ch.isalpha() and ch.isascii() else "paren" if ch in ")]" else ""
        i += 1
    if italic:
        raise ValueError(f"unclosed '*' (italic) in {s!r}")
    if bold:
        raise ValueError(f"unclosed '**' (bold) in {s!r}")
    if sub_next:
        raise ValueError(f"'_' (subscript) with nothing after it in {s!r}")
    if sub_group:
        raise ValueError(f"unclosed '_{{' (subscript) in {s!r}: end it with '}}'")
    runs: list[Run] = []
    for ch, st, sc in chars:
        if runs and runs[-1].style == st and runs[-1].script == sc:
            runs[-1] = Run(runs[-1].text + ch, st, sc)
        else:
            runs.append(Run(ch, st, sc))
    return runs


def has_sub(runs: list[Run]) -> bool:
    return any(r.script == "sub" for r in runs)


_SUBFAMILY = {"regular": "Regular", "italic": "Oblique", "bold": "Bold"}


@lru_cache(maxsize=None)
def face_for(style: str) -> FontFace:
    return load_face(_SUBFAMILY[style])


@lru_cache(maxsize=None)
def fallback_for(style: str) -> FontFace:
    return load_fallback(_SUBFAMILY[style])


def check_glyphs(parts: list[Run], text: str, source: str = "") -> None:
    """Raise ValueError if a character is missing from the face in use or from the fallback of the
    same style, so a spec doesn't pass on one machine and fail on another."""
    for p in parts:
        for ch in p.text:
            in_face, in_fallback = face_for(p.style).has_char(ch), fallback_for(p.style).has_char(ch)
            if in_face and in_fallback:
                continue
            fam = face_for(p.style).family
            fonts = (f"in neither {fam} nor the TeX Gyre Heros fallback" if not (in_face or in_fallback)
                     else f"not in {fam}" if in_fallback else "not in the TeX Gyre Heros fallback")
            prefix = f"{source}: " if source else ""
            raise ValueError(f"{prefix}{text}: {ch!r} (U+{ord(ch):04X}) is {fonts}; write it another way, "
                             "or draw the species as a structure (in: {species: …})")


@dataclass
class Line:
    """One laid-out line: its TextRuns, advance and text. Its position is its first run's, so it
    moves with the runs (a group's translate moves them)."""
    runs: list[TextRun]
    advance: float
    has_sub: bool
    text: str = ""
    parts: list[Run] = field(default_factory=list)
    hang: float | None = None  # a wrapped stage's later line: its origin's offset from tail + multistep_indent
    rise: float = 0.0  # the first run's baseline offset (run_metrics; y down): a subscript's drop

    @property
    def x0(self) -> float:
        """The first glyph's origin x."""
        return self.runs[0].x

    @property
    def baseline(self) -> float:
        return self.runs[0].y - self.rise

    def ink(self):
        return union_box(r.bbox() for r in self.runs)

    def shift(self, dx: float, dy: float = 0.0) -> None:
        for r in self.runs:
            r.x += dx
            r.y += dy


def run_metrics(run: Run, size: float, preset: Preset) -> tuple[float, float]:
    """(font size, baseline offset, y down) of a run set in text of `size`."""
    r = preset.ratios
    if run.script == "sub":
        return r.subscript_scale * size, r.subscript_drop_per_size * size
    if run.script == "sup":
        return r.superscript_scale * size, -r.superscript_raise_per_size * size
    return size, 0.0


def layout_line(text: str | list[Run], x: float, baseline: float, size: float, preset: Preset,
                source: str = "", style: str = "regular") -> Line:
    """Set one line with its first glyph origin at (x, baseline)."""
    parts = parse(text, style) if isinstance(text, str) else text
    shown = text if isinstance(text, str) else "".join(p.text for p in parts)
    if not "".join(p.text for p in parts).strip():
        raise ValueError(f"{source + ': ' if source else ''}{shown!r} draws nothing; leave it out")
    check_glyphs(parts, shown, source)
    runs, cx, rise = [], x, run_metrics(parts[0], size, preset)[1]
    for p in parts:
        sz, dy = run_metrics(p, size, preset)
        face = face_for(p.style)
        runs.append(TextRun(cx, baseline + dy, sz, p.text, face, weight="bold" if p.style == "bold" else "normal",
                            style="italic" if p.style == "italic" else "normal", source=source))
        cx += face.advance(p.text, sz)
    plain = "".join(p.text for p in parts)
    return Line(runs, cx - x, has_sub(parts), plain, parts, rise=rise)


def line_pitch(upper: Line, lower: Line, size: float, preset: Preset) -> float:
    """Baseline to baseline (style-spec.md §3): size + line_pitch_extra, plus fitted increments
    when the upper or the lower line has a subscript (approx, Open 9)."""
    t = preset.text
    return (size + t.line_pitch_extra + (t.line_pitch_sub_upper if upper.has_sub else 0.0)
            + (t.line_pitch_sub_lower if lower.has_sub else 0.0))


_NUMBER = re.compile(r"[−-]?\d+(?:[.,]\d+)?")


def stacked_lines(texts: list[str], preset: Preset, src: str) -> Block:
    """Conditions lines stacked (line_pitch), each centered on x = 0 by its advance, as a scheme's
    (a cycle branch's conditions, a cycle step label, a loop's text)."""
    return layout_block(texts, 0.0, 0.0, preset.text.caption_size, preset, "center", src)


def lines_box(lines: list[Line]) -> tuple:
    """The union of the lines' ink boxes."""
    return union_box([ln.ink() for ln in lines])


class Block(list):
    """Lines (Line) that move and measure as one: a stacked caption, a label, conditions. A list, so it
    indexes and iterates as its lines."""

    @property
    def runs(self) -> list[TextRun]:
        return [r for ln in self for r in ln.runs]

    def ink(self) -> tuple:
        return lines_box(self)

    def shift(self, dx: float, dy: float = 0.0) -> None:
        for ln in self:
            ln.shift(dx, dy)

    def group(self, gid: str) -> Group:
        """Its runs as one SVG group."""
        return Group(gid, self.runs)


def break_points(s: str) -> list[tuple[int, bool]]:
    """Where markup string `s` may break: (index of the space, strong). Strong after ", " or "; ";
    weak at other spaces. Never inside `*…*` (an italic run), inside parentheses or brackets
    ((5 mol %), (4:1)) or at an escaped space (formulas have no spaces, so a sub- or superscript
    is never split); never where the next line would
    start with punctuation (°C, (4:1), a stray ")"); and a weak break never follows a bare number,
    which keeps a number with its unit (90 °C, 12 h, 2 equiv). Unmeasured rule (user decision
    2026-12-01, style-spec.md Open 13)."""
    out, italic, depth, word_start, i = [], False, 0, 0, 0
    while i < len(s):
        ch = s[i]
        if ch == "\\":
            i += 2
            continue
        if ch == "*":
            italic = not italic
        elif ch in "([{":
            depth += 1
        elif ch in ")]}":
            depth = max(0, depth - 1)
        elif ch == " " and not italic and not depth:
            nxt = s[i + 1:i + 3]
            starts_ok = bool(nxt) and (nxt[0].isalnum() or nxt[0] == "*"
                                       or (nxt[0] in "\\−" and len(nxt) > 1 and nxt[1].isalnum()))
            word = s[word_start:i]
            strong = word.endswith((",", ";"))
            if starts_ok and word and (strong or not _NUMBER.fullmatch(word)):
                out.append((i, strong))
            word_start = i + 1
        i += 1
    return out


def wrap(s: str, need, limit: float) -> list[str]:
    """Break markup string `s` into lines whose need(line, first) (first: the line is the first
    one) is at most `limit`: strong breaks only if they are enough, else every break (see
    break_points); the fewest lines, then the narrowest widest line with that many (balanced).
    If even one piece per line is too wide, the narrowest wrapping there is (the caller checks)."""
    if need(s, True) <= limit:
        return [s]
    bps = break_points(s)
    cache: dict[tuple[int, int], float] = {}

    def width(a: int, b: int, cuts: list[int]) -> float:
        key = (cuts[a], cuts[b])
        if key not in cache:
            cache[key] = need(s[cuts[a] + (a > 0):cuts[b]], a == 0)
        return cache[key]

    def greedy(cuts: list[int], w: float) -> list[int] | None:
        """Indices into cuts where lines end, each line within w; None if a piece is wider."""
        ends, a = [], 0
        while a < len(cuts) - 1:
            b = a + 1
            if width(a, b, cuts) > w + 1e-9:
                return None
            while b + 1 < len(cuts) and width(a, b + 1, cuts) <= w + 1e-9:
                b += 1
            ends.append(b)
            a = b
        return ends

    def lines(cuts: list[int], ends: list[int]) -> list[str]:
        out, a = [], 0
        for b in ends:
            out.append(s[cuts[a] + (a > 0):cuts[b]])
            a = b
        return out

    def balanced(cuts: list[int], w: float) -> list[str] | None:
        ends = greedy(cuts, w)
        if ends is None:
            return None
        n = len(ends)
        spans = sorted({width(a, b, cuts) for a in range(len(cuts)) for b in range(a + 1, len(cuts))
                        if width(a, b, cuts) <= w + 1e-9})
        lo, hi = 0, len(spans) - 1  # the narrowest span width that still gives n lines
        while lo < hi:
            mid = (lo + hi) // 2
            e = greedy(cuts, spans[mid])
            if e is not None and len(e) <= n:
                hi = mid
            else:
                lo = mid + 1
        return lines(cuts, greedy(cuts, spans[lo]))

    for level in ([p for p, strong in bps if strong], [p for p, _ in bps]):
        cuts = [0] + level + [len(s)]
        got = balanced(cuts, limit)
        if got is not None:
            return got
    cuts = [0] + [p for p, _ in bps] + [len(s)]
    return balanced(cuts, max(width(a, a + 1, cuts) for a in range(len(cuts) - 1)))


def layout_block(lines: list[str | list[Run]], x: float, first_baseline: float, size: float, preset: Preset,
                 align: str = "left", source: str = "") -> Block:
    """Stack lines downward from `first_baseline`. align: "left" (origins at x), "center"
    (advance centers at x)."""
    out = Block()
    base = first_baseline
    for text in lines:
        ln = layout_line(text, 0.0, 0.0, size, preset, source)
        if out:
            base += line_pitch(out[-1], ln, size, preset)
        ln.shift(x - (ln.advance / 2 if align == "center" else 0.0), base)
        out.append(ln)
    return out
