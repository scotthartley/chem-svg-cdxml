"""Molecular formulas (release 1.0 C1): the formula a species' structure has, printed by
validate.py so a SMILES written from memory can be compared with the named compound, and the
optional `formula:` key checked against it (references/scheme-schema.md, "Formula check").

Counts: every atom of the parsed species (SMILES, molfile, or a homopolymer's repeat unit without
its two `*`), with implicit and explicit H's; isotopes count as their element ([2H] is H). The
charge is the sum of the formal charges. A multi-fragment SMILES (a salt written in it) counts all
its fragments. Generic atoms (`*`, R groups, an atom drawn as a `labels:` text) aren't counted.
Display-only text (`salt:`, `charge_labels`) isn't counted either: the formula is the structure's.
"""

from __future__ import annotations

import re
from collections import Counter

from rdkit import Chem

_PT = Chem.GetPeriodicTable()
ELEMENTS = frozenset(_PT.GetElementSymbol(z) for z in range(1, 119))
SEPARATORS = "·•⋅."  # components of an adduct / salt: C8H11N·HCl
_CHARGE = re.compile(r"(?:[\s^](\d+)([+\-−])|\^?([+\-−])(\d*))\s*$")
_TOKEN = re.compile(r"([A-Z][a-z]?)(\d*)|(\()|(\))(\d*)")


def _element(sym: str, text: str) -> str:
    if sym in ELEMENTS:
        return sym
    raise ValueError(f"formula {text!r}: {sym!r} is not an element")


def _component(part: str, text: str) -> Counter:
    m = re.match(r"\d+", part)
    mult = int(m.group()) if m else 1
    body = part[m.end():] if m else part
    if not body:
        raise ValueError(f"formula {text!r}: an empty component")
    stack: list[Counter] = [Counter()]
    pos = 0
    while pos < len(body):
        t = _TOKEN.match(body, pos)
        if t is None:
            raise ValueError(f"formula {text!r}: can't read {body[pos:]!r} (write it like C8H8O2, C2H3O2-, C8H11N·HCl)")
        sym, n, opening, closing, k = t.groups()
        if sym:
            stack[-1][_element(sym, text)] += int(n) if n else 1
        elif opening:
            stack.append(Counter())
        else:
            if len(stack) == 1:
                raise ValueError(f"formula {text!r}: unbalanced ')'")
            inner = stack.pop()
            for e, c in inner.items():
                stack[-1][e] += c * (int(k) if k else 1)
        pos = t.end()
    if len(stack) != 1:
        raise ValueError(f"formula {text!r}: unbalanced '('")
    return Counter({e: c * mult for e, c in stack[0].items()})


def parse(text: str) -> tuple[Counter, int | None]:
    """(element counts, charge or None if the formula states none). Components separated by
    SEPARATORS are summed, each with an optional leading count (C2H6O·2H2O); a trailing charge is
    `+`, `-` / `−` with an optional count after it (C2O4-2) or before it after `^` or a space
    (C2O4^2-, C2O4 2-)."""
    s = str(text).strip()
    if not s:
        raise ValueError("formula is empty")
    charge = None
    m = _CHARGE.search(s)
    if m:
        n, sign = (m.group(1), m.group(2)) if m.group(2) else (m.group(4), m.group(3))
        charge = (int(n) if n else 1) * (-1 if sign in "-−" else 1)
        s = s[:m.start()].rstrip()
    counts: Counter = Counter()
    for part in re.split(f"[{re.escape(SEPARATORS)}]", s):
        counts.update(_component(part.strip(), text))
    if not counts:
        raise ValueError(f"formula {text!r} has no elements")
    return counts, charge


def hill(counts: Counter, charge: int | None = None) -> str:
    """Hill order (C, H, then alphabetical; alphabetical without C), charge after (C2H3O2-, C2O4-2)."""
    keys = sorted(counts)
    if "C" in counts:
        keys = ["C"] + (["H"] if "H" in counts else []) + [k for k in keys if k not in ("C", "H")]
    out = "".join(f"{k}{counts[k] if counts[k] != 1 else ''}" for k in keys if counts[k])
    if charge:
        out += ("+" if charge > 0 else "-") + (str(abs(charge)) if abs(charge) != 1 else "")
    return out


def count(mol: Chem.Mol, generic_maps: set[int] = frozenset()) -> tuple[Counter, int, int]:
    """(element counts, charge, generic atoms not counted) of `mol`. Generic: a `*` (atomic
    number 0) or an atom whose map number is in `generic_maps` (drawn as a labels: text); a
    generic atom's own H's aren't counted either."""
    counts: Counter = Counter()
    charge = generic = 0
    for a in mol.GetAtoms():
        if a.GetAtomicNum() == 0 or a.GetAtomMapNum() in generic_maps:
            generic += 1
            continue
        if a.GetAtomicNum() == 1 and any(n.GetAtomicNum() == 0 or n.GetAtomMapNum() in generic_maps
                                         for n in a.GetNeighbors()):
            continue  # an explicit H on a generic atom
        counts[a.GetSymbol() if a.GetAtomicNum() != 1 else "H"] += 1
        counts["H"] += a.GetTotalNumHs(includeNeighbors=False)
        charge += a.GetFormalCharge()
    return +counts, charge, generic


def fragments(mol: Chem.Mol, generic_maps: set[int] = frozenset()) -> list[str]:
    """Each disconnected fragment's formula (a salt written in the SMILES: CH6N+, Cl-)."""
    return [hill(*count(f, generic_maps)[:2]) for f in Chem.GetMolFrags(mol, asMols=True, sanitizeFrags=False)]


def compare(given: str, counts: Counter, charge: int) -> str | None:
    """None if formula `given` matches the counts (charge only if `given` states one), else why not."""
    want, want_charge = parse(given)
    diffs = [f"{e}: {want.get(e, 0)} given, {counts.get(e, 0)} drawn"
             for e in sorted(set(want) | set(counts), key=lambda e: (e not in ("C", "H"), e != "C", e))
             if want.get(e, 0) != counts.get(e, 0)]
    if want_charge is not None and want_charge != charge:
        diffs.append(f"charge: {want_charge:+d} given, {charge:+d} drawn")
    return "; ".join(diffs) or None
