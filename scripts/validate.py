"""Validate a spec (design.md §6): schema, chemistry (RDKit sanitize, abbreviations, alignment),
electron bookkeeping for curved arrows (electrons.check_spec), then scheme and mechanism
geometry (geometry_checks). A catalytic cycle gets its schema (closure, names), each species'
label checks and its crowded tails (geometry_checks.check_cycle). Prints one line per problem; exit 1 if any.

When the arrows of a step don't give its declared products, it also prints what they do give,
one `suggested: <name>: {smiles: "..."}` line per molecule, ready to paste into `species:`
(name "?": a molecule no declared product shares atoms with). --suggest prints these for every
step with arrows, passing or not.

In a mechanism of two or more steps with curved arrows, it also prints a `note:` (not a problem)
for each extra product of a mechanism step that is drawn and never used again (not in a step that
makes a radical: a chain step's products stay): a chemist omits it (omit: [...]) and, if the loss matters, writes it on the arrow ("−H2O"). It also notes a loss
("−X") written below an equilibrium arrow, where it reads as the reverse direction, and a SMILES
with a small extra fragment (".Cl", ".O": a salt or solvate drawn wherever the layout puts it),
pointing to `salt:`.

Each species' molecular formula (formula.py: the structure as drawn from its SMILES or molfile; a
polymer's repeat unit) is printed as a `formula: <name>: C8H8O2` line, for comparing with the
named compound. A species' `formula:` that the structure doesn't match is a problem.

A deprecated key (spec.DEPRECATED_KEYS) is accepted as its new key and printed as a
`deprecated: <old> → use <new>` line, whether or not the spec passes.

Usage: uv run python scripts/validate.py [--suggest] spec.yaml [...]
"""

from __future__ import annotations

import argparse
import sys
from collections import Counter
from pathlib import Path

import yaml
from pydantic import ValidationError

from chem_svg_cdxml import formula as formulas
from chem_svg_cdxml.cycle import build_cycle
from chem_svg_cdxml.cycles import build_cycles
from chem_svg_cdxml.geometry_checks import check_cycle
from chem_svg_cdxml.electrons import StepCheck, check_spec
from chem_svg_cdxml.geometry_checks import check_cycle, check_cycles, check_mechanism, check_scheme
from chem_svg_cdxml.label_checks import check_labels, check_lewis, check_line_end_dots
from chem_svg_cdxml.layout import SchemeLayout, build_scheme
from chem_svg_cdxml.placed import m1_drawers
from chem_svg_cdxml.preset import load_preset, stale_warning
from chem_svg_cdxml.spec import ResonanceStep, Spec, formula_mols, load_spec, parse_species, polymer_stars, upgrade_keys


def validate(path: Path) -> list[str]:
    return checked(path)[0]


def checked(path: Path) -> tuple[list[str], list[StepCheck]]:
    """(problems, the electron checks of the steps with arrows)."""
    problems, checks, _ = checked_layout(path)
    return problems, checks


def checked_layout(path: Path) -> tuple[list[str], list[StepCheck], SchemeLayout | None]:
    """checked(), plus the scheme layout it built (None for a cycle, species only, or when the
    layout failed), so a caller that wants both builds it once."""
    try:
        spec = load_spec(path)
    except ValidationError as e:
        return [f"schema: {err['loc']}: {err['msg']}" for err in e.errors()], [], None
    except (OSError, ValueError) as e:
        return [f"schema: {e}"], [], None
    problems, checks, lay = _checked_layout(spec, path)
    return formula_problems(spec, path.parent) + problems, checks, lay


def _checked_layout(spec: Spec, path: Path) -> tuple[list[str], list[StepCheck], SchemeLayout | None]:
    if spec.cycle is not None:
        try:
            lay = build_cycle(spec, path.parent, path.stem)
        except (ValueError, NotImplementedError, RuntimeError, FileNotFoundError) as e:
            return [f"chemistry/layout: {e}"], [], None
        return [f"geometry: {p}" for p in check_cycle(lay)], [], None
    if spec.cycles is not None:
        try:
            lays = build_cycles(spec, path.parent, path.stem)
        except (ValueError, NotImplementedError, RuntimeError, FileNotFoundError) as e:
            return [f"chemistry/layout: {e}"], [], None
        return [f"geometry: {p}" for p in check_cycles(lays)], [], None
    try:
        if not spec.steps:
            return [f"geometry: {p}" for d in m1_drawers(spec, path.parent)
                    for p in check_labels(d.mol.name, d.draw(d.mol.name), d.mol, d) + check_lewis(d.mol.name, d)
                    + check_line_end_dots(d.mol.name, d)], [], None
        checks = check_spec(spec, path.parent)
        electrons = [f"electrons: {p}" for c in checks for p in c.problems]
    except (ValueError, NotImplementedError, RuntimeError, FileNotFoundError) as e:
        return [f"chemistry: {e}"], [], None
    try:
        lay = build_scheme(spec, path.parent, path.stem)
    except (ValueError, NotImplementedError, RuntimeError, FileNotFoundError) as e:
        return electrons + [f"chemistry/layout: {e}"], checks, None
    return electrons + [f"geometry: {p}" for p in check_scheme(lay) + check_mechanism(lay)], checks, lay


def _formula(spec: Spec, name: str, base_dir: Path):
    """(counts, charge, generic atoms, per-unit or per-fragment formulas) of species `name`: a
    polymer's repeat units summed (their `*` not generic), else the parsed species."""
    sp = spec.species[name]
    mols = formula_mols(sp, base_dir, name)
    labels = set(spec.labels)
    counts, charge, generic = Counter(), 0, 0
    parts = []
    for m in mols:
        c, q, g = formulas.count(m, labels)
        counts.update(c)
        charge += q
        generic += g - (polymer_stars(m) if sp.polymer else 0)
        parts += [formulas.hill(c, q)] if sp.polymer else formulas.fragments(m, labels)
    return counts, charge, generic, parts


def formula_lines(spec: Spec, base_dir: Path) -> list[str]:
    """`formula: <name>: C8H8O2` per species (not its clones), for comparing with the named compound.
    A species that doesn't parse gets none: checked() reports it."""
    out = []
    for name, sp in spec.species.items():
        if "~" in name:
            continue
        try:
            counts, charge, generic, parts = _formula(spec, name, base_dir)
        except (ValueError, FileNotFoundError, RuntimeError):
            continue
        if sp.polymer is not None:
            text = f"repeat unit{'s' if len(parts) > 1 else ''} {', '.join(parts)}"
        else:
            text = formulas.hill(counts, charge)
            if len(parts) > 1:
                text += f" (fragments {', '.join(parts)})"
        if generic:
            text += f" + {generic} generic atom{'s' if generic > 1 else ''} (*, R or a labels: atom; not counted)"
        if sp.salt is not None:
            text += f" + salt: {sp.salt.text} (display text; not counted)"
        if sp.formula is not None and formulas.compare(sp.formula, counts, charge) is None:
            text += " (matches formula:)"
        out.append(f"formula: {name}: {text}")
    return out


def formula_problems(spec: Spec, base_dir: Path) -> list[str]:
    """A species' `formula:` that its structure doesn't have (element counts; the charge only if
    the formula states one)."""
    out = []
    for name, sp in spec.species.items():
        if sp.formula is None or "~" in name:
            continue
        try:
            counts, charge, _, _ = _formula(spec, name, base_dir)
        except (ValueError, FileNotFoundError, RuntimeError):
            continue  # reported by the chemistry checks
        why = formulas.compare(sp.formula, counts, charge)
        if why:
            what = "repeat unit" if sp.polymer is not None else "structure"
            out.append(f"formula: species {name}: formula {sp.formula} given, the {what} is "
                       f"{formulas.hill(counts, charge)} ({why}); fix the SMILES (or the formula)")
    return out


def stale_presets(spec: Spec | None) -> list[str]:
    """`warning: <text>` when the spec's preset predates this release (preset.stale_warning)."""
    if spec is None:
        return []
    try:
        msg = stale_warning(load_preset(spec.preset), str(spec.preset))
    except (OSError, ValueError):
        return []  # reported by the checks
    return [f"warning: {msg.removeprefix('WARNING: ')}"] if msg else []


def deprecations(path: Path) -> list[str]:
    """`deprecated: <old> → use <new>` per deprecated key in the spec at `path` (spec.DEPRECATED_KEYS).
    A spec that doesn't load gives none: checked() reports it."""
    try:
        return [f"deprecated: {old} → use {new}" for old, new in upgrade_keys(yaml.safe_load(path.read_text()))]
    except (OSError, ValueError, yaml.YAMLError):
        return []


def notes(spec: Spec, base_dir: Path | None = None) -> list[str]:
    """A loss ("−X") written below an equilibrium arrow; drawn products after the first of a
    mechanism step that no later step takes, in a scheme with two or more mechanism steps (a
    one-step mechanism's leaving group stays), and not a radical: a chain's carrier (Br· in a
    radical bromination) is the point of the drawing. `base_dir` resolves molfile species."""
    steps = spec.steps or []
    out = salt_notes(spec)
    for i, st in enumerate(steps, 1):
        if isinstance(st, ResonanceStep) or not st.arrow_type.startswith("equilibrium"):
            continue
        for ln in st.lines()[1]:
            if ln.startswith(("−", "-")):
                out.append(f"note: step {i}: {ln!r} below an equilibrium arrow reads as lost in the reverse "
                           "direction; write it above, or leave it out if it is the conjugate of a reagent "
                           "drawn over the arrow")
    mech = [i for i, st in enumerate(steps, 1) if not isinstance(st, ResonanceStep) and st.arrows]
    if len(mech) < 2:
        return out
    for i in mech:
        st = steps[i - 1]
        # a later use of a drawn species is a clone `name~k` (spec.occurrence): compare base names
        later = {n.split("~")[0] for s in steps[i:] for n in (s.resonance if isinstance(s, ResonanceStep) else s.sources)}
        side = "below" if spec.over_names(i) and st.arrow_type == "forward" else "above"
        if any(_radical(spec, n, base_dir or Path(".")) for n in st.drawn_products):
            continue  # a chain step (r4: HBr beside the t-Bu radical): its products are the point of the drawing
        for n in st.drawn_products[1:]:
            if n.split("~")[0] not in later and not _radical(spec, n, base_dir or Path(".")):
                out.append(f"note: step {i}: {n} is drawn and never used again; omit it (omit: [{n}]) and, if the "
                           f"loss matters, write it on the arrow ({side}: \"−<formula>\", e.g. \"−H2O\")")
    return out


SALT_FRAGMENT_HEAVY = 3  # a disconnected fragment this small (HCl, H2O, TFA's 7 is not) reads as a salt or solvate


def salt_notes(spec: Spec) -> list[str]:
    """A species SMILES with a disconnected fragment of SALT_FRAGMENT_HEAVY heavy atoms or fewer
    (".Cl", ".O", "[Na+]"): the layout puts it anywhere (inbox 2026-12-01); `salt:` draws it."""
    from rdkit import Chem
    out = []
    for name, sp in (spec.species or {}).items():
        if not sp.smiles or "." not in sp.smiles or sp.haptic:  # a haptic ligand is its own fragment by design
            continue
        mol = Chem.MolFromSmiles(sp.smiles)
        if mol is None:
            continue
        frags = Chem.GetMolFrags(mol, asMols=True)
        small = [f for f in frags if f.GetNumHeavyAtoms() <= SALT_FRAGMENT_HEAVY]
        if len(frags) < 2 or not small or len(small) == len(frags):
            continue
        bits = ", ".join(Chem.MolToSmiles(f) for f in small)
        out.append(f"note: species {name}: {bits} is a separate fragment, drawn wherever the layout puts it; for a "
                   "salt or solvate write the free base and salt: (salt: HCl after the structure, or "
                   "salt: {atom: <map>, text: HCl} in an amine's label)")
    return out


def _radical(spec: Spec, name: str, base_dir: Path) -> bool:
    """True if species `name` (or the species its clone `name~k` copies) has unpaired electrons.
    A species that doesn't parse counts as closed-shell: validation reports it elsewhere."""
    sp = (spec.species or {}).get(name.split("~")[0])
    if sp is None:
        return False
    try:
        mol, _ = parse_species(sp, base_dir, name)
    except (ValueError, FileNotFoundError):
        return False
    return any(a.GetNumRadicalElectrons() for a in mol.GetAtoms())


def suggestions(checks: list[StepCheck], every: bool = False) -> list[str]:
    """Paste-ready product lines for the steps whose arrows don't give the declared products
    (every step with arrows if `every`)."""
    out = []
    for c in checks:
        if not c.suggested or not (every or c.result != c.expected):
            continue
        head = f"step {c.step} ({', '.join(c.sources)} ->)"
        out.append(f"{head}: the arrows give{'' if c.result == c.expected else ' (paste them if they are the products you meant; if not, fix the arrows)'}:")
        out += [f"  suggested: {n}: {{smiles: \"{s}\"}}" for n, s in c.suggested]
        if any(n == "?" for n, _ in c.suggested):
            out.append("  (?: no declared product shares atoms with it: add it as a species and to the step's `to`)")
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("specs", nargs="+", type=Path)
    ap.add_argument("--suggest", action="store_true",
                    help="print the products the arrows give for every step with arrows, as species lines")
    args = ap.parse_args(argv)
    bad = 0
    for p in args.specs:
        problems, checks = checked(p)
        bad += bool(problems)
        print(f"{p}: {'OK' if not problems else f'{len(problems)} problem(s)'}")
        try:
            spec = load_spec(p)
        except (ValidationError, OSError, ValueError):
            spec = None
        for msg in stale_presets(spec) + deprecations(p) + problems:
            print(f"  {msg}")
        for line in formula_lines(spec, p.parent) if spec is not None else []:
            print(f"  {line}")
        if not problems:
            for msg in notes(spec, p.parent):
                print(f"  {msg}")
        for line in suggestions(checks, args.suggest):
            print(f"  {line}")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
