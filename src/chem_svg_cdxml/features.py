"""Species features: one table entry per feature a species can carry (polymer, transition state,
haptic, ...), saying where the feature reaches into parsing and the spec checks.

To add a species feature: write its module (parse marks on the RDKit atoms and bonds), add its
Species field and validators in spec.py, and add one `Feature` to FEATURES. Its place in the list
is its place in the parse order (sources: the first that is on reads the species; marks run in
list order). RESONANCE_ORDER names the order spec.py refuses resonance contributors in.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Callable

from rdkit import Chem

from . import atrop, coordination, haptic, polymer, ts


@dataclass(frozen=True)
class Feature:
    name: str
    on: Callable[[object], bool]  # does the spec species (spec.Species) use it
    source: Callable[[object], Chem.Mol] | None = None  # reads the species in place of its SMILES / molfile
    mark: Callable[[Chem.Mol, object], None] | None = None  # parse-time props on the parsed mol (after show_h)
    resonance: str | None = None  # why it can't be a resonance contributor ({n!r}: the species name)


def _ts_source(sp) -> Chem.Mol:
    t = sp.transition_state
    return ts.parse(sp.smiles, t.pairs("partial"), t.pairs("hbond"), sp.kekule)


FEATURES: list[Feature] = [
    Feature("polymer", lambda sp: sp.polymer is not None,
            source=lambda sp: polymer.assemble(sp.polymer),
            resonance="polymer species {n!r} can't be a resonance contributor: contributors are aligned to each "
                      "other, and a polymer aligns to nothing (this may come in a later version; draw a SMILES "
                      "species with chain_ends instead)"),
    # chain_ends are marked after the triplets (spec.parse_species), so the entry has no mark
    Feature("chain_end", lambda sp: bool(sp.chain_ends)),
    Feature("haptic", lambda sp: bool(sp.haptic),
            mark=lambda mol, sp: haptic.mark(mol, sp.haptic),
            resonance="haptic species {n!r} can't be a resonance contributor (its metal–ligand bonds carry no "
                      "electron bookkeeping)"),
    Feature("aromatic_circles", lambda sp: sp.aromatic_circles,
            mark=lambda mol, sp: haptic.mark_aromatic(mol),
            resonance="species {n!r} with aromatic_circles can't be a resonance contributor (its rings' double "
                      "bonds are drawn as a circle; leave aromatic_circles out)"),
    Feature("coordination", lambda sp: bool(sp.coordination),
            mark=lambda mol, sp: coordination.mark(mol, sp.coordination),
            resonance="coordination species {n!r} can't be a resonance contributor (contributors are drawn in "
                      "each other's frame; a coordination complex has its own layout)"),
    Feature("transition_state", lambda sp: sp.transition_state is not None,
            source=_ts_source,
            resonance="transition_state species {n!r} can't be a resonance contributor (its partial bonds carry "
                      "no electron bookkeeping)"),
    Feature("chair", lambda sp: sp.chair is not None,
            resonance="chair species {n!r} can't be a resonance contributor: contributors are aligned to each "
                      "other, and a chair aligns to nothing (draw the contributors without chair)"),
    Feature("bicyclic", lambda sp: sp.bicyclic is not False and not sp.lewis_mode),
    Feature("atrop", lambda sp: bool(sp.axial),
            mark=lambda mol, sp: atrop.mark(mol, sp.axial, user_kekule=bool(sp.kekule), smiles=sp.smiles)),
]
BY_NAME = {f.name: f for f in FEATURES}

# Species options that aren't features but can't be resonance contributors either (spec.py)
NOT_CONTRIBUTORS = {
    "bracket": (lambda sp: sp.bracket is not None,
                "bracket species {n!r} can't be a resonance contributor: the contributors already sit in the "
                "resonance brackets (leave bracket out)"),
    "loop": (lambda sp: sp.loop is not None,
             "species {n!r} with a loop can't be a resonance contributor (a contributor is no species of its own; "
             "draw the loop in a reaction step)"),
}
# The order spec.py checks a contributor in: the first refusal that applies is the message
RESONANCE_ORDER = ("transition_state", "haptic", "coordination", "aromatic_circles", "bracket", "chair", "loop",
                   "polymer")
assert set(RESONANCE_ORDER) == {f.name for f in FEATURES if f.resonance} | set(NOT_CONTRIBUTORS)


def source(sp) -> Chem.Mol | None:
    """The species read by its feature's source (a polymer, a transition state), or None: its SMILES or molfile."""
    f = next((f for f in FEATURES if f.source is not None and f.on(sp)), None)
    return None if f is None else f.source(sp)


def mark(mol: Chem.Mol, sp) -> None:
    """Each feature's parse-time props, in FEATURES order."""
    for f in FEATURES:
        if f.mark is not None and f.on(sp):
            f.mark(mol, sp)


def resonance_refusal(sp, n: str) -> str | None:
    """Why species `n` can't be a resonance contributor, or None."""
    for key in RESONANCE_ORDER:
        if key in BY_NAME:
            on, why = BY_NAME[key].on, BY_NAME[key].resonance
        else:
            on, why = NOT_CONTRIBUTORS[key]
        if on(sp):
            return why.format(n=n)
    return None
