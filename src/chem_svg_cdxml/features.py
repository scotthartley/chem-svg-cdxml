"""Species features: one table entry per feature a species can carry (polymer, transition state,
haptic, ...), saying where the feature reaches into parsing, the spec checks and the layout.

To add a species feature: write its module (parse marks on the RDKit atoms and bonds, its layout
and its finish), add its Species field and validators in spec.py, and add one `Feature` to
FEATURES. Its place in the list is its place in each pass: sources (the first that is on reads
the species), marks, layouts (chem._layout: the first that returns a Prepared wins), relayouts
and finishes. RESONANCE_ORDER names the order spec.py refuses resonance contributors in.

A layout reads the mol's props, not the spec (chem knows no Species): (mol, name, bond_length,
chem.LayoutOptions, from_file, refs) -> chem.Prepared, or None when the mol isn't its kind.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Callable

from rdkit import Chem

from . import align, atrop, chem, coordination, haptic, polymer, polymer_layout, ts
from .chem import LayoutOptions, Prepared


@dataclass(frozen=True)
class Feature:
    name: str
    on: Callable[[object], bool]  # does the spec species (spec.Species) use it
    source: Callable[[object], Chem.Mol] | None = None  # reads the species in place of its SMILES / molfile
    mark: Callable[[Chem.Mol, object], None] | None = None  # parse-time props on the parsed mol (after show_h)
    resonance: str | None = None  # why it can't be a resonance contributor ({n!r}: the species name)
    layout: Callable[..., Prepared | None] | None = None  # chem._layout's branch (see the module doc)
    relayout: Callable[[Chem.Mol], bool] | None = None  # on the default CoordGen layout, before orient;
    # True keeps the layout's turn when the rotation is auto
    finish: Callable[[Chem.Mol, chem.Molecule], None] | None = None  # chem.to_molecule: marks drawn from the props
    own_layout: bool = False  # aligns to nothing, nothing aligns to it, no _faces_away mirror (Prepared.own_layout)


def _ts_source(sp) -> Chem.Mol:
    t = sp.transition_state
    return ts.parse(sp.smiles, t.pairs("partial"), t.pairs("hbond"), sp.kekule)


def _polymer_layout(mol, name, bond_length, opts, from_file, refs):
    """A polymer: its own backbone layout, aligned to nothing."""
    if not (mol.GetNumAtoms() and mol.GetAtomWithIdx(0).HasProp(chem.POLY_SEG)):
        return None
    polymer_layout.layout(mol)
    return Prepared(mol, name, bond_length, chem.layout_scale(mol, bond_length))


def _chain_end_layout(mol, name, bond_length, opts, from_file, refs):
    """A chain end: drawn as a growing chain, aligned to nothing (unless turned, flipped or a chair)."""
    if opts.chair is None and opts.rotate in (None, "auto") and not (opts.flip_h or opts.flip_v) \
            and any(a.HasProp(chem.POLY_END) for a in mol.GetAtoms()):
        if polymer_layout.chain_layout(mol):
            return Prepared(mol, name, bond_length, chem.layout_scale(mol, bond_length))
    return None


def _haptic_layout(mol, name, bond_length, opts, from_file, refs):
    if not chem.has_atom_prop(mol, chem.HAPTIC_METAL) or chem.has_atom_prop(mol, chem.COORD_SHAPE):
        return None  # η groups on coordination metals: coordination.py lays them out on their slots
    if opts.preset is None:
        raise ValueError("a haptic complex needs the preset's haptic values (chem.LayoutOptions preset)")
    z = haptic.layout(mol, opts.rotate, opts.flip_h, opts.flip_v, opts.preset.haptic, opts.chicken_foot)
    return Prepared(mol, name, bond_length, bond_length / chem.STANDARD_BOND, depth=z)


def _coordination_layout(mol, name, bond_length, opts, from_file, refs):
    if not chem.has_atom_prop(mol, chem.COORD_SHAPE):
        return None
    hp = opts.preset.haptic if opts.preset is not None else None
    coordination.layout(mol, opts.rotate, opts.flip_h, opts.flip_v, opts.chicken_foot, hp)
    return Prepared(mol, name, bond_length, bond_length / chem.STANDARD_BOND)


def _ts_layout(mol, name, bond_length, opts, from_file, refs):
    if not any(b.HasProp(chem.TS_PROP) for b in mol.GetBonds()):
        return None
    chem.layout_2d(mol, opts.chicken_foot)  # ts.finish straightens it in pt (species.with_geometry)
    chem.orient(mol, "auto" if opts.rotate is None else opts.rotate, opts.flip_h, opts.flip_v)
    return Prepared(mol, name, bond_length, chem.layout_scale(mol, bond_length))


def _chair_layout(mol, name, bond_length, opts, from_file, refs):
    c = opts.chair
    if c is None:
        return None
    from . import chair
    if opts.preset is None:
        raise ValueError("a chair needs the preset's chair templates (chem.LayoutOptions preset)")
    m, z, pl = chair.layout(mol, opts.preset.chair, bond_length, c.ring, c.flip, c.axial, c.equatorial, c.start,
                            c.rings, c.boat)
    return Prepared(m, name, bond_length, bond_length / chem.STANDARD_BOND, depth=z, geometric_stereo=pl.atoms,
                    chair_summary=chair.summary(mol, pl))


def bicyclic_layout(mol, name, bond_length, opts, from_file=False, refs=None):
    """mol drawn on its cage's template (bicyclic.py), or None (a molfile, no templated cage, or
    opts.bicyclic None: bicyclic: false). Of `refs`, the cage species sharing the most atoms with it
    (align.correspondence): its placement is kept."""
    if from_file or opts.bicyclic is None:
        return None
    from . import bicyclic
    want, want_mirror, best = None, None, 0
    for ref in refs or []:
        if ref.cage_placed is None:
            continue
        pairs = align.correspondence(ref.mol, mol)
        hit = {j: ref.cage_placed.index(i) for i, j in pairs if i in ref.cage_placed}
        if len(hit) > best:
            want, want_mirror, best = hit, ref.cage_mirror, len(hit)
    got = bicyclic.layout(mol, opts.preset.bicyclic, bond_length, opts.bicyclic, opts.flip_h, want, want_mirror,
                          opts.preset.chair)
    if got is None:
        return None
    if opts.rotate not in (None, "auto", 0, 0.0) or opts.flip_v:
        raise ValueError("a bridged bicyclic is drawn on its template (bicyclic.py): rotate and flip_v don't "
                         "apply (flip_h draws the template's mirror image); bicyclic: false lays it out flat with RDKit")
    m, z, c = got
    return Prepared(m, name, bond_length, bond_length / chem.STANDARD_BOND, depth=z,
                    geometric_stereo=bicyclic.flat_atoms(m, c, opts.bicyclic),
                    chair_summary=f"{c.name()} cage, {opts.bicyclic} view", cage=c.name(),
                    cage_placed=c.placed, cage_mirror=c.mirror)


def _haptic_finish(mol, m):
    """haptic.py's marks: η bonds, perspective rings, aromatic circles, and coordination.py's wedges."""
    if any(a.HasProp(chem.HAPTIC_METAL) or a.HasProp(chem.COORD_SHAPE) for a in mol.GetAtoms()) or \
            any(b.HasProp(chem.AROMATIC_CIRCLE) for b in mol.GetBonds()):
        haptic.finish(mol, m)


def _atrop_finish(mol, m):
    if atrop.has_axes(mol):
        atrop.finish(mol, m)


FEATURES: list[Feature] = [
    Feature("polymer", lambda sp: sp.polymer is not None,
            source=lambda sp: polymer.assemble(sp.polymer), layout=_polymer_layout,
            resonance="polymer species {n!r} can't be a resonance contributor: contributors are aligned to each "
                      "other, and a polymer aligns to nothing (this may come in a later version; draw a SMILES "
                      "species with chain_ends instead)"),
    # chain_ends are marked after the triplets (spec.parse_species), so the entry has no mark
    Feature("chain_end", lambda sp: bool(sp.chain_ends), layout=_chain_end_layout),
    Feature("haptic", lambda sp: bool(sp.haptic),
            mark=lambda mol, sp: haptic.mark(mol, sp.haptic), layout=_haptic_layout,
            finish=_haptic_finish, own_layout=True,  # the finish draws aromatic circles and coordination wedges too
            resonance="haptic species {n!r} can't be a resonance contributor (its metal–ligand bonds carry no "
                      "electron bookkeeping)"),
    Feature("aromatic_circles", lambda sp: sp.aromatic_circles,
            mark=lambda mol, sp: haptic.mark_aromatic(mol),
            resonance="species {n!r} with aromatic_circles can't be a resonance contributor (its rings' double "
                      "bonds are drawn as a circle; leave aromatic_circles out)"),
    Feature("coordination", lambda sp: bool(sp.coordination),
            mark=lambda mol, sp: coordination.mark(mol, sp.coordination), layout=_coordination_layout,
            own_layout=True,
            resonance="coordination species {n!r} can't be a resonance contributor (contributors are drawn in "
                      "each other's frame; a coordination complex has its own layout)"),
    Feature("transition_state", lambda sp: sp.transition_state is not None,
            source=_ts_source, layout=_ts_layout, own_layout=True,
            resonance="transition_state species {n!r} can't be a resonance contributor (its partial bonds carry "
                      "no electron bookkeeping)"),
    Feature("chair", lambda sp: sp.chair is not None, layout=_chair_layout,
            resonance="chair species {n!r} can't be a resonance contributor: contributors are aligned to each "
                      "other, and a chair aligns to nothing (draw the contributors without chair)"),
    Feature("bicyclic", lambda sp: sp.bicyclic is not False and not sp.lewis_mode, layout=bicyclic_layout),
    Feature("atrop", lambda sp: bool(sp.axial),
            mark=lambda mol, sp: atrop.mark(mol, sp.axial, user_kekule=bool(sp.kekule), smiles=sp.smiles),
            relayout=lambda mol: atrop.has_axes(mol) and atrop.layout(mol), finish=_atrop_finish),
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


def own_layout(sp) -> bool:
    """Is the species laid out on its own, aligned to nothing (chem.Prepared.own_layout): a transition
    state, a haptic or a coordination complex."""
    return any(f.own_layout and f.on(sp) for f in FEATURES)


def bicyclic_view(sp) -> str | None:
    """The view its cage is drawn in (chem.LayoutOptions.bicyclic), or None: `bicyclic: false`, or a Lewis structure."""
    return sp.bicyclic if BY_NAME["bicyclic"].on(sp) else None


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
