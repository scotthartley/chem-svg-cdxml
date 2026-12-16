"""A spec's species prepared for drawing: laid out (chem.prepare / from_smiles / from_molfile),
aligned to the species they are drawn from, then decorated for display by DISPLAY_STEPS
(labels, charges, triplet, front bonds, bond lengths and polymer brackets, salt, transition state,
highlight, bracket). spec.py holds the schema and parses each species (spec.parse_species);
this module turns the parsed species into the chem.Molecule each drawing starts from."""

from __future__ import annotations

import copy
import math
import re
from collections.abc import Callable
from dataclasses import replace
from pathlib import Path

from rdkit import Chem

from . import abbrev, chem, colors, polymer
from . import ts as ts_mod
from .draw_mol import Drawer, ion_spot, is_labeled, salt_blocked
from .preset import load_preset
from .spec import (PRIME, Orientation, ResonanceStep, Spec, Species, atom_id, charge_text, highlight_colors,
                   parse_species, parsed_species, resolve_molfile)


def check_maps(spec: Spec, base_dir: Path) -> None:
    """Every `labels` map number must be on an atom of some species, and every species'
    charge_labels map number on one of its atoms."""
    parsed = parsed_species(spec, base_dir)
    maps = {a.GetAtomMapNum() for m in parsed.values() for a in m.GetAtoms()}
    unknown = sorted(set(spec.labels) - maps)
    if unknown:
        raise ValueError(f"labels: no atom has map number {', '.join(map(str, unknown))}")
    hl_atoms, hl_bonds = highlight_colors(spec.highlight, "")
    unknown = sorted(set(hl_atoms) - maps)
    if unknown:
        raise ValueError(f"highlight: atom {', '.join(map(str, unknown))}: no species has that map number")
    bonded = {frozenset((b.GetBeginAtom().GetAtomMapNum(), b.GetEndAtom().GetAtomMapNum()))
              for m in parsed.values() for b in m.GetBonds()}
    for pair in hl_bonds:
        if pair not in bonded:
            a, b = sorted(pair)
            raise ValueError(f"highlight: bond {a}-{b}: no species has a bond between atoms {a} and {b}")
    for name, mol in parsed.items():
        unknown = sorted(set(spec.species[name].charge_labels) - {a.GetAtomMapNum() for a in mol.GetAtoms()})
        if unknown:
            raise ValueError(f"species {name}: charge_labels: no atom has map number {', '.join(map(str, unknown))}")
        unknown = sorted(set(spec.species[name].show_lone_pairs) - {a.GetAtomMapNum() for a in mol.GetAtoms()})
        if unknown:
            raise ValueError(f"species {name}: show_lone_pairs: no atom has map number {', '.join(map(str, unknown))} "
                             "(it lists atom-map numbers: [OH:1] is 1)")
        salt =spec.species[name].salt
        if salt is not None and salt.atom is not None:
            on = [a for a in mol.GetAtoms() if a.GetAtomMapNum() == salt.atom]
            if len(on) != 1:
                raise ValueError(f"species {name}: salt: atom {salt.atom}: "
                                 f"{'no atom has' if not on else f'{len(on)} atoms have'} that map number; "
                                 f"give the map on the amine ([NH2:{salt.atom}]), or write salt: {salt.text} "
                                 "for the salt after the whole structure")
            if on[0].GetFormalCharge():
                raise ValueError(f"species {name}: salt: atom {salt.atom} is charged; a salt is drawn on the free base "
                                 f"([NH2:{salt.atom}], not [NH3+:{salt.atom}]) with salt: {{atom: {salt.atom}, text: ...}}")
        bare = [atom_id(a) for a in mol.GetAtoms()
                if a.GetAtomicNum() == 0 and not a.HasProp(chem.POLY_END) and a.GetAtomMapNum() not in spec.labels
                and not a.HasProp("atomLabel") and not a.HasProp("molFileAlias")]
        if bare:  # nothing to draw for it: no label text, not a chain end (inbox 2026-11-25)
            raise ValueError(f"species {name}: atom {', '.join(bare)} is a '*' with nothing to draw: give it a "
                             "`labels:` symbol (labels: {k: R}) or, if it is a polymer chain end, list it in "
                             "`chain_ends:`; a '*' needs a map number ([*:k]) for either")


def with_charges(spec: Spec, name: str, mol: chem.Molecule) -> chem.Molecule:
    """The drawing's charge options: circled signs (the species' circled_charges, else the
    spec's charges.circled) and charge_labels texts. Display only: electrons.py keeps the
    SMILES formal charges."""
    sp = spec.species[name]
    circled = spec.charges.circled if sp.circled_charges is None else sp.circled_charges
    atoms = [replace(a, charge_label=sp.charge_labels[a.map]) if a.map in sp.charge_labels else a for a in mol.atoms]
    return replace(mol, atoms=atoms, circled_charges=circled)


def with_salt(spec: Spec, name: str, mol: chem.Molecule) -> chem.Molecule:
    """The species' salt (Species.salt): on the molecule (drawn after the structure) or on the
    atom with its map number (drawn in that label, draw_mol.layout_label). Display only."""
    salt = spec.species[name].salt
    if salt is None:
        return mol
    if salt.atom is None:
        return replace(mol, salt=salt.text)
    on = [a for a in mol.atoms if a.map == salt.atom]
    hint = f"; write salt: {salt.text} for the salt after the whole structure"
    if not on:
        raise ValueError(f"species {name}: salt: atom {salt.atom}: no drawn atom has that map number "
                         f"(not in the SMILES, or inside an abbreviation){hint}")
    if not is_labeled(mol, on[0].idx):
        raise ValueError(f"species {name}: salt: atom {salt.atom} has no label to put it in{hint}")
    if salt_blocked(mol, on[0].idx):  # no free end (a chain N): its ion pair, else beside the structure (user, 2026-12-04)
        return ion_pair(mol, on[0].idx, salt.text) or replace(mol, salt=salt.text, salt_at=on[0].idx)
    return replace(mol, atoms=[replace(a, salt=salt.text) if a.map == salt.atom else a for a in mol.atoms])


HYDROHALIDE = re.compile(r"^H(F|Cl|Br|I)$")


def ion_pair(mol: chem.Molecule, i: int, text: str) -> chem.Molecule | None:
    """A hydrohalide salt (HCl, HBr, HI, HF) on a tertiary amine N whose label has no free end for
    "·HX" (a chain N): the N drawn protonated, N⁺ with an explicit N–H bond (a bond length, on the
    bisector of its widest gap between bonds), and the halide as a free X⁻ in the open space nearest
    that H, the way the salt is drawn by hand (user, 2026-12-04). An NH label with three bonds can't
    be stored: ChemDraw re-lays it with the H beside N, through a bond (phase 8 re-save). Display
    only: the SMILES stays the free base. None when the text is not a hydrohalide, the atom is not
    an uncharged N with three bonds and no H, or no spot is free."""
    m = HYDROHALIDE.match(text.strip())
    a = mol.atoms[i]
    nbs = mol.neighbors(i)
    if m is None or a.element != "N" or a.charge or a.num_h or a.abbrev is not None or len(nbs) != 3:
        return None
    lengths = [math.dist(mol.atoms[b.a].p, mol.atoms[b.b].p) for b in mol.bonds]
    bl = sorted(lengths)[len(lengths) // 2]
    angs = sorted(math.atan2(mol.atoms[j].y - a.y, mol.atoms[j].x - a.x) % (2 * math.pi) for j, _ in nbs)
    gaps = [((angs[(k + 1) % 3] + (2 * math.pi if k == 2 else 0)) - angs[k], angs[k]) for k in range(3)]
    widest = max(w for w, _ in gaps)  # of (nearly) equal gaps, the most vertical: the H above / below N
    want = min((lo + w / 2 for w, lo in gaps if w > widest - math.radians(1)), key=lambda t: abs(math.cos(t)))
    hdir = (math.cos(want), math.sin(want))
    h = chem.Atom(idx=len(mol.atoms), id="", element="H", x=a.x + hdir[0] * bl, y=a.y + hdir[1] * bl)
    nh = replace(a, charge=1, lone_pairs=max(0, a.lone_pairs - 1))
    atoms = [nh if b.idx == i else b for b in mol.atoms] + [h]
    bonds = mol.bonds + [chem.Bond(idx=len(mol.bonds), a=i, b=h.idx)]
    spot = ion_spot(replace(mol, atoms=atoms, bonds=bonds), i, want, bl)
    if spot is None:
        return None
    ids = [int(b.id) for b in mol.atoms if b.id.isdigit()]
    h = replace(h, id=str(max(ids, default=0) + 1))
    atoms[-1] = h
    ion = chem.Atom(idx=len(atoms), id=str(int(h.id) + 1), element=m[1], x=spot[0], y=spot[1], charge=-1,
                    lone_pairs=4)
    return replace(mol, atoms=atoms + [ion], bonds=bonds)


def with_spin(spec: Spec, name: str, mol: chem.Molecule) -> chem.Molecule:
    """The species' triplet: atoms drawn with two unpaired electrons in place of the singlet's
    pair (chem.nonbonding). The ids are checked against the parsed species (mark_triplets)."""
    ids = {str(x) for x in spec.species[name].triplet}
    if not ids or not any(a.singlet and a.id in ids for a in mol.atoms):
        return mol
    return replace(mol, atoms=[replace(a, singlet=False, lone_pairs=a.lone_pairs - 1, radicals=2)
                               if a.singlet and a.id in ids else a for a in mol.atoms])


def relabel(spec: Spec, name: str, mol: chem.Molecule) -> chem.Molecule:
    """The drawing's atoms with `labels` symbols in place of their stand-in elements. A registry
    text label (L, Ln, dppf; abbrev.py) on an atom without H is drawn as an abbreviation (Lₙ,
    reversed and centered by §3.5); a plain symbol (X, R) as an element, marked `generic` (its
    CDXML node is a GenericNickname, not that element: Y is not yttrium). An apostrophe is drawn
    as a prime: R' as R′ (U+2032; fontmetrics.GLYPH_FALLBACK_FILE where Heros stands in)."""
    if not spec.labels or not any(a.map in spec.labels for a in mol.atoms):
        return mol
    reg = spec.registry

    def one(a: chem.Atom) -> chem.Atom:
        t = spec.labels[a.map]
        e = reg.get(t)
        if e is not None and e.kind == "text" and not a.num_h:
            return replace(a, abbrev=t, abbrev_info=abbrev.info(t, reg), lone_pairs=0, radicals=0)
        return replace(a, element=t.replace("'", PRIME), generic=True)
    return replace(mol, atoms=[one(a) if a.map in spec.labels else a for a in mol.atoms])


def with_highlight(spec: Spec, name: str, mol: chem.Molecule) -> chem.Molecule:
    """The spec's and the species' highlight colours on the drawn atoms and bonds (Atom.color,
    Bond.color; black: none). The species' own colours win over the spec's. Display only. Every
    map and bond the species names must be drawn; the spec's apply where they are (check_maps
    checks that each is somewhere)."""
    sp = spec.species[name]
    if not spec.highlight and not sp.highlight:
        return mol
    where = f"species {name}: "
    atoms, bonds = highlight_colors(spec.highlight, "")
    own_atoms, own_bonds = highlight_colors(sp.highlight, where)
    by_map = {a.map: a.idx for a in mol.atoms if a.map}
    for m in own_atoms:
        if m not in by_map:
            raise ValueError(f"{where}highlight: atom {m}: no drawn atom has that map number "
                             "(not in the SMILES, or inside an abbreviation: highlight the abbreviation's own atom)")
    drawn = {frozenset((mol.atoms[b.a].map, mol.atoms[b.b].map)): b.idx for b in mol.bonds
             if mol.atoms[b.a].map and mol.atoms[b.b].map}
    for pair in own_bonds:
        if pair not in drawn:
            a, b = sorted(pair)
            missing = [m for m in (a, b) if m not in by_map]
            why = f"no drawn atom has map number {missing[0]}" if missing else f"atoms {a} and {b} are not bonded"
            raise ValueError(f"{where}highlight: bond {a}-{b}: {why}")
    atoms.update(own_atoms)
    bonds.update(own_bonds)
    atom_ink = {by_map[m]: colors.ink(c) for m, c in atoms.items() if m in by_map}
    for b in mol.bonds:  # its H's: an unmapped H atom beside a coloured atom (show_h, [H]) takes its colour;
        # on a d-block metal an H is a hydride ligand, not the metal's own H (r4 heck_cycle, user 2026-12-04)
        for h, a in ((b.a, b.b), (b.b, b.a)):
            if (a in atom_ink and mol.atoms[h].element == "H" and not mol.atoms[h].map and h not in atom_ink
                    and Chem.GetPeriodicTable().GetAtomicNumber(mol.atoms[a].element) not in chem.D_BLOCK):
                atom_ink[h] = atom_ink[a]
    bond_ink = {drawn[p]: colors.ink(c) for p, c in bonds.items() if p in drawn}
    return replace(mol, atoms=[replace(a, color=atom_ink[a.idx]) if a.idx in atom_ink else a for a in mol.atoms],
                   bonds=[replace(b, color=bond_ink[b.idx]) if b.idx in bond_ink else b for b in mol.bonds])


def with_carbons(spec: Spec, name: str, mol: chem.Molecule) -> chem.Molecule:
    """The species' show_carbons: those carbons drawn with their symbol (chem.show_carbons)."""
    return chem.show_carbons(mol, spec.species[name].show_carbons)


def _for_display(spec: Spec, name: str, mol: chem.Molecule, lewis: bool = False) -> chem.Molecule:
    """A built species decorated for drawing: DISPLAY_STEPS in order (a Lewis structure: only the
    steps marked for Lewis structures)."""
    for _, step, on_lewis in DISPLAY_STEPS:
        if on_lewis or not lewis:
            mol = step(spec, name, mol)
    return mol


def with_bracket(spec: Spec, name: str, mol: chem.Molecule) -> chem.Molecule:
    """The species' bracket (Species.bracket, style-spec.md §20): the flag, the charge drawn at the
    ']' (the override, else the net formal charge of the drawn atoms; None when neutral) and
    whether the atoms' own charges are hidden. Display only."""
    b = spec.species[name].bracket
    if b is None:
        return mol
    net = sum(a.charge for a in mol.atoms)
    text = b.charge if b.charge is not None else (charge_text(net) if net else None)
    return replace(mol, bracket=True, bracket_charge=text, hide_atom_charges=not b.atom_charges)


def with_ts(spec: Spec, name: str, mol: chem.Molecule) -> chem.Molecule:
    """A transition state's drawing (ts.py): its partial and hydrogen bonds stretched to
    ts.partial_length (before bond_lengths, which may set one itself), its wedges and hashes, its δ
    labels and the bracket flag, on a copy."""
    t = spec.species[name].transition_state
    if t is None:
        return mol
    mol = copy.deepcopy(mol)
    by_map = {a.map: a.idx for a in mol.atoms if a.map}
    for key, kind in (("wedge", "wedge"), ("hash", "hash")):
        for c, n in t.pairs(key):
            missing = [m for m in (c, n) if m not in by_map]
            if missing:
                raise ValueError(f"species {name}: transition_state.{key} {c}-{n}: no drawn atom has map number {missing[0]}")
            b = next((bd for bd in mol.bonds if {bd.a, bd.b} == {by_map[c], by_map[n]}), None)
            if b is None:
                raise ValueError(f"species {name}: transition_state.{key} {c}-{n}: atoms {c} and {n} are not bonded")
            if b.ts or b.order != 1:
                raise ValueError(f"species {name}: transition_state.{key} {c}-{n}: only a plain single bond can be "
                                 "a wedge or hash")
            b.a, b.b, b.stereo = by_map[c], by_map[n], kind
    for m, sign in t.partial_charges.items():
        if m not in by_map:
            raise ValueError(f"species {name}: transition_state.partial_charges: no drawn atom has map number {m}")
        a = mol.atoms[by_map[m]]
        if a.charge or a.charge_label:
            raise ValueError(f"species {name}: transition_state.partial_charges: atom {m} has a formal charge; "
                             "draw either the charge or δ, not both")
        a.partial_charge = sign
    mol.transition_state = t.brackets
    return mol


def with_geometry(spec: Spec, name: str, mol: chem.Molecule) -> chem.Molecule:
    """The species' bond_lengths (polymer.stretch_bond), then a polymer's brackets and stretched
    crossing bonds (polymer.finish, which also takes the bond_lengths between its segments), on a copy."""
    sp = spec.species[name]
    if not sp.bond_lengths and sp.polymer is None and sp.transition_state is None:
        return mol
    preset = load_preset(spec.preset)
    mol = copy.deepcopy(mol)
    by_map = {a.map: a.idx for a in mol.atoms if a.map}
    between: dict[frozenset[int], float] = {}  # a polymer's bonds between segments: polymer.finish
    if sp.transition_state is not None:  # collinear partial bonds, then at ts.partial_length (ts_x1.0)
        t = sp.transition_state
        stereo = {by_map[n] for key in ("wedge", "hash") for _, n in t.pairs(key) if n in by_map}
        ts_mod.finish(mol, stereo, sp.orientation is None, preset.ts.partial_length, preset.lengths.bond_length)
    for key, factor in sp.bond_lengths.items():
        a, b = (int(x) for x in str(key).split("-"))
        missing = [m for m in (a, b) if m not in by_map]
        if missing:
            raise ValueError(f"species {name}: bond_lengths {key}: no atom has map number {missing[0]}")
        i, j = by_map[a], by_map[b]
        if sp.polymer is not None and mol.atoms[i].seg != mol.atoms[j].seg:
            if not any({bd.a, bd.b} == {i, j} for bd in mol.bonds):
                raise ValueError(f"species {name}: bond_lengths {key}: atoms {a} and {b} are not bonded")
            between[frozenset((i, j))] = factor
            continue
        try:
            polymer.stretch_bond(mol, by_map[a], by_map[b], factor, preset.lengths.bond_length)
        except ValueError as e:
            raise ValueError(f"species {name}: bond_lengths {key}: {e}") from None
    if sp.polymer is not None:
        polymer.finish(mol, sp.polymer, preset, between)
    return mol


def stub_counter(spec: Spec, name: str, preset, bond_length: float):
    """For chem's auto rotation (chem._rotation_without_stubs): mol (an RDKit mol laid out and
    turned) -> how many of its bonds the species' drawing clips to a stub between two labels
    (Drawer.stub_bonds), with its labels, charges and abbreviations as drawn."""
    def count(mol: Chem.Mol) -> int:
        m = chem.Prepared(Chem.Mol(mol), name, bond_length, chem.layout_scale(mol, bond_length)).molecule()
        return len(Drawer(_for_display(spec, name, m), preset).stub_bonds())
    return count


def molecules(spec: Spec, base_dir: Path) -> list[chem.Molecule]:
    """M1: every species laid out on its own."""
    preset = load_preset(spec.preset)
    bl = preset.lengths.bond_length
    out = []
    for name, sp in spec.species.items():
        o = sp.orientation or Orientation()
        if sp.lewis_mode:
            try:
                mol = chem.from_smiles(sp.smiles, name, preset.lewis.bond_length, rotate_deg=o.rotate,
                                       flip_h=o.flip_h, flip_v=o.flip_v, lewis=sp.lewis_mode,
                                       lewis_lines=sp.lewis.bonds == "lines", lewis_geometry=sp.lewis.geometry,
                                       lewis_shapes=sp.lewis.shapes)
            except ValueError as e:
                raise ValueError(f"species {name}: {e}") from None
            out.append(_for_display(spec, name, mol, lewis=True))
            continue
        if sp.polymer is not None or sp.transition_state is not None or sp.haptic or sp.aromatic_circles or sp.coordination or sp.axial or (
                sp.chain_ends and sp.smiles is not None and sp.chair is None):
            mol, _ = parse_species(sp, base_dir, name)  # chain ends marked on the parsed atoms
            try:
                mol = chem.prepare(mol, name, bl, sp.abbreviate, False, "auto" if o.rotate is None else o.rotate,
                                   o.flip_h, o.flip_v, registry=spec.registry, chicken_foot=sp.chicken_foot,
                                   flips=sp.map_pairs("flip_about"), wedge_on=sp.map_pairs("wedge_on"),
                                   stubs=stub_counter(spec, name, preset, bl), haptic_params=preset.haptic,
                                   coord_params=preset.coordination).molecule()
            except ValueError as e:
                raise ValueError(f"species {name}: {e}") from None
        elif sp.smiles is not None:
            rot = "auto" if o.rotate is None else o.rotate
            try:
                mol = chem.from_smiles(sp.smiles, name, bl, sp.kekule, rot, o.flip_h, o.flip_v, sp.abbreviate,
                                       chair=chair_spec(sp, preset), registry=spec.registry,
                                       chicken_foot=sp.chicken_foot, flips=sp.map_pairs("flip_about"),
                                       wedge_on=sp.map_pairs("wedge_on"), show_h=sp.show_h,
                                       stubs=stub_counter(spec, name, preset, bl), bicyclic=bicyclic_spec(sp, preset))
            except ValueError as e:
                raise ValueError(f"species {name}: {e}") from None
        else:
            rot = 0.0 if o.rotate is None else o.rotate
            try:
                mol = chem.from_molfile(resolve_molfile(sp.molfile, base_dir), name, bl, sp.kekule,
                                        rot, o.flip_h, o.flip_v, sp.abbreviate, registry=spec.registry,
                                        flips=sp.map_pairs("flip_about"), wedge_on=sp.map_pairs("wedge_on"),
                                        show_h=sp.show_h)
            except ValueError as e:
                raise ValueError(f"species {name}: {e}") from None
        out.append(_for_display(spec, name, mol))
    check_maps(spec, base_dir)
    return out


def own_layout(sp: Species) -> bool:
    """Is the species laid out on its own, aligned to nothing (chem.Prepared.own_layout): a transition
    state, a haptic or a coordination complex."""
    return sp.transition_state is not None or bool(sp.haptic) or bool(sp.coordination)


def reference_for(spec: Spec, name: str) -> str | None:
    """The species `name` takes its orientation from: align_to, else the step source it shares
    the most atoms with (chem.prepare picks among the sources), else none (its own layout)."""
    sp = spec.species[name]
    if sp.align_to:
        return sp.align_to
    if spec.all_cycles:  # each species round the circle after the start: the one(s) before it
        cyc = spec.cycle_of(name)
        if cyc is None:  # a tail's species
            return None
        pos = cyc.positions
        k = next((i for i, p in enumerate(pos) if name in p), 0)
        return "|".join(pos[k - 1]) if spec.align is not False and sp.align and k > 0 else None
    if spec.align is False or not sp.align or not spec.steps:
        return None
    for st in spec.steps:
        if isinstance(st, ResonanceStep):
            if name in st.resonance[1:]:
                return st.resonance[st.resonance.index(name) - 1]
        elif name in st.drawn_products:
            if own_layout(sp):
                return None
            # past a transition state: the species before it (reactants -> [TS] -> products)
            return "|".join(dict.fromkeys(_past_ts(spec, st.sources))) or None
    return None


def _past_ts(spec: Spec, sources: list[str]) -> list[str]:
    """`sources` with each transition state replaced by the sources of the step that draws it."""
    out = []
    for n in sources:
        if spec.species[n].transition_state is None:
            out.append(n)
            continue
        st = next((s for s in spec.steps or [] if not isinstance(s, ResonanceStep) and n in s.drawn_products), None)
        if st is not None:
            out += _past_ts(spec, [s for s in st.sources if s != n])
    return out


def scheme_prepared(spec: Spec, base_dir: Path) -> dict[str, chem.Prepared]:
    """M2: species of a scheme, with each product aligned to the species it is drawn from
    (chem.prepare). Species are built in drawing order so references exist first."""
    preset = load_preset(spec.preset)
    bl = preset.lengths.bond_length
    built: dict[str, chem.Prepared] = {}
    for name in spec.order():
        sp = spec.species[name]
        mol, from_file = parse_species(sp, base_dir, name)
        ref = reference_for(spec, name) if not from_file or sp.align_to else None  # molfiles keep their layout
        cands = [built[r] for r in (ref.split("|") if ref else []) if r in built]
        if ref and cands and all(c.own_layout for c in cands):  # nothing aligns to these (chem.Prepared.own_layout)
            ref, cands = None, []
        cands = [c for c in cands if not c.own_layout]
        if ref and not cands:
            raise ValueError(f"{name}: align_to {ref!r} must be drawn before it")
        if cands and sp.orientation is not None:
            raise ValueError(f"{name}: orientation is set but the species is aligned to {ref}; "
                             "set align: false to orient it on its own")
        o = sp.orientation or Orientation()

        def build(flip_h: bool) -> chem.Prepared:
            return chem.prepare(Chem.Mol(mol), name, bl, sp.abbreviate, from_file, o.rotate, flip_h, o.flip_v, cands,
                                chair=chair_spec(sp, preset), registry=spec.registry,
                                chicken_foot=sp.chicken_foot, flips=sp.map_pairs("flip_about"),
                                wedge_on=sp.map_pairs("wedge_on"), stubs=stub_counter(spec, name, preset, bl),
                                haptic_params=preset.haptic, coord_params=preset.coordination,
                                bicyclic=bicyclic_spec(sp, preset))
        try:
            built[name] = build(o.flip_h)
            if (not cands and sp.orientation is None and not from_file and sp.chair is None
                    and not own_layout(sp) and built[name].geometric_stereo is None
                    and _faces_away(spec, name, built[name], base_dir)):
                built[name] = build(True)
        except ValueError as e:
            raise ValueError(f"species {name}: {e}") from None
    return built


FACE_AWAY = 0.2  # mean offset of a species' arrow atoms from its center, as a fraction of its half-width


def _faces_away(spec: Spec, name: str, prep: chem.Prepared, base_dir: Path) -> bool:
    """A reactant drawn on its own layout (no `orientation`, aligned to nothing) whose curved-arrow
    atoms sit on its far side from the partner the arrows join it to, in the same row: mirror it so
    they face (r4 metf_sn2 and e2: the arrow arched over the whole species; user, 2026-12-04). Atoms
    are counted per arrow end in this species whose other end is in another species of the row."""
    if not spec.steps:
        return False
    conf = prep.mol.GetConformer()
    allx = [conf.GetAtomPosition(i).x for i in range(prep.mol.GetNumAtoms())]
    xs = {a.GetAtomMapNum(): allx[a.GetIdx()] for a in prep.mol.GetAtoms() if a.GetAtomMapNum()}
    if not xs:
        return False
    cx, half = (min(allx) + max(allx)) / 2, (max(allx) - min(allx)) / 2
    if half <= 0:
        return False
    maps_of: dict[str, set[int]] = {}

    def maps(n: str) -> set[int]:
        if n not in maps_of:
            m, _ = parse_species(spec.species[n], base_dir, n)
            maps_of[n] = {a.GetAtomMapNum() for a in m.GetAtoms() if a.GetAtomMapNum()}
        return maps_of[n]
    offsets = []
    for i, st in enumerate(spec.steps, 1):
        if isinstance(st, ResonanceStep) or not st.arrows:
            continue
        over = set(spec.over_names(i))
        row = [n for n in st.sources if n not in over]
        if name not in row:
            continue
        here = row.index(name)
        for arr in st.arrows:
            ends = set(arr.source.atoms) | set(arr.target.atoms)
            mine, other = ends & xs.keys(), ends - xs.keys()
            partner = next((n for n in row if n != name and other & maps(n)), None)
            if not mine or partner is None:
                continue
            side = 1 if row.index(partner) > here else -1
            offsets += [side * (xs[m] - cx) / half for m in mine]
    return bool(offsets) and sum(offsets) / len(offsets) < -FACE_AWAY


def scheme_molecules(spec: Spec, base_dir: Path) -> dict[str, chem.Molecule]:
    check_maps(spec, base_dir)
    return {n: _for_display(spec, n, p.molecule()) for n, p in scheme_prepared(spec, base_dir).items()}


def bicyclic_spec(sp: Species, preset) -> chem.BicyclicSpec | None:
    """The species' cage layout (bicyclic.py), or None: `bicyclic: false`, or a Lewis structure."""
    if sp.bicyclic is False or sp.lewis_mode:
        return None
    return chem.BicyclicSpec(preset.bicyclic, sp.bicyclic, preset.chair)


def chair_spec(sp: Species, preset) -> chem.ChairSpec | None:
    c = sp.chair
    if c is None:
        return None
    return chem.ChairSpec(preset.chair, c.ring, True if c.flip else None, c.axial, c.equatorial, c.start,
                          c.rings, c.boat)


def with_front(spec: Spec, name: str, mol: chem.Molecule) -> chem.Molecule:
    """The species' `front` bonds (pairs of atom ids: the map number, else the 1-based index, so a
    hand-drawn molfile's bond can be named; inbox 2026-12-05) as Molecule.front bond indices, and
    for a SMILES species its bridged ring atoms not drawn on a template (chem.bridged_atoms: validate's
    molfile hint)."""
    sp = spec.species[name]
    if sp.smiles is not None and sp.polymer is None and mol.cage is None:  # a templated cage is drawn (bicyclic.py)
        mol = replace(mol, bridged=chem.bridged_atoms(mol))
    if not sp.front:
        return mol
    by_id = {a.id: a.idx for a in mol.atoms}
    out = []
    for p in sp.front:
        a, b = (x.strip() for x in p.split("-"))
        bond = next((bd for bd in mol.bonds if {bd.a, bd.b} == {by_id.get(a), by_id.get(b)}), None)
        if bond is None:
            raise ValueError(f"species {name}: front: no bond between atoms {a} and {b} "
                             "(atom ids: the map number, else the 1-based atom index)")
        out.append(bond.idx)
    return replace(mol, front=out)


# The display decorators, applied in this order to every drawn species (_for_display): (name, step,
# whether it applies to a Lewis structure). A step takes (spec, name, mol) and returns mol or a
# decorated copy; a new display option adds one row. Each step sees the ones above it: the salt's
# ion pair is placed on the coordinates after bond_lengths and polymer brackets (geometry), and the
# bracket's charge is the net charge of the drawn atoms, ion pair included.
DISPLAY_STEPS: list[tuple[str, Callable[[Spec, str, chem.Molecule], chem.Molecule], bool]] = [
    ("show_carbons", with_carbons, False),
    ("labels", relabel, True),
    ("charges", with_charges, True),
    ("triplet", with_spin, True),
    ("front", with_front, False),
    ("geometry", with_geometry, False),
    ("salt", with_salt, False),
    ("transition_state", with_ts, False),
    ("highlight", with_highlight, True),
    ("bracket", with_bracket, True),
]
