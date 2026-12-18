"""Chemistry via RDKit: parse, sanitize, 2D coordinates, rings, stereo (design.md §4.1).

The output is a plain `Molecule` in pt, y down, so drawing never touches RDKit.

- A SMILES atom with one H written as an atom ([H:6][CH2:5]..., [CH3:5][OH+:3][H:4]) gets all its
  H's as atoms (unmapped), so a drawn C–H never hides the others and a drawn O–H never runs into
  an "OH" label (inbox 2026-12-10). Molfiles keep their own H atoms.
- `show_h` (atom ids) turns an atom's implicit H's into H atoms (show_hs): a stereocenter's H drawn
  with its wedge or hash, without hand-editing the SMILES (inbox 2026-12-03).
- Kekulé bonds are kept as written. Aromatic SMILES are kekulized by RDKit, or
  per `kekule` (pairs of atom-map numbers that are double bonds).
- SMILES get CoordGen 2D coordinates. A molfile keeps its layout. A four-coordinate d-block
  metal with four separate ligands (Br[Pd](Ph)(PMe3)PMe3, cisplatin) is drawn as a cross, its
  ligands laid out one by one; @SP1-3 in the SMILES choose cis or trans (_square_planar). A
  two-coordinate one with two separate ligands (Pd(PMe3)2, L-Au-Cl) is drawn straight. Either way the median
  bond is scaled to the preset bond length and y is flipped to the SVG frame.
- Wedges come from the molfile when present, otherwise from RDKit's WedgeMolBonds.
  `wedge_on` (center, neighbor atom maps) moves a center's mark to the bond it names, wedge or
  hash as the stereo needs (_wedge_on).
- Layout edits: `flip_about` mirrors the smaller side of an acyclic bond across it, on the final
  layout before wedges are assigned (prepare), so an aligned product takes the flipped positions.
- Carbons are unlabeled unless asked for (ChemDraw's ShowTerminalCarbonLabels is off): a
  molfile atom alias on a carbon (CH3, H3C, CH2, ..., as ChemDraw imports it), or
  `show_carbons` ("terminal" or atom ids). A carbon whose only neighbour is a metal (Ru=CH2,
  Pd-CH3, CH3Li) is always labeled: bare, it reads as a bond stub (user decision 2026-12-01).
  Only terminal (degree <= 1) carbons can be labeled: where ChemDraw puts the H of a CH2/CH with
  bonds on both sides is unmeasured (style-spec.md §6 Open 8).
- Abbreviations (M2): named groups (OMe, OBn, ...) collapse to one labeled atom at the
  attachment atom's position (RDKit rdAbbreviations). A molfile alias that names one does the same.
- Alignment (M2): a scheme product takes the coordinates of the atoms it shares with the
  species it is drawn from (atom maps, else the MCS), and only the rest is laid out.
- Lewis structures (`lewis`): every H becomes an atom and every atom is labeled; lewis_layout
  places the (acyclic) tree at the preset's lewis.bond_length, each center in its VSEPR shape on
  a 30 degree grid (or every bond on a square lattice: geometry lattice).
"""

from __future__ import annotations

import itertools
import math
import zlib
import re
import statistics
from contextlib import contextmanager
from dataclasses import dataclass, field, replace
from pathlib import Path

from rdkit import Chem, rdBase, Geometry
from rdkit.Chem import rdAbbreviations, rdCoordGen, rdDepictor, rdFMCS

from . import abbrev
from .geometry import Point, add, angle_diff, direction_deg, point_in_polygon, reflect, rotate, segments_cross
from .graph import reach

# RDKit props the pipeline sets on atoms and bonds to carry spec features from parsing to drawing
# (to_molecule reads most of them into Atom / Bond fields). One place, so a new feature's prop
# is seen beside the others.
ABBREV_PROP = "_abbrevInfo"  # atom: a collapsed dummy atom's abbrev.LabelInfo (JSON)
POLY_SEG = "_polySeg"  # atom (polymer.py): its segment (0 start side, k unit k, n + 1 end side)
POLY_END = "_polyEnd"  # atom (polymer.py): a '*' drawn as a chain end, "dangling" or "wavy"
POLY_GEND = "_polyGraftEnd"  # atom (polymer.py): the first atom of a graft's end group (PolymerRepeat.end)
POLY_GEND_C = "_polyGraftEndC"  # atom (polymer.py): a terminal carbon of a graft's end group, labeled (CH3): a bare
# line end there would read as the graft's free '*' end
POLY_REP = "_polyRep"  # atom (polymer.py): the repeat inside a unit it belongs to (1, 2, ... across the polymer)
POLY_CHAIN = "_polyChain"  # atom (polymer.py): 1 on a crosslinked second chain (none: the first)
TS_PROP = "_tsBond"  # bond (ts.py): a transition-state bond, "partial" | "hbond"
TRIPLET_PROP = "_triplet"  # atom: listed in its species' triplet (species parsing; nonbonding reads it)
LEWIS_SHAPE_PROP = "lewis_shape"  # atom: a Lewis atom with 2 or more bonds (vsepr): its shape (lewis_layout)
HAPTIC_METAL = "_hapticMetal"  # atom (haptic.py): "k,k'" the haptic groups bound to this metal
AROMATIC_CIRCLE = "_aromCircle"  # bond (haptic.py): in an aromatic ring of the SMILES (aromatic_circles)
COORD_SHAPE = "_coordShape"  # atom (coordination.py): a metal's shape (a coordination.SLOTS key)
# haptic.py's HAPTIC_GROUP / HAPTIC_ORDER (atom: a bound ligand atom's group and place) and HAPTIC_STEREO;
# haptic.finish reads them with HAPTIC_METAL and AROMATIC_CIRCLE

SANITIZE_OPS = Chem.SanitizeFlags.SANITIZE_ALL ^ Chem.SanitizeFlags.SANITIZE_SETAROMATICITY
# a dative bond (P->[Pd]) is drawn as a single bond; bond_order_sum gives its pair to the donor
BOND_ORDER = {Chem.BondType.SINGLE: 1, Chem.BondType.DOUBLE: 2, Chem.BondType.TRIPLE: 3, Chem.BondType.DATIVE: 1}
_MOLFILE_STEREO = {1: "wedge", 6: "hash"}
_CARBON_ALIAS = re.compile(r"C(H\d?)?|H\d?C")  # CH3, H3C, CH2, CH, C
STANDARD_BOND = 1.5  # A; molfile bond length that maps exactly onto the preset bond length
_RDKIT_DIR = {Chem.BondDir.BEGINWEDGE: "wedge", Chem.BondDir.BEGINDASH: "hash"}
_DIR_FOR = {v: k for k, v in _RDKIT_DIR.items()}
# Abbreviations come from the registry (abbrev.py, data/abbreviations.yaml): label -> group
# SMILES (* = attachment) for groups and formulas, and the right-justified text by the reversal
# rule (OMe -> MeO, CO2Me -> MeO2C, TMS unchanged; style-spec.md §3.5). Views of abbrev.default().
ABBREVIATIONS = {k: e.smiles for k, e in abbrev.default().entries.items() if e.smiles}
ABBREVIATIONS_REVERSED = {k: abbrev.reverse(k) for k in ABBREVIATIONS}
# composition (§3.5): a heteroatom merges with its collapsed groups when it keeps this many other bonds
COMPOSE_MAX_SKELETON = 2
MCS_TIMEOUT = 2  # s
# Pauling electronegativities (CRC Handbook of Chemistry and Physics, "Electronegativity of the
# Elements"): chemistry constants for Lewis oxidation-state views, not style numbers.
ELECTRONEGATIVITY = {
    "H": 2.20, "Li": 0.98, "Be": 1.57, "B": 2.04, "C": 2.55, "N": 3.04, "O": 3.44, "F": 3.98,
    "Na": 0.93, "Mg": 1.31, "Si": 1.90, "P": 2.19, "S": 2.58, "Cl": 3.16, "K": 0.82, "Ca": 1.00,
    "Br": 2.96, "Rb": 0.82, "Sr": 0.95, "I": 2.66, "Cs": 0.79, "Ba": 0.89,
}
LEWIS_MODES = ("shared", "formal_charge", "oxidation_state")
LEWIS_SEARCH_LIMIT = 20000  # lewis_layout: placements tried before settling for the best found
D_BLOCK = set(range(21, 31)) | set(range(39, 49)) | {57} | set(range(72, 81))  # Sc-Zn, Y-Cd, La, Hf-Hg
_METALS = (D_BLOCK | set(range(57, 72)) | set(range(89, 104))  # + lanthanides, actinides
           | {3, 11, 19, 37, 55, 87} | {4, 12, 20, 38, 56, 88}  # alkali, alkaline-earth
           | {13, 31, 49, 81, 50, 82, 83})  # Al, Ga, In, Tl, Sn, Pb, Bi
_METAL_SYMBOLS = {Chem.GetPeriodicTable().GetElementSymbol(z) for z in _METALS}


METAL_SYMBOLS = frozenset(_METAL_SYMBOLS)


def is_metal(atomic_num: int) -> bool:
    """A d-block, lanthanide or actinide metal, or a main-group metal (_METALS)."""
    return atomic_num in _METALS
  # show_carbons: matched by symbol
_SP_ORDER = {1: (0, 1, 2, 3), 2: (0, 2, 1, 3), 3: (0, 1, 3, 2)}  # @SP1-3: bond order round the square
_ARM_STEP = {4: 90.0, 2: 180.0}  # _square_planar: degrees between a d-block metal's arms, by its degree (user decision 2026-10-30 for 2)
CROSS_CROWDED_PER_BOND = 0.6  # _square_planar: atoms of two ligands nearer than this x bond length crowd (a choice, as chair.CROWDED_PER_BOND)
ALIGN_TOL = 1e-4  # A; matched atoms must hold their reference position this closely


@dataclass
class Atom:
    idx: int
    id: str  # atom-map number if set, else idx + 1 (or the next free number if a map uses it: atom_ids); scene sources
    element: str
    x: float
    y: float
    charge: int = 0
    num_h: int = 0  # implicit + explicit-count H (H atoms are separate Atoms)
    map: int | None = None
    show_label: bool = False  # explicit carbon label (CH3); heteroatoms are always labeled
    abbrev: str | None = None  # abbreviation label key (OMe, NTs); `element` is its attachment atom
    abbrev_info: abbrev.LabelInfo | None = None  # its texts, anchors and CDXML data (None: from the registry by key)
    radicals: int = 0  # unpaired electrons (RDKit GetNumRadicalElectrons)
    lone_pairs: int = 0  # (valence electrons - charge - bond orders - H - radicals) / 2
    singlet: bool = False  # a carbene / nitrene: RDKit's two radicals are this lone pair (nonbonding()); always drawn
    charge_label: str | None = None  # drawn charge text in place of `charge` (spec charge_labels: +3); display only
    z: float = 0.0  # depth, larger = nearer the viewer (chair.py); the nearer of two crossing bonds is drawn whole
    seg: int | None = None  # polymers: 0 start side, k unit k, n + 1 end side (polymer.POLY_SEG)
    rep: int | None = None  # polymers: the repeat inside a unit holding the atom (polymer.POLY_REP)
    chain: int = 0  # polymers: 1 on a crosslinked second chain (polymer.POLY_CHAIN)
    end: str | None = None  # a '*' drawn as a chain end: "dangling" (bare bond end) | "wavy" (polymer.POLY_END)
    generic: bool = False  # a spec `labels:` plain symbol (X, R, Z): `element` is the shown symbol, not chemistry
    lewis_shape: str | None = None  # Lewis vsepr: the atom's shape (chem.LEWIS_SHAPES); draw_mol fits its lone pairs to it
    pair_dir: Point | None = None  # a cage bridgehead's lone pair (bicyclic.py): unit vector, y down, along the cage axis
    salt: str | None = None  # spec salt {atom: k, text}: richtext drawn in the label after a "·" (NH2·HCl, HCl·H2N); display only
    color: str | None = None  # spec highlight: "#RRGGBB" ink of the label, its H's, charge and dots (None: black); display only
    partial_charge: str | None = None  # transition state δ+ / δ− ("+" | "-", ts.py); display only
    haptic: bool = False  # bound to a metal by a haptic group (haptic.py): its charge and radicals not drawn

    @property
    def p(self) -> Point:
        return (self.x, self.y)


@dataclass
class Bond:
    idx: int
    a: int  # for stereo bonds, the narrow end (stereocenter)
    b: int
    order: int = 1
    stereo: str | None = None  # "wedge" | "hash"
    ring: bool = False
    color: str | None = None  # spec highlight: "#RRGGBB" ink of all its lines (None: black); display only
    ts: str | None = None  # transition state bond (ts.py): "partial" (dashed; order 2: solid + dashed) | "hbond" (dotted)
    persp: str | None = None  # a perspective ring's bond (haptic.py): "plain" | "bold" | "wedge" (a narrow, b wide)
    delocalized: bool = False  # drawn single in a ring with a circle or ellipse (haptic.py); CDXML Order 1.5

    @property
    def id(self) -> str:
        return str(self.idx + 1)

    def other(self, i: int) -> int:
        return self.b if i == self.a else self.a


@dataclass
class Molecule:
    name: str
    atoms: list[Atom]
    bonds: list[Bond]
    rings: list[list[int]] = field(default_factory=list)  # SSSR, atom indices in ring order
    lewis: str | None = None  # Lewis structure: "shared" | "formal_charge" | "oxidation_state" (draw_mol)
    lewis_lines: bool = False  # Lewis structure with bond lines instead of shared-pair dots
    circled_charges: bool = False  # ±1 signs drawn in a ring (spec charges.circled / circled_charges)
    front: list[int] = field(default_factory=list)  # bond indices drawn whole where they cross a bond at equal depth (spec front)
    bridged: list[int] = field(default_factory=list)  # atoms of a bridged ring system RDKit laid out (species.with_front; validate's hint)
    polymer: object | None = None  # polymer_marks.PolymerMarks: brackets, subscripts, slashes (polymer_marks.finish)
    chair_summary: str | None = None  # chairs: axial / equatorial substituents (chair.summary; render.py prints it)
    cage: str | None = None  # a bridged bicyclic drawn on its template (bicyclic.py): its name, bicyclo[2.2.1]
    salt: str | None = None  # spec salt (whole structure): richtext drawn as "·" + it right of the structure; display only
    salt_at: int | None = None  # spec salt {atom} whose label has no free end: the atom idx the salt sits beside (place_salt)
    transition_state: bool = False  # drawn in square brackets with ‡ (ts.py, spec transition_state)
    bracket: bool = False  # drawn in square brackets with its overall charge top right (spec bracket, style-spec.md §20)
    bracket_charge: str | None = None  # that charge as text ("+", "2−", "3+"); None: neutral, brackets only
    hide_atom_charges: bool = False  # atom charges not drawn inside the bracket (spec bracket.atom_charges false)
    haptic: list = field(default_factory=list)  # haptic.HapticGroup per η group (style-spec.md §21)
    circles: list[list[int]] = field(default_factory=list)  # rings drawn with an aromatic circle (haptic.finish)
    persp_rings: list[list[int]] = field(default_factory=list)  # rings outside haptic groups drawn as perspective strips (atrop.finish)
    atrop: list[dict] = field(default_factory=list)  # atropisomer axes (atrop.finish): {axis: (a, b), config: P | M, name}

    def neighbors(self, i: int) -> list[tuple[int, Bond]]:
        return [(b.other(i), b) for b in self.bonds if i in (b.a, b.b)]

    def degree(self, i: int) -> int:
        return sum(1 for b in self.bonds if i in (b.a, b.b))

    def by_id(self, atom_id: str) -> Atom:
        return next(a for a in self.atoms if a.id == atom_id)


# --------------------------------------------------------------------------- input


def _valence_hint(mol: Chem.Mol, e: Exception) -> str:
    """RDKit's valence message, with the atom's map number, and a hint when the atom both
    writes H in its bracket and has an [H:n] atom attached (r1 nitration: [H:17][CH:11])."""
    msg = str(e).strip()
    m = re.search(r"atom # (\d+)", msg)
    if not m:
        return msg
    a = mol.GetAtomWithIdx(int(m.group(1)))
    where = f"atom {a.GetSymbol()} with map number {a.GetAtomMapNum()}" if a.GetAtomMapNum() else \
        f"the unmapped {a.GetSymbol()} (atom {a.GetIdx() + 1} in the SMILES)"
    msg = f"{msg}: {where} has too many bonds"
    h_atoms = [n for n in a.GetNeighbors() if n.GetSymbol() == "H"]
    if h_atoms and a.GetNumExplicitHs():
        hm = h_atoms[0].GetAtomMapNum()
        msg += (f"; it has an H atom attached ([H{f':{hm}' if hm else ''}]) and also writes H in its bracket: "
                f"drop the bracket H ([CH:11] -> [C:11])")
    return msg


def _h_rad(a: Chem.Atom) -> tuple[int, int]:
    return a.GetTotalNumHs(), a.GetNumRadicalElectrons()


HALOGENS = (17, 35, 53, 85)  # Cl, Br, I, At: the centres _sanitize_hypervalent accepts (F has no d orbitals to expand into)


def _hypervalent_halogens(mol: Chem.Mol) -> list[int]:
    """Halogen centres with more bonds than one (ClF3, BrF5, IF7, ICl4-) that leave a closed
    shell: 7 - charge - bond orders a non-negative even count of nonbonding electrons."""
    out = []
    for a in mol.GetAtoms():
        if a.GetAtomicNum() not in HALOGENS or a.GetNumRadicalElectrons():
            continue
        v = sum(BOND_ORDER.get(b.GetBondType(), 0) for b in a.GetBonds()) + a.GetNumExplicitHs()
        n = 7 - a.GetFormalCharge() - v
        if v > 1 and n >= 0 and n % 2 == 0:
            out.append(a.GetIdx())
    return out


def _sanitize_hypervalent(mol: Chem.Mol) -> bool:
    """Lewis structures only: sanitize a mol whose only valence errors are hypervalent halogen
    centres (_hypervalent_halogens), which RDKit allows one bond (Cl, Br) or 1/3/5 (I). Every
    other atom is still checked strictly (on a copy with those centres as dummy atoms); a C with
    five bonds still fails. False when there is no such centre (the caller raises RDKit's error)."""
    centres = _hypervalent_halogens(mol)
    if not centres:
        return False
    check = Chem.RWMol(mol)
    for i in centres:
        check.GetAtomWithIdx(i).SetAtomicNum(0)
        check.GetAtomWithIdx(i).SetFormalCharge(0)
    check.UpdatePropertyCache(strict=True)  # raises AtomValenceException for any other atom
    for i in centres:
        mol.GetAtomWithIdx(i).SetNoImplicit(True)  # no implicit H on ClF3's Cl
    mol.UpdatePropertyCache(strict=False)
    Chem.SanitizeMol(mol, SANITIZE_OPS ^ Chem.SanitizeFlags.SANITIZE_PROPERTIES)
    return True


def sanitize(mol: Chem.Mol, kekule: list[str] | None, hypervalent: bool = False) -> Chem.Mol:
    """`hypervalent`: accept hypervalent halogen centres (Lewis structures; _sanitize_hypervalent)."""
    aromatic = {b.GetIdx() for b in mol.GetBonds() if b.GetIsAromatic() or b.GetBondType() == Chem.BondType.AROMATIC}
    block = rdBase.BlockLogs()  # the error is raised with a better message; don't also log it
    try:
        Chem.SanitizeMol(mol, SANITIZE_OPS)
    except Chem.AtomValenceException as e:
        try:
            if not (hypervalent and _sanitize_hypervalent(mol)):
                raise ValueError(_valence_hint(mol, e)) from None
        except Chem.AtomValenceException as e2:
            raise ValueError(_valence_hint(mol, e2)) from None
    finally:
        del block
    Chem.Kekulize(mol, clearAromaticFlags=True)
    for b in mol.GetBonds():
        if b.GetBondType() not in BOND_ORDER:
            names = [f"{a.GetSymbol()}{f':{a.GetAtomMapNum()}' if a.GetAtomMapNum() else ''}"
                     for a in (b.GetBeginAtom(), b.GetEndAtom())]
            raise ValueError(f"bond {b.GetIdx() + 1} ({names[0]}-{names[1]}) is a {str(b.GetBondType()).lower()} "
                             "bond; only single, double, triple and dative bonds are drawn: write it as one of those")
    if kekule:
        ring_atoms = {i for b in aromatic for i in (mol.GetBondWithIdx(b).GetBeginAtomIdx(), mol.GetBondWithIdx(b).GetEndAtomIdx())}
        h_before = {i: _h_rad(mol.GetAtomWithIdx(i)) for i in ring_atoms}
        by_map = idx_by_map(mol)
        for i in aromatic:
            mol.GetBondWithIdx(i).SetBondType(Chem.BondType.SINGLE)
        for pair in kekule:
            m1, m2 = (int(t) for t in pair.split("="))
            try:
                b = mol.GetBondBetweenAtoms(by_map[m1], by_map[m2])
            except KeyError as e:
                raise ValueError(f"kekule {pair!r}: no atom with map number {e.args[0]}") from None
            if b is None:
                raise ValueError(f"kekule {pair!r}: atoms {m1} and {m2} are not bonded")
            b.SetBondType(Chem.BondType.DOUBLE)
        Chem.SanitizeMol(mol, SANITIZE_OPS)
        # an aromatic ring the pairs leave without its double bonds would become a saturated ring
        # (an unmapped phenyl drawn as cyclohexyl): say so rather than draw it
        lost = sorted(i for i in ring_atoms if _h_rad(mol.GetAtomWithIdx(i)) != h_before[i])
        if lost:
            names = ", ".join(f"{mol.GetAtomWithIdx(i).GetSymbol()} (map {mol.GetAtomWithIdx(i).GetAtomMapNum()})"
                              if mol.GetAtomWithIdx(i).GetAtomMapNum() else
                              f"{mol.GetAtomWithIdx(i).GetSymbol()} (atom {i + 1})" for i in lost)
            raise ValueError(f"kekule: aromatic atoms {names} get no double bond from the pairs given, so their "
                             "ring would be drawn saturated; list a pair for each of their double bonds, or write "
                             "that ring in Kekulé form in the SMILES (C1=CC=CC=C1)")
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)  # E/Z for CoordGen, R/S for wedges
    return mol


def parse_smiles(smiles: str, kekule: list[str] | None = None, hypervalent: bool = False) -> Chem.Mol:
    """`hypervalent`: a Lewis structure, which may have hypervalent halogen centres (ClF3, BrF5,
    IF7; _sanitize_hypervalent)."""
    params = Chem.SmilesParserParams()
    params.removeHs = False
    params.sanitize = False
    mol = Chem.MolFromSmiles(smiles, params)
    if mol is None:
        raise ValueError(f"RDKit could not parse SMILES {smiles!r}")
    mol = sanitize(mol, kekule, hypervalent)
    partial = [a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() != 1 and a.GetTotalNumHs(includeNeighbors=False)
               and any(n.GetAtomicNum() == 1 for n in a.GetNeighbors())]
    return Chem.AddHs(mol, onlyOnAtoms=partial) if partial else mol


def show_hs(mol: Chem.Mol, ids) -> Chem.Mol:
    """`mol` with the implicit H's of the atoms `ids` names (atom-map number, else 1-based index;
    a map number wins over an index equal to it) added as unmapped H atoms. Chem.AddHs keeps each
    center's chirality, which a hand edit of the SMILES ([C@@H:2]3 -> [C@@:2]3([H])) can invert,
    and WedgeMolBonds then prefers the new C-H bond for the mark."""
    want = [str(x) for x in ids]
    if not want:
        return mol
    by_id = {str(a.GetAtomMapNum() or a.GetIdx() + 1): a
             for a in sorted(mol.GetAtoms(), key=lambda a: a.GetAtomMapNum() > 0)}
    idx = []
    for x in want:
        a = by_id.get(x)
        if a is None:
            raise ValueError(f"show_h: no atom with id {x} (the atom-map number, else the 1-based atom index)")
        if not a.GetTotalNumHs(includeNeighbors=False):
            raise ValueError(f"show_h: atom {x} ({a.GetSymbol()}) has no implicit H to show")
        idx.append(a.GetIdx())
    return Chem.AddHs(mol, onlyOnAtoms=idx)


def parse_molfile(text: str, kekule: list[str] | None = None) -> Chem.Mol:
    mol = Chem.MolFromMolBlock(text, sanitize=False, removeHs=False)
    if mol is None:
        raise ValueError("RDKit could not parse the molfile")
    return sanitize(mol, kekule)


# --------------------------------------------------------------------------- coordinates


def coords(mol: Chem.Mol) -> list[Point]:
    """Conformer coordinates with y flipped to the SVG frame (y down)."""
    conf = mol.GetConformer()
    return [(conf.GetAtomPosition(i).x, -conf.GetAtomPosition(i).y) for i in range(mol.GetNumAtoms())]


def set_coords(mol: Chem.Mol, pts: list[Point]) -> None:
    conf = mol.GetConformer()
    for i, (x, y) in enumerate(pts):
        conf.SetAtomPosition(i, (x, -y, 0.0))


def _bond_angles(mol, pts):
    return [direction_deg(pts[b.GetBeginAtomIdx()], pts[b.GetEndAtomIdx()]) for b in mol.GetBonds()]


def _arm_metal(mol: Chem.Mol, i: int) -> bool:
    """A d-block atom _square_planar lays out: four (a cross) or two (a line) separate ligands."""
    a = mol.GetAtomWithIdx(i)
    return a.GetAtomicNum() in D_BLOCK and a.GetDegree() in _ARM_STEP and _cross_ligands(mol, i) is not None


def _lone_center(mol: Chem.Mol) -> int | None:
    """The centre of a molecule that is one four-coordinate non-metal atom and four terminal
    heteroatoms (sulfate, perchlorate, BF4⁻, CCl4), drawn as a cross (_lone_cross); else None. Not
    with a C or a drawn H on it: tBuO⁻ keeps its foot, CHCl3 its tetrahedron (m4_cyclopropanation)."""
    if mol.GetNumAtoms() != 5:
        return None
    for a in mol.GetAtoms():
        if (a.GetDegree() == 4 and not is_metal(a.GetAtomicNum())
                and all(n.GetDegree() == 1 and n.GetAtomicNum() not in (1, 6) for n in a.GetNeighbors())):
            return a.GetIdx()
    return None


def _lone_cross(laid: Chem.Mol) -> None:
    """Redraw a _lone_center molecule as a cross, its bonds 90° apart at their median length, in
    CoordGen's order round the centre, the first on the axis nearest it. CoordGen skews it (sulfate
    with two S–O up and two down; inbox 2026-12-16). The user's rule (2026-12-17: S–O on the axes;
    unmeasured)."""
    i = _lone_center(laid)
    if i is None:
        return
    conf = laid.GetConformer()
    pts = coords(laid)
    c = pts[i]
    nbs = sorted((n.GetIdx() for n in laid.GetAtomWithIdx(i).GetNeighbors()),
                 key=lambda j: direction_deg(c, pts[j]) % 360)
    r = statistics.median(math.dist(c, pts[j]) for j in nbs)
    start = round(direction_deg(c, pts[nbs[0]]) / 90.0) * 90.0
    for k, j in enumerate(nbs):
        t = math.radians(start + 90.0 * k)
        conf.SetAtomPosition(j, (c[0] + r * math.cos(t), -c[1] + r * math.sin(t), 0.0))


def _lone_odd_ring(mol: Chem.Mol) -> list[int] | None:
    """The atoms of a molecule that is one odd-membered ring (Cp⁻, tropylium, a cyclopropenium), every
    atom but a drawn H in the ring, in ring order; else None. auto_rotations stands it vertex up, a
    charged or radical atom on top if it has one."""
    rings = mol.GetRingInfo().AtomRings()
    if len(rings) != 1 or len(rings[0]) % 2 == 0:
        return None
    ring = set(rings[0])
    if any(a.GetIdx() not in ring and a.GetAtomicNum() != 1 for a in mol.GetAtoms()):
        return None
    return list(rings[0])


def _cross_angles(mol: Chem.Mol, pts: list[Point]) -> list[float]:
    """Directions (deg) of the bonds of metals drawn on arms (_square_planar): a cross, bonds
    90° apart, or a line, 180° apart; and of a _lone_center's cross (_lone_cross)."""
    out = []
    lone = _lone_center(mol)
    for a in mol.GetAtoms():
        if not _arm_metal(mol, a.GetIdx()) and a.GetIdx() != lone:
            continue
        c = pts[a.GetIdx()]
        dirs = [direction_deg(c, pts[n.GetIdx()]) for n in a.GetNeighbors()]
        if all(_off(d - dirs[0], _ARM_STEP[a.GetDegree()]) < 1.0 for d in dirs):
            out += dirs
    return out


def _off(angle: float, step: float, phase: float = 0.0) -> float:
    """Distance (deg) from `angle` to the nearest phase + n*step."""
    return abs(((angle - phase + step / 2) % step) - step / 2)


def auto_rotation(mol: Chem.Mol, pts: list[Point], near: float | None = None) -> float:
    """Rotation (deg) in ChemDraw's habit: zigzag bonds at ±30°, rings with vertical sides
    (the most bonds at 30° + n·60°), then the most bonds on the 30° grid, then a layout
    wider than tall, then the smallest turn. A metal drawn as a cross or a line keeps its arms
    on the axes (only quarter turns are tried), and so does a lone four-coordinate centre
    (_lone_cross). A molecule that is one odd-membered ring stands vertex up, a charged or radical atom
    on top (_lone_odd_ring).
    All-collinear molecules lie horizontal.
    `near`: only rotations within 30° of it (orient_to's fitted angle; 45° for a cross or a
    line, so a quarter turn is always in reach), the closest last."""
    return auto_rotations(mol, pts, near)[0]


def auto_rotations(mol: Chem.Mol, pts: list[Point], near: float | None = None) -> list[float]:
    """Every rotation auto_rotation tries, best first (its order), each once."""
    angles = _bond_angles(mol, pts)
    if not angles:
        return [0.0 if near is None else near]
    cross = _cross_angles(mol, pts)  # a metal cross sits on the axes: only turns that keep it there
    turn = (lambda r: _off(r, 360)) if near is None else (lambda r: _off(r - near, 360))
    if all(_off(a - angles[0], 180) < 0.5 for a in angles):
        return sorted((-angles[0], 180 - angles[0]), key=turn)
    ring = _lone_odd_ring(mol)
    if ring:  # vertex up, the opposite edge flat (the user, 2026-12-17; unmeasured)
        cx = sum(pts[i][0] for i in ring) / len(ring)
        cy = sum(pts[i][1] for i in ring) / len(ring)

        def marked(i: int) -> bool:  # a charge or a radical (cyclopropylidene's carbene) goes on top
            a = mol.GetAtomWithIdx(i)
            return bool(a.GetFormalCharge() or a.GetNumRadicalElectrons())

        ups = sorted(((not marked(i), 90.0 - direction_deg((cx, cy), pts[i])) for i in ring),
                     key=lambda mr: (mr[0], turn(mr[1])))
        ups = [r for _, r in ups if near is None or turn(r) <= 180.0 / len(ring) + 1e-6]
        if ups:
            return ups
    ranked: list[tuple[tuple, float]] = []
    for a in cross or angles:
        for target in range(-180, 180, 90 if cross else 30):
            r = target - a
            if near is not None and turn(r) > (45 if cross else 30) + 1e-6:
                continue
            zig = sum(1 for b in angles if _off(b + r, 60, 30) < 0.5)
            grid = sum(1 for b in angles if _off(b + r, 30) < 0.5)
            rp = [rotate(p, r) for p in pts]
            w = max(p[0] for p in rp) - min(p[0] for p in rp)
            h = max(p[1] for p in rp) - min(p[1] for p in rp)
            ranked.append(((-zig, -grid, w < h - 1e-6, turn(r)), r))
    ranked.sort(key=lambda kr: kr[0])  # stable: on a tie the first tried wins, as before
    out: list[float] = []
    for _, r in ranked:
        if all(_off(r - q, 360) > 0.5 for q in out):
            out.append(r)
    return out


def _rotation_without_stubs(mol: Chem.Mol, pts: list[Point], ranked: list[float], stubs,
                            flip_h: bool = False, flip_v: bool = False) -> float:
    """The first of `ranked` (rotations, best first) whose drawing has no crowded bond between two labels
    (stretch.crowded: a turn keeps the template, a stretch doesn't), else the first with no bond clipped to
    a stub, else the one with the fewest stubs; the first when `stubs` is None. `stubs(mol)`: (stubs,
    crowded) counts with mol's coordinates set (species.stub_counter). Inbox 2026-12-07: a σ-allyl
    Pd⁺(PPh₃)₂ at auto showed a 0.71 pt P–Pd stub that a 30° turn cleared. `flip_h` / `flip_v`:
    the mirroring orient applies after the turn. Leaves mol's coordinates changed."""
    if stubs is None or len(ranked) == 1:
        return ranked[0]
    counts = []
    for r in ranked:
        set_coords(mol, [((-1 if flip_h else 1) * x, (-1 if flip_v else 1) * y)
                          for x, y in (rotate(p, r) for p in pts)])
        n, c = stubs(mol)
        if n == 0 and c == 0:
            return r
        counts.append((n, r))
    clear = [r for n, r in counts if n == 0]
    return clear[0] if clear else min(counts, key=lambda nr: nr[0])[1]


def dative_as_single(mol: Chem.Mol) -> Chem.Mol:
    """mol itself, or a copy with its dative bonds made single, to lay out: CoordGen lays a
    dative bond out as a single bond anyway, but logs "unrecognized bond type" for each."""
    if not any(b.GetBondType() == Chem.BondType.DATIVE for b in mol.GetBonds()):
        return mol
    m = Chem.RWMol(mol)
    for b in m.GetBonds():
        if b.GetBondType() == Chem.BondType.DATIVE:
            b.SetBondType(Chem.BondType.SINGLE)
    return m


def take_conformer(mol: Chem.Mol, laid: Chem.Mol) -> None:
    if laid is not mol:
        mol.RemoveAllConformers()
        mol.AddConformer(Chem.Conformer(laid.GetConformer()), assignId=True)


def _cross_ligands(mol: Chem.Mol, i: int) -> dict[int, set[int]] | None:
    """Donor atom -> the atoms of its ligand, for a metal atom i whose four neighbors are on four
    separate ligands; None for a chelate (two donors on one ligand) or a ring through i."""
    out: dict[int, set[int]] = {}
    for nb in mol.GetAtomWithIdx(i).GetNeighbors():
        if any(nb.GetIdx() in comp for comp in out.values()):
            return None
        comp, todo = set(), [nb.GetIdx()]
        while todo:
            a = todo.pop()
            if a not in comp:
                comp.add(a)
                todo += [n.GetIdx() for n in mol.GetAtomWithIdx(a).GetNeighbors() if n.GetIdx() != i]
        out[nb.GetIdx()] = comp
    return out


def _cross_order(mol: Chem.Mol, i: int, pts: list[Point]) -> list[int]:
    """The metal's four neighbors in order round the cross: the SMILES's square-planar stereo
    (@SP1 U, @SP2 4, @SP3 Z shapes, OpenSMILES), else counter-clockwise as CoordGen laid them."""
    a = mol.GetAtomWithIdx(i)
    bonded = [b.GetOtherAtomIdx(i) for b in a.GetBonds()]
    if a.GetChiralTag() == Chem.ChiralType.CHI_SQUAREPLANAR and a.HasProp("_chiralPermutation"):
        perm = _SP_ORDER.get(a.GetUnsignedProp("_chiralPermutation"))
        if perm:
            return [bonded[k] for k in perm]
    c = pts[i]
    return sorted(bonded, key=lambda j: math.atan2(-(pts[j][1] - c[1]), pts[j][0] - c[0]))


def cross_crowding(placed: list[dict[int, Point]], step: float) -> float:
    """How far atoms of different ligands come inside CROSS_CROWDED_PER_BOND x `step` of each
    other, summed (screen coordinates, the layout's own units)."""
    lim = CROSS_CROWDED_PER_BOND * step
    return sum(max(0.0, lim - math.dist(p, q))
               for a, b in itertools.combinations(placed, 2) for p in a.values() for q in b.values())


def _square_planar(mol: Chem.Mol, laid: Chem.Mol) -> None:
    """Redraw each four-coordinate d-block metal with four separate ligands as a cross: each
    ligand laid out alone with CoordGen (as a substituent on the lone metal atom) and turned so
    its bond to the metal lies on its arm, the arms 90° apart, the first nearest CoordGen's own
    direction. Each ligand is then kept as laid out or mirrored about its arm, whichever crowds
    the others least (cross_crowding; ties keep it). CoordGen draws such a metal unevenly
    (Br–Pd 0.88, Pd–P 1.13 bond lengths) and ignores a coordMap round it. `laid` is mol's layout
    copy (dative_as_single), its conformer set. A two-coordinate metal with two separate
    ligands is laid out the same way on two arms 180° apart: a line (Pd(PMe3)2; CoordGen bends
    it when the ligands are abbreviations)."""
    conf = laid.GetConformer()
    for a in laid.GetAtoms():
        i = a.GetIdx()
        if not _arm_metal(laid, i):
            continue
        ligands = _cross_ligands(laid, i)
        step_deg = _ARM_STEP[a.GetDegree()]
        pts = coords(laid)
        c = pts[i]
        order = _cross_order(mol, i, pts)
        d0 = pts[order[0]]
        start = round(math.atan2(-(d0[1] - c[1]), d0[0] - c[0]) / (math.pi / 2)) * math.pi / 2  # on an axis
        options, step = [], 0.0
        for k, donor in enumerate(order):
            keep = sorted(ligands[donor] | {i})
            sub = Chem.RWMol(laid)
            for j in sorted(set(range(laid.GetNumAtoms())) - set(keep), reverse=True):
                sub.RemoveAtom(j)
            rdDepictor.Compute2DCoords(sub)
            sp = coords(sub)
            mi, di = keep.index(i), keep.index(donor)
            step = math.dist(sp[mi], sp[di])
            arm = math.degrees(start) + k * step_deg
            turn = arm - direction_deg(sp[mi], sp[di])
            rel = {old: rotate((sp[new][0] - sp[mi][0], sp[new][1] - sp[mi][1]), turn)
                   for new, old in enumerate(keep) if old != i}
            # mirrored about the arm: rotate onto +x, flip y, rotate back
            flip = {j: rotate((lambda q: (q[0], -q[1]))(rotate(v, -arm)), arm) for j, v in rel.items()}
            options.append([{j: add(c, v) for j, v in o.items()} for o in (rel, flip)])
        best = min(itertools.product((0, 1), repeat=len(options)),
                   key=lambda pick: (round(cross_crowding([o[f] for o, f in zip(options, pick)], step), 6), sum(pick)))
        for o, f in zip(options, best):
            for j, (x, y) in o[f].items():
                conf.SetAtomPosition(j, (x, -y, 0.0))


def chicken_feet(mol: Chem.Mol, laid: Chem.Mol | None = None, fixed=frozenset()) -> None:
    """Redraw each acyclic four-coordinate atom with three terminal heavy-atom neighbours (tBu,
    SiMe3, CF3, CCl3, SnMe3, a drawn-out SO3H) as a "chicken foot": with the bond in at 0°, the
    three others at 120°, 180° and 240°, as tBu is usually drawn, at the median length of their
    own bonds (not a metal drawn as a cross, _square_planar, nor a center with a drawn H). CoordGen skews them (in at 210°, out at 330/60/120°). The user's rule
    (2026-11-25; unmeasured). `laid` is the molecule whose conformer is moved (default mol);
    a center with a terminal atom in `fixed` (pinned to a reference) is left alone, and so is
    one whose new foot overlays another atom (overlaid_atoms; CoordGen's positions kept)."""
    laid = mol if laid is None else laid
    conf = laid.GetConformer()
    ring = laid.GetRingInfo()
    for a in laid.GetAtoms():
        i = a.GetIdx()
        if a.GetDegree() != 4 or ring.NumAtomRings(i) or _arm_metal(laid, i):  # a cross is _square_planar's
            continue
        nbs = list(a.GetNeighbors())
        if any(n.GetAtomicNum() == 1 for n in nbs):  # a drawn H (isobutane's, chloroform's): left alone
            continue
        feet = [n.GetIdx() for n in nbs if n.GetDegree() == 1]
        rest = [n.GetIdx() for n in nbs if n.GetIdx() not in feet]
        if len(feet) != 3 or len(rest) != 1 or any(f in fixed for f in feet):
            continue
        pts = coords(laid)
        c = pts[i]

        def ang(j: int) -> float:
            return direction_deg(c, pts[j])

        theta = ang(rest[0])
        feet.sort(key=lambda j: (ang(j) - theta) % 360)  # keep their order round the center
        r = statistics.median(math.dist(c, pts[j]) for j in feet)
        before = set(overlaid_atoms(laid))
        for j, turn in zip(feet, (120.0, 180.0, 240.0)):
            t = math.radians(theta + turn)
            conf.SetAtomPosition(j, (c[0] + r * math.cos(t), -c[1] + r * math.sin(t), 0.0))
        if (set(overlaid_atoms(laid)) - before) & set(feet):
            for j in feet:
                conf.SetAtomPosition(j, (pts[j][0], -pts[j][1], 0.0))


@contextmanager
def prefer_coordgen(flag: bool):
    """RDKit's Compute2DCoords with CoordGen (True) or its own depictor (False) inside the block; the
    global setting comes back after. RDKit's own depictor holds a coordMap exactly."""
    prev = rdDepictor.GetPreferCoordGen()
    rdDepictor.SetPreferCoordGen(flag)
    try:
        yield
    finally:
        rdDepictor.SetPreferCoordGen(prev)


def pinned_layout(mol: Chem.Mol, coord_map: dict[int, Geometry.Point2D]) -> Chem.Mol:
    """A copy of mol laid out by RDKit's own depictor with the atoms of `coord_map` (RDKit units,
    1.5 A bonds, y up) held exactly."""
    m = Chem.Mol(mol)
    with prefer_coordgen(False):
        rdDepictor.Compute2DCoords(m, coordMap=coord_map)
    _hold(m, coord_map)
    return m


def _hold(m: Chem.Mol, coord_map: dict[int, Geometry.Point2D]) -> None:
    """RDKit sometimes returns coordMap's atoms in their shape but turned (a methacrylate's backbone
    with its ester graft came back near vertical: inbox 2026-12-16, M5 r5 comb_polymer). Fit the
    whole layout back onto them: the best rotation (or mirror image) and translation."""
    conf = m.GetConformer()
    ids = list(coord_map)
    got = [complex(conf.GetAtomPosition(i).x, conf.GetAtomPosition(i).y) for i in ids]
    want = [complex(coord_map[i].x, coord_map[i].y) for i in ids]
    if len(ids) < 2 or max(abs(g - w) for g, w in zip(got, want)) < 1e-3:
        return
    cg, cw = sum(got) / len(got), sum(want) / len(want)
    best = None
    for mirror in (False, True):
        g = [(z - cg).conjugate() if mirror else z - cg for z in got]
        r = sum((w0 - cw) * z.conjugate() for w0, z in zip(want, g))
        if abs(r) < 1e-12:
            continue
        r /= abs(r)  # unit rotation
        err = sum(abs(r * z + cw - w0) for z, w0 in zip(g, want))
        if best is None or err < best[0]:
            best = (err, mirror, r)
    if best is None:
        return
    _, mirror, r = best
    for k in range(m.GetNumAtoms()):
        p = conf.GetAtomPosition(k)
        z = complex(p.x, p.y) - cg
        z = r * (z.conjugate() if mirror else z) + cw
        conf.SetAtomPosition(k, (z.real, z.imag, 0.0))


def layout_2d(mol: Chem.Mol, chicken_foot: bool = True) -> None:
    with prefer_coordgen(True):
        m = dative_as_single(mol)
        if m is mol and any(a.GetAtomicNum() in D_BLOCK for a in mol.GetAtoms()):
            m = Chem.Mol(mol)  # _square_planar reads mol's stereo after laying out its copy
        rdDepictor.Compute2DCoords(m)
        if any(math.isnan(v) for p in m.GetConformer().GetPositions() for v in p):  # CoordGen leaves H-H unplaced
            with prefer_coordgen(False):
                rdDepictor.Compute2DCoords(m)
        _square_planar(mol, m)  # its ligand sub-layouts: CoordGen
        _lone_cross(m)
        if chicken_foot:
            chicken_feet(m)
        take_conformer(mol, m)


def orient(mol: Chem.Mol, rotate_deg: float | str | None = None, flip_h: bool = False,
           flip_v: bool = False, stubs=None) -> None:
    """Rotate (counter-clockwise on screen) and mirror the conformer in place, before
    wedges are assigned. `rotate_deg="auto"` uses auto_rotation(), or with `stubs` the best of
    auto_rotations() whose drawing has no stub bond (_rotation_without_stubs)."""
    pts = coords(mol)
    if rotate_deg == "auto":
        rotate_deg = _rotation_without_stubs(mol, pts, auto_rotations(mol, pts), stubs, flip_h, flip_v)
    if rotate_deg:
        pts = [rotate(p, float(rotate_deg)) for p in pts]
    if flip_h:
        pts = [(-x, y) for x, y in pts]
    if flip_v:
        pts = [(x, -y) for x, y in pts]
    set_coords(mol, pts)


def idx_by_map(mol: Chem.Mol) -> dict[int, int]:
    """Atom map number -> atom index, for the mapped atoms."""
    return {a.GetAtomMapNum(): a.GetIdx() for a in mol.GetAtoms() if a.GetAtomMapNum()}


def atom_name(a: Chem.Atom) -> str:
    """An atom in a message: "C:3" by its map number, else "C (atom 4)" (1-based, SMILES order)."""
    return f"{a.GetSymbol()}:{a.GetAtomMapNum()}" if a.GetAtomMapNum() else f"{a.GetSymbol()} (atom {a.GetIdx() + 1})"


def has_atom_prop(mol: Chem.Mol, prop: str) -> bool:
    """Whether any atom carries `prop` (a feature's parse-time mark)."""
    return any(a.HasProp(prop) for a in mol.GetAtoms())


def _idx_by_map(mol: Chem.Mol, mp: int) -> int:
    for a in mol.GetAtoms():
        if a.GetAtomMapNum() == mp:
            return a.GetIdx()
    raise ValueError(f"no atom has map number {mp}")


def side_of(mol: Chem.Mol, start: int, other: int) -> set[int]:
    """Atoms of an RDKit mol reached from `start` without crossing bond start-other (`other`
    among them if the bond is in a ring). molecule_side_of is the same walk on a Molecule, which
    never enters `other` at all."""
    return reach(start, lambda u: (nb.GetIdx() for nb in mol.GetAtomWithIdx(u).GetNeighbors()),
                 lambda u, w: (u, w) != (start, other))


def reached_without(mol: Chem.Mol, start: int, block: int) -> set[int]:
    """Atoms of an RDKit mol reached from `start` without entering `block` (molecule_side_of's walk
    on the RDKit mol)."""
    return reach(start, lambda u: (nb.GetIdx() for nb in mol.GetAtomWithIdx(u).GetNeighbors()),
                 lambda u, w: w != block)


def molecule_side_of(m: Molecule, start: int, block: int) -> set[int]:
    """Atoms of a Molecule reached from `start` without entering `block` (side_of's walk on the
    drawn molecule; for a ring bond, `block` stays out)."""
    return reach(start, lambda u: (w for w, _ in m.neighbors(u)), lambda u, w: w != block)


def _wedges_to_tags(mol: Chem.Mol) -> None:
    """A molfile's stored wedges become chiral tags (for the current coordinates), and the stored
    marks are dropped, so _stereo works the wedges out again (WedgeMolBonds). Needed before the
    drawing is mirrored, in whole or in part."""
    if not any(b.HasProp("_MolFileBondStereo") for b in mol.GetBonds()):
        return
    Chem.ReapplyMolBlockWedging(mol)
    Chem.AssignChiralTypesFromBondDirs(mol)
    for b in mol.GetBonds():
        b.SetBondDir(Chem.BondDir.NONE)
        b.ClearProp("_MolFileBondStereo")


def flip_about(mol: Chem.Mol, m: int, n: int) -> None:
    """Mirror the side of acyclic bond m-n (atom maps) with fewer atoms (n's side on a tie) across
    the line through m and n, in place: lengths and angles at m and n are kept. Run before wedges
    are assigned (_stereo works them out from the chiral tags)."""
    key = f"flip_about {m}-{n}"
    try:
        i, j = _idx_by_map(mol, m), _idx_by_map(mol, n)
    except ValueError as e:
        raise ValueError(f"{key}: {e}") from None
    if mol.GetBondBetweenAtoms(i, j) is None:
        raise ValueError(f"{key}: atoms {m} and {n} are not bonded")
    side_i = side_of(mol, i, j)
    if j in side_i:
        raise ValueError(f"{key}: a ring bond (only an acyclic bond splits the molecule in two)")
    side_j = side_of(mol, j, i)
    move = side_i if len(side_i) < len(side_j) else side_j
    pts = coords(mol)
    a, b = pts[i], pts[j]
    set_coords(mol, [reflect(p, a, b) if k in move else p for k, p in enumerate(pts)])


# --------------------------------------------------------------------------- output


def _wedge_kind(mol: Chem.Mol, marks: dict[int, tuple[str, int]], c: int, n: int) -> str | None:
    """"wedge" or "hash" for a mark on bond c-n with its narrow end at c, the one whose stereo
    (with the other `marks` and the coordinates) gives back mol's chiral tags; None if neither
    does (c isn't a stereocenter, or its stereo needs a mark that's missing)."""
    ref = Chem.Mol(mol)
    Chem.AssignStereochemistry(ref, cleanIt=True, force=True)
    if ref.GetAtomWithIdx(c).GetChiralTag() == Chem.ChiralType.CHI_UNSPECIFIED:
        return None
    want = Chem.MolToSmiles(ref)
    target = mol.GetBondBetweenAtoms(c, n).GetIdx()
    for d, kind in ((Chem.BondDir.BEGINWEDGE, "wedge"), (Chem.BondDir.BEGINDASH, "hash")):
        w = Chem.RWMol(mol)
        for b in w.GetBonds():
            b.SetBondDir(Chem.BondDir.NONE)
            b.ClearProp("_MolFileBondStereo")
        for bi, (k, narrow) in marks.items():
            if bi != target:  # every mark's narrow end is its bond's begin atom (_stereo)
                w.GetBondWithIdx(bi).SetBondDir(_DIR_FOR[k])
        bond = w.GetBondBetweenAtoms(c, n)
        if bond.GetBeginAtomIdx() != c:  # RDKit bonds can't be reversed in place
            bt, arom = bond.GetBondType(), bond.GetIsAromatic()
            w.RemoveBond(c, n)
            w.AddBond(c, n, bt)
            bond = w.GetBondBetweenAtoms(c, n)
            bond.SetIsAromatic(arom)
        bond.SetBondDir(d)
        t = w.GetMol()
        t.UpdatePropertyCache(strict=False)
        for a in t.GetAtoms():
            a.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
        Chem.AssignChiralTypesFromBondDirs(t)
        Chem.AssignStereochemistry(t, cleanIt=True, force=True)
        if Chem.MolToSmiles(t) == want:
            return kind
    return None


def _wedge_on(mol: Chem.Mol, marks: dict[int, tuple[str, int]], wedge_on, flat=()) -> dict[int, tuple[str, int]]:
    """`marks` with each (c, n) of `wedge_on` (atom maps) drawn on bond c-n, narrow end at c, wedge
    or hash as the stereo needs; c's other marks are dropped. A named center still waiting for its
    turn keeps its old marks, so a center whose stereo is defined by another one can be judged."""
    def name(i):
        return mol.GetAtomWithIdx(i).GetAtomMapNum()
    todo = []
    for c_map, n_map in wedge_on:
        key = f"wedge_on {c_map}-{n_map}"
        try:
            c, n = _idx_by_map(mol, c_map), _idx_by_map(mol, n_map)
        except ValueError as e:
            raise ValueError(f"{key}: {e}") from None
        bond = mol.GetBondBetweenAtoms(c, n)
        if bond is None:
            raise ValueError(f"{key}: atoms {c_map} and {n_map} are not bonded")
        if c in flat:
            raise ValueError(f"{key}: atom {c_map} is in the chair ring, whose drawing already shows its stereo")
        todo.append((key, c, n, bond.GetIdx()))
    centers = {c for _, c, _, _ in todo}
    for key, c, n, bi in todo:
        st = marks.get(bi)
        if st and st[1] != c and st[1] not in centers:
            raise ValueError(f"{key}: the bond carries stereocenter {name(st[1])}'s mark; give that center a "
                             f"wedge_on of its own (both centers named)")
    # Old marks stay until their bond is judged, even on a bond named for another center: RDKit can
    # put two centers' marks on exactly the bonds wedge_on names, and each center is judged
    # against the other's stereo (inbox 2026-12-04, penicillin amine with CO2t-Bu abbreviated).
    out = dict(marks)
    pending = list(todo)
    for _ in range(2):  # a second pass for a center judged before the one that defines it
        left = []
        for key, c, n, bi in pending:
            trial = {b: st for b, st in out.items() if st[1] != c and b != bi}
            kind = _wedge_kind(mol, trial, c, n)
            if kind is None:
                left.append((key, c, n, bi))
                continue
            out = trial | {bi: (kind, c)}
        pending = left
        if not pending:
            break
    if pending:
        key, c, n, _ = pending[0]
        ref = Chem.Mol(mol)
        Chem.AssignStereochemistry(ref, cleanIt=True, force=True)
        if ref.GetAtomWithIdx(c).GetChiralTag() == Chem.ChiralType.CHI_UNSPECIFIED:
            raise ValueError(f"{key}: atom {name(c)} is not a stereocenter (no wedge or hash on that bond "
                             "draws the SMILES's stereo)")
        raise ValueError(f"{key}: neither a wedge nor a hash on bond {name(c)}-{name(n)}, with the other "
                         "marks, draws the SMILES's stereo; name a different neighbor")
    return out


def _stereo(mol: Chem.Mol, wedge_on=None, flat=()) -> dict[int, tuple[str, int]]:
    """bond idx -> (kind, narrow-end atom idx). `flat`: atoms no mark starts at (a chair's ring).
    `wedge_on`: (center, neighbor) atom-map pairs (_wedge_on)."""
    out = {bi: st for bi, st in _marks(mol).items() if st[1] not in flat}
    from .bicyclic import CAGE_WEDGE  # a cage template's own wedges (flat norbornane's bridge)
    for b in mol.GetBonds():
        if b.HasProp(CAGE_WEDGE):
            out[b.GetIdx()] = ("wedge", b.GetIntProp(CAGE_WEDGE))
    return _wedge_on(mol, out, wedge_on, set(flat)) if wedge_on else out


def _marks(mol: Chem.Mol) -> dict[int, tuple[str, int]]:
    out = {}
    for b in mol.GetBonds():
        props = b.GetPropsAsDict(includePrivate=True, includeComputed=False)
        kind = _MOLFILE_STEREO.get(props.get("_MolFileBondStereo"))
        if kind:
            out[b.GetIdx()] = (kind, b.GetBeginAtomIdx())
    if out:
        return out
    if not any(a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED for a in mol.GetAtoms()):
        return out
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    wm = Chem.Mol(mol)
    Chem.WedgeMolBonds(wm, wm.GetConformer())
    for b in wm.GetBonds():
        kind = _RDKIT_DIR.get(b.GetBondDir())
        if kind:
            out[b.GetIdx()] = (kind, b.GetBeginAtomIdx())
    return _marks_on_labels(mol, out)


def _label_rank(a: Chem.Atom) -> int:
    """How much a stereocenter's mark wants this neighbour: a heteroatom 2, a label (abbreviation,
    generic atom) 1, carbon or H 0."""
    z = a.GetAtomicNum()
    return 2 if z not in (0, 1, 6) else 1 if z == 0 else 0


def _marks_on_labels(mol: Chem.Mol, marks: dict[int, tuple[str, int]]) -> dict[int, tuple[str, int]]:
    """RDKit's marks, each moved from a bond to a carbon onto the center's acyclic bond to a
    heteroatom or label when it has one (r4 inversion, user 2026-12-04: (R)-1-phenylethanol's wedge on
    C-CH3 beside its mesylate's on C-OMs; the mark on the bond that changes reads best). The kind is
    worked out again (_wedge_kind). A mark on an H (show_h) stays; the new bond must not touch another
    stereocenter or carry a mark; wedge_on still decides last."""
    centers = {st[1] for st in marks.values()}
    marked_atoms = {i for bi, st in marks.items() for i in (mol.GetBondWithIdx(bi).GetBeginAtomIdx(),
                                                            mol.GetBondWithIdx(bi).GetEndAtomIdx())}
    out = dict(marks)
    for bi, (kind, c) in list(marks.items()):
        bond = mol.GetBondWithIdx(bi)
        if _label_rank(bond.GetOtherAtom(mol.GetAtomWithIdx(c))) > 0 or bond.GetOtherAtom(mol.GetAtomWithIdx(c)).GetAtomicNum() == 1:
            continue
        if sum(1 for st in out.values() if st[1] == c) != 1:
            continue
        best = sorted((b for b in mol.GetAtomWithIdx(c).GetBonds()
                       if b.GetIdx() != bi and not b.IsInRing() and b.GetBondType() == Chem.BondType.SINGLE
                       and _label_rank(b.GetOtherAtom(mol.GetAtomWithIdx(c))) > 0
                       and b.GetOtherAtomIdx(c) not in centers and b.GetOtherAtomIdx(c) not in marked_atoms),
                      key=lambda b: (-_label_rank(b.GetOtherAtom(mol.GetAtomWithIdx(c))), b.GetIdx()))
        if not best:
            continue
        trial = {b: st for b, st in out.items() if b != bi}
        n = best[0].GetOtherAtomIdx(c)
        new = _wedge_kind(mol, trial, c, n)
        if new is not None:
            out = trial | {best[0].GetIdx(): (new, c)}
    return out


def layout_scale(mol: Chem.Mol, bond_length: float) -> float:
    """pt per layout unit: the median bond becomes `bond_length`. A 1.5 A layout (RDKit,
    templates/) maps exactly, so a template keeps ChemDraw's page positions; the median of
    slightly uneven bonds would drift far atoms by ~0.03 pt."""
    pts = coords(mol)
    lengths = [math.dist(pts[b.GetBeginAtomIdx()], pts[b.GetEndAtomIdx()]) for b in mol.GetBonds()]
    med = statistics.median(lengths) if lengths else STANDARD_BOND  # a lone atom (Br⁻ template): 1.5 A units
    return bond_length / (STANDARD_BOND if abs(med / STANDARD_BOND - 1) < 0.002 else med)


def atom_ids(mol: Chem.Mol) -> list[str]:
    """Each atom's Atom.id: its map number, else idx + 1. An unmapped atom whose idx + 1 is one of
    the molecule's map numbers (C[C:1]C: idx 0) takes the next number no atom uses, so ids stay
    unique in mixed mapped / unmapped species (inbox 2026-12-02)."""
    maps = {a.GetAtomMapNum() for a in mol.GetAtoms()} - {0}
    taken = maps | {a.GetIdx() + 1 for a in mol.GetAtoms() if not a.GetAtomMapNum() and a.GetIdx() + 1 not in maps}
    out, nxt = [], max(taken | {0}) + 1
    for a in mol.GetAtoms():
        n = a.GetAtomMapNum() or a.GetIdx() + 1
        if not a.GetAtomMapNum() and n in maps:
            n, nxt = nxt, nxt + 1
        out.append(str(n))
    return out


def to_molecule(mol: Chem.Mol, name: str, bond_length: float, scale: float | None = None,
                depth: dict[int, float] | None = None, geometric_stereo: set[int] | None = None,
                wedge_on: list[tuple[int, int]] | None = None) -> Molecule:
    """`scale` (pt per layout unit) defaults to layout_scale(); aligned species pass their
    reference's, so shared atoms land on the same pt coordinates. `depth`: atom idx -> Atom.z
    (chairs). `geometric_stereo`: atoms whose stereo the drawn geometry already shows (a chair's
    ring, a cage's flat atoms): no wedge starts there. `wedge_on`: (center, neighbor) atom maps whose bond carries the center's mark."""
    k = layout_scale(mol, bond_length) if scale is None else scale
    pts = [(x * k, y * k) for x, y in coords(mol)]
    stereo = _stereo(mol, wedge_on, geometric_stereo or ())
    ids = atom_ids(mol)
    atoms = []
    for a in mol.GetAtoms():
        i = a.GetIdx()
        mp = a.GetAtomMapNum() or None
        show, key = _alias_label(a)
        show = show or a.HasProp(POLY_GEND_C)
        info = label_info(a) if key else None
        element = info.element if info and a.GetAtomicNum() == 0 else a.GetSymbol()
        if info is not None and info.kind == "text":  # no chemistry: drawn on its stand-in, which keeps its element
            info = replace(info, element=element)
        end = a.GetProp(POLY_END) if a.HasProp(POLY_END) else None
        if end:  # a chain end: drawn as an unlabeled bond end, written as ChemDraw's (a carbon, or a wavy ECP)
            atoms.append(Atom(i, ids[i], "C", pts[i][0], pts[i][1], map=mp, end=end,
                              seg=a.GetIntProp(POLY_SEG) if a.HasProp(POLY_SEG) else None, z=(depth or {}).get(i, 0.0),
                              **_poly_props(a)))
            continue
        lp, rad = nonbonding(a)
        if key:  # a label stands for its whole group: RDKit's radicals on a template's Sn (SnBu3,
            rad = 0  # one drawn bond) are not electrons to draw, nor a carbene's pair
            lp = _label_lone_pairs(info, a.GetFormalCharge())
        singlet = not key and rad != a.GetNumRadicalElectrons()
        if a.GetAtomicNum() in D_BLOCK:  # a metal's unpaired d electrons are not drawn (Cu(II): no dot)
            rad, singlet = 0, False
        atoms.append(Atom(i, ids[i], element, pts[i][0], pts[i][1],
                          a.GetFormalCharge(), 0 if key else a.GetTotalNumHs(includeNeighbors=False), mp,
                          show, key, info, rad, lp, singlet=singlet,
                          z=(depth or {}).get(i, 0.0), seg=a.GetIntProp(POLY_SEG) if a.HasProp(POLY_SEG) else None,
                          **_poly_props(a),
                          lewis_shape=a.GetProp(LEWIS_SHAPE_PROP) if a.HasProp(LEWIS_SHAPE_PROP) else None,
                          pair_dir=_pair_dir(a)))
    bonds = []
    for b in mol.GetBonds():
        order = BOND_ORDER.get(b.GetBondType())
        if order is None:
            raise ValueError(f"Unsupported bond type {b.GetBondType()} (bond {b.GetIdx() + 1})")
        a, e = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        kind = None
        if b.GetIdx() in stereo:
            kind, narrow = stereo[b.GetIdx()]
            a, e = narrow, (e if narrow == a else a)
        bonds.append(Bond(b.GetIdx(), a, e, order, kind, b.IsInRing(), ts=b.GetProp(TS_PROP) if b.HasProp(TS_PROP) else None))
    rings = [list(r) for r in Chem.GetSymmSSSR(mol)]
    m = Molecule(name, atoms, bonds, rings)
    from . import features
    for f in features.FEATURES:  # each feature's marks drawn from its props (haptic, atrop)
        if f.finish is not None:
            f.finish(mol, m)
    return m


def _pair_dir(a: Chem.Atom) -> Point | None:
    """bicyclic.PAIR_DIR (deg ccw, y up) as a unit vector, y down."""
    from .bicyclic import PAIR_DIR
    if not a.HasProp(PAIR_DIR):
        return None
    t = math.radians(a.GetDoubleProp(PAIR_DIR))
    return (math.cos(t), -math.sin(t))


def _label_lone_pairs(info: abbrev.LabelInfo | None, charge: int) -> int:
    """Lone pairs of a charged composed label's heteroatom (TfO-: the O- in its SMILES, 3), so a
    curved arrow can start at lp(k); 0 for any other label (its electrons are not drawn)."""
    if not charge or info is None or info.kind != "composed" or not info.smiles:
        return 0
    m = Chem.MolFromSmiles(info.smiles)
    hits = [x for x in m.GetAtoms() if x.GetSymbol() == info.element and x.GetFormalCharge() == charge] if m else []
    if len(hits) != 1:
        return 0
    Chem.Kekulize(m, clearAromaticFlags=True)
    return lone_pairs(hits[0])


def valence_electrons(a: Chem.Atom) -> int:
    return Chem.GetPeriodicTable().GetNOuterElecs(a.GetAtomicNum())


def bond_order_sum(a: Chem.Atom) -> int:
    """Electrons the atom puts into its bonds: the bond orders to every neighbor, plus one per
    implicit or counted H. A dative bond's pair is all the donor's (2) and none of the acceptor's,
    so P in P->[Pd] keeps no lone pair and Pd keeps its d electrons."""
    def share(b: Chem.Bond) -> int:
        if b.GetBondType() == Chem.BondType.DATIVE:
            return 2 if b.GetBeginAtomIdx() == a.GetIdx() else 0
        return BOND_ORDER[b.GetBondType()]
    return sum(share(b) for b in a.GetBonds()) + a.GetTotalNumHs(includeNeighbors=False)


def lone_pairs(a: Chem.Atom) -> int:
    """Nonbonding electron pairs: (V - formal charge - bond orders - radicals) / 2, for a
    Kekulé mol (H has none; dummy atoms none)."""
    if a.GetAtomicNum() in (0, 1) and a.GetFormalCharge() >= 0:
        return 0
    n = valence_electrons(a) - a.GetFormalCharge() - bond_order_sum(a) - a.GetNumRadicalElectrons()
    return max(0, n // 2)




def nonbonding(a: Chem.Atom) -> tuple[int, int]:
    """(lone pairs, unpaired electrons). RDKit reads [CH2], Cl[C]Cl and [N] as two radicals;
    unless the atom is a declared triplet (TRIPLET_PROP), they are a singlet carbene's or
    nitrene's lone pair."""
    rad = a.GetNumRadicalElectrons()
    if rad == 2 and not a.HasProp(TRIPLET_PROP):
        return lone_pairs(a) + 1, 0
    return lone_pairs(a), rad


def _alias_label(a: Chem.Atom, reg: abbrev.Registry | None = None) -> tuple[bool, str | None]:
    """(explicit carbon label, abbreviation key). An abbreviation comes from condense (atomLabel)
    or a molfile alias naming a registry group or formula (OMe on the O, as cdxml_to_molfile
    writes ChemDraw nicknames). A carbon alias that is its own label (CH3, H3C, ...) shows the
    carbon. Any other alias is a condensed label we don't draw."""
    if a.HasProp("atomLabel") and a.GetAtomicNum() == 0:
        return False, a.GetProp("atomLabel")
    if not a.HasProp("molFileAlias"):
        return False, None
    alias = a.GetProp("molFileAlias")
    reg = reg or abbrev.default()
    e = reg.get(alias)
    if e is None and _CARBON_ALIAS.fullmatch(alias) is None:
        # (a template's stand-in atom has implicit H for the atoms the label holds: not checked)
        info = composed_info(alias, a.GetSymbol(), a.GetDegree(), None, reg)
        if info is not None:  # a composed label read from a template (ring NTs, abbrev_2_x*)
            if not a.HasProp(ABBREV_PROP):
                a.SetProp(ABBREV_PROP, info.to_prop())
            return False, alias
    if e is not None and e.kind == "text":  # a text label on its stand-in atom (L, dppf: ligands_x*)
        if not a.HasProp(ABBREV_PROP):
            a.SetProp(ABBREV_PROP, abbrev.info(alias, reg).to_prop())
        return False, alias
    if e is not None and e.smiles:
        if abbrev_element(alias, reg) != a.GetSymbol():
            raise ValueError(f"atom {a.GetIdx() + 1}: alias {alias!r} attaches through "
                             f"{abbrev_element(alias, reg)}, not {a.GetSymbol()}")
        if not a.HasProp(ABBREV_PROP):
            a.SetProp(ABBREV_PROP, abbrev.info(alias, reg).to_prop())
        return False, alias
    if a.GetSymbol() == "C" and _CARBON_ALIAS.fullmatch(alias):
        n_h = int(re.sub(r"\D", "", alias) or ("1" if "H" in alias else "0"))
        if n_h != a.GetTotalNumHs(includeNeighbors=False):
            raise ValueError(f"atom {a.GetIdx() + 1}: alias {alias!r} but the carbon has "
                             f"{a.GetTotalNumHs(includeNeighbors=False)} H")
        if a.GetDegree() > 1:
            raise ValueError(f"atom {a.GetIdx() + 1}: alias {alias!r} on a carbon with {a.GetDegree()} bonds: "
                             "ChemDraw's CH2 / CH labels on internal carbons are not measured, "
                             "so they aren't drawn; remove the alias (the carbon is drawn as a vertex)")
        return True, None
    raise ValueError(f"atom {a.GetIdx() + 1}: alias {alias!r} is a nickname or condensed label we don't "
                     f"draw; define it under the spec's `abbreviations:` (references/schema/schemes.md)")


def composed_info(key: str, element: str, degree: int, n_h: int | None = None,
                  reg: abbrev.Registry | None = None) -> abbrev.LabelInfo | None:
    """LabelInfo of a composed label read back from its key (a molfile alias on its heteroatom:
    NTs on a ring N): the element's token, an H count (checked against `n_h` when given), then
    registry groups with counts; None when the key doesn't read that way."""
    reg = reg or abbrev.default()
    try:
        toks = abbrev.tokenize(key, reg)
    except ValueError:
        return None
    if not toks or toks[0].element != element or toks[0].count != 1:
        return None
    rest = toks[1:]
    h = 0
    if rest and rest[0].element == "H":
        h, rest = rest[0].count, rest[1:]
    groups = []
    for t in rest:
        name = t.inner[0].key if t.inner and len(t.inner) == 1 and t.inner[0].count == 1 else t.key
        e = reg.get(name)
        if e is None or e.kind != "group":
            return None
        groups += [e.smiles] * t.count
    if not groups or (n_h is not None and h != n_h):
        return None
    info = abbrev.info(key, reg, element=element)
    return replace(info, kind="composed", smiles=_composed_smiles(element, h, groups, degree))


def label_info(a: Chem.Atom) -> abbrev.LabelInfo:
    """The LabelInfo condense stored on a collapsed atom, else the registry's for its key."""
    if a.HasProp(ABBREV_PROP):
        return abbrev.LabelInfo.from_prop(a.GetProp(ABBREV_PROP))
    key = a.GetProp("atomLabel") if a.HasProp("atomLabel") else a.GetProp("molFileAlias")
    return abbrev.info(key, element=a.GetSymbol() if a.GetAtomicNum() else None)


def show_carbons(m: Molecule, which: str | list[str | int] | None) -> Molecule:
    """Label carbons: "terminal" (degree <= 1) or a list of atom ids (the atom-map number if
    set, else the 1-based atom index) of terminal carbons. None / "none" leaves the rest as they are:
    a carbon whose only neighbour is a metal (_METALS: Ru=CH2, Pd-CH3) is labeled whatever `which`
    says (user decision 2026-12-01)."""
    for a in m.atoms:
        if a.element == "C" and not a.abbrev and not a.generic and m.degree(a.idx) == 1:
            j = m.neighbors(a.idx)[0][0]
            if m.atoms[j].element in _METAL_SYMBOLS:
                a.show_label = True
    if which in (None, "none"):
        return m
    ids = None if isinstance(which, str) else {str(x) for x in which}
    if which != "terminal" and ids is None:
        raise ValueError(f"show_carbons must be 'none', 'terminal' or a list of atom ids, not {which!r}")
    if ids is not None:
        unknown = ids - {a.id for a in m.atoms if a.element == "C"}
        if unknown:
            raise ValueError(f"show_carbons: no carbon with id {', '.join(sorted(unknown))} in {m.name}")
        inner = sorted(a.id for a in m.atoms if a.id in ids and m.degree(a.idx) > 1)
        if inner:
            raise ValueError(f"show_carbons: carbon {', '.join(inner)} in {m.name} is not terminal; ChemDraw's "
                             "CH2 / CH labels on internal carbons are not measured, so they "
                             "aren't drawn: list terminal carbons only, or use show_carbons: terminal")
    for a in m.atoms:
        if a.element == "C" and m.degree(a.idx) <= 1 and (which == "terminal" or a.id in ids):
            a.show_label = True
    return m


def abbrev_element(label: str, reg: abbrev.Registry | None = None) -> str:
    """Element of the atom an abbreviation attaches through (OMe: O, CO2Me: C, Ph: C)."""
    e = (reg or abbrev.default()).get(label)
    if e is None or not e.smiles:
        raise ValueError(f"{label!r} is not a group or formula abbreviation")
    return abbrev.attachment_element(e)


def condense(mol: Chem.Mol, labels: list[str] | None, name: str = "",
             reg: abbrev.Registry | None = None) -> Chem.Mol:
    """Collapse each named group or formula (`labels`, registry keys) to one dummy atom carrying
    atomLabel and its abbrev.LabelInfo, at the attachment atom (its index, coordinates and
    atom-map number are kept). Groups are found by RDKit rdAbbreviations on an aromatic copy (its
    patterns are aromatic); the Kekulé bonds drawn are those of `mol`. Every label must be found.
    rdAbbreviations misses a group attached by a dative bond (PMe3 on Pd), so the copy has its
    dative bonds made single; the drawn bond stays dative. Then compose() merges heteroatoms with
    their collapsed groups (OTBS, NHBoc, ring NTs)."""
    reg = reg or abbrev.default()
    for a in mol.GetAtoms():  # molfile aliases naming a spec's own entries carry its texts
        if a.HasProp("molFileAlias") and reg.get(a.GetProp("molFileAlias")) is not None:
            a.SetProp(ABBREV_PROP, abbrev.info(a.GetProp("molFileAlias"), reg).to_prop())
    if not labels:
        return mol
    text = [lab for lab in labels if reg.get(lab) is not None and reg.get(lab).kind == "text"]
    if text:
        raise ValueError(f"{name}: abbreviate {', '.join(text)}: a text label has no structure to collapse; "
                         "draw it on a stand-in atom with `labels:` (references/schema/schemes.md)")
    found = _find_groups(mol, labels, reg)
    missing = [lab for lab in labels if lab not in {sg.GetProp("LABEL") for sg in found}]
    retry = {lab: _formula_groups(lab, reg) for lab in missing}
    if missing and all(retry.values()):  # OTf on a free triflate: find its Tf; compose makes the OTf label
        labels = [lab for lab in labels if lab not in missing] + sorted({g for gs in retry.values() for g in gs})
        found = _find_groups(mol, labels, reg)
        if set(labels) <= {sg.GetProp("LABEL") for sg in found}:
            out = compose(_collapse(mol, found, reg), reg, whole=set(missing))
            if set(missing) <= {a.GetProp("atomLabel") for a in out.GetAtoms() if a.HasProp("atomLabel")}:
                return out
    if missing:
        raise ValueError(f"{name}: abbreviate {', '.join(missing)}: no such terminal group in the structure")
    return compose(_collapse(mol, found, reg), reg)


def _find_groups(mol: Chem.Mol, labels: list[str], reg: abbrev.Registry) -> list:
    """rdAbbreviations' substance groups for `labels` in `mol` (see condense)."""
    defs = rdAbbreviations.ParseAbbreviations("\n".join(f"{lab} {reg.get(lab).smiles}" for lab in labels))
    ar = Chem.Mol(dative_as_single(mol))
    Chem.SetAromaticity(ar)
    return list(Chem.GetMolSubstanceGroups(rdAbbreviations.LabelMolAbbreviations(ar, defs, maxCoverage=1.0)))


def _formula_groups(label: str, reg: abbrev.Registry) -> list[str]:
    """The registry groups of a formula label read as its attachment element plus groups (OTf: [Tf]);
    [] when it doesn't read that way."""
    e = reg.get(label)
    if e is None or e.kind != "formula":
        return []
    try:
        toks = abbrev.tokenize(label, reg)
    except ValueError:
        return []
    if len(toks) < 2 or toks[0].element is None or toks[0].count != 1:
        return []
    out = []
    for t in toks[1:]:
        g = reg.get(t.key)
        if t.element is not None or g is None or g.kind != "group":
            return []
        out.append(t.key)
    return out


def _collapse(mol: Chem.Mol, found: list, reg: abbrev.Registry) -> Chem.Mol:
    """Each found group as one dummy atom at its attachment atom (see condense)."""
    rw = Chem.RWMol(mol)
    drop = []
    for sg in found:
        group = set(sg.GetAtoms())
        attach = next(i for i in group
                      if any(n.GetIdx() not in group for n in mol.GetAtomWithIdx(i).GetNeighbors()))
        dummy = Chem.Atom(0)
        dummy.SetNoImplicit(True)
        dummy.SetProp("atomLabel", sg.GetProp("LABEL"))
        dummy.SetProp(ABBREV_PROP, abbrev.info(sg.GetProp("LABEL"), reg).to_prop())
        dummy.SetAtomMapNum(mol.GetAtomWithIdx(attach).GetAtomMapNum())  # aligned species keep the label in place
        _keep_seg(mol.GetAtomWithIdx(attach), dummy)
        rw.ReplaceAtom(attach, dummy)
        drop += [i for i in group if i != attach]
    for i in sorted(drop, reverse=True):
        rw.RemoveAtom(i)
    out = rw.GetMol()
    Chem.SanitizeMol(out, SANITIZE_OPS)
    return out


def _keep_seg(src: Chem.Atom, dummy: Chem.Atom) -> None:
    """A collapsed label stays in its polymer segment, repeat and chain."""
    for prop in (POLY_SEG, POLY_REP, POLY_CHAIN):
        if src.HasProp(prop):
            dummy.SetIntProp(prop, src.GetIntProp(prop))


def _poly_props(a: Chem.Atom) -> dict:
    """Atom fields from a polymer atom's repeat and chain props (polymer.py)."""
    return {"rep": a.GetIntProp(POLY_REP) if a.HasProp(POLY_REP) else None,
            "chain": a.GetIntProp(POLY_CHAIN) if a.HasProp(POLY_CHAIN) else 0}


def _composable(a: Chem.Atom) -> bool:
    """A heteroatom that can take its groups into its label: not C or H, not a d-block metal
    (Pd keeps its Ph and PPh3 bonds: metals_x*), uncharged, no unpaired electrons."""
    return (a.GetAtomicNum() not in (0, 1, 6) and a.GetAtomicNum() not in D_BLOCK
            and not a.GetFormalCharge() and not a.GetNumRadicalElectrons())


def _free_anion(a: Chem.Atom) -> bool:
    """A free anion's heteroatom that takes its one group into its label (TfO-, AcO-, TsO-, MsO-):
    charge -1, no H, no unpaired electrons, exactly one bond. compose() checks the bond is to a group."""
    return (a.GetAtomicNum() not in (0, 1, 6) and a.GetAtomicNum() not in D_BLOCK
            and a.GetFormalCharge() == -1 and not a.GetNumRadicalElectrons()
            and not a.GetTotalNumHs() and a.GetDegree() == 1)


def compose(mol: Chem.Mol, reg: abbrev.Registry | None = None, whole: set[str] = frozenset()) -> Chem.Mol:
    """§3.5 composition: a heteroatom (_composable) bonded to collapsed groups (registry kind
    group) and to one or two other atoms (the skeleton) becomes one labeled atom: element, H count,
    then the groups (abbrev.compose: NHBoc, OTBS, SnBu3, P(t-Bu)3, ring NTs). Its LabelInfo holds
    the merged atoms as SMILES with [*:k] for its k-th skeleton bond, by neighbor index. A free
    anion (_free_anion: O- with one group, no skeleton) becomes one charged label too (TfO-). A molecule
    that is all one formula label asked for (`whole`: a free PPh3, inbox 2026-12-16, M5 r5 cycle_branch)
    becomes that label, with no bonds."""
    reg = reg or abbrev.default()

    def group_key(n: Chem.Atom) -> str | None:
        if n.GetAtomicNum() or not n.HasProp("atomLabel") or not n.HasProp(ABBREV_PROP):
            return None
        info = abbrev.LabelInfo.from_prop(n.GetProp(ABBREV_PROP))
        return info.key if info.kind == "group" else None

    rw = Chem.RWMol(mol)
    drop = []
    for a in mol.GetAtoms():
        free = _free_anion(a)
        if not (_composable(a) or free):
            continue
        nbs = sorted(a.GetNeighbors(), key=lambda n: n.GetIdx())
        groups = [n for n in nbs if group_key(n)]
        skeleton = [n for n in nbs if not group_key(n)]
        alone = not skeleton and groups and abbrev.compose(a.GetSymbol(), a.GetTotalNumHs(includeNeighbors=False),
                                                           [group_key(g) for g in groups], reg) in whole
        if not groups or not (1 <= len(skeleton) <= COMPOSE_MAX_SKELETON or free and not skeleton and len(groups) == 1
                              or alone):
            continue
        if any(mol.GetBondBetweenAtoms(a.GetIdx(), g.GetIdx()).GetBondType() != Chem.BondType.SINGLE for g in groups):
            continue
        n_h = a.GetTotalNumHs(includeNeighbors=False)
        keys = [group_key(g) for g in groups]
        key = abbrev.compose(a.GetSymbol(), n_h, keys, reg)
        donor = [mol.GetBondBetweenAtoms(a.GetIdx(), n.GetIdx()).GetBondType() == Chem.BondType.DATIVE
                 for n in skeleton]  # a donor's dative bond (PhNH2->Pd) stays dative: N keeps its valence
        smiles = _composed_smiles(a.GetSymbol(), n_h, [reg.get(k).smiles for k in keys], len(skeleton),
                                  a.GetFormalCharge(), donor)
        info = replace(abbrev.info(key, reg, element=a.GetSymbol()), kind="composed", smiles=smiles)
        dummy = Chem.Atom(0)
        dummy.SetNoImplicit(True)
        dummy.SetFormalCharge(a.GetFormalCharge())  # a free anion's sign (TfO-) stays on its label
        dummy.SetProp("atomLabel", key)
        dummy.SetProp(ABBREV_PROP, info.to_prop())
        dummy.SetAtomMapNum(a.GetAtomMapNum())
        _keep_seg(a, dummy)
        rw.ReplaceAtom(a.GetIdx(), dummy)
        drop += [g.GetIdx() for g in groups]
    if not drop:
        return mol
    for i in sorted(drop, reverse=True):
        rw.RemoveAtom(i)
    out = rw.GetMol()
    Chem.SanitizeMol(out, SANITIZE_OPS)
    return out


def _composed_smiles(element: str, n_h: int, groups: list[str], n_outer: int, charge: int = 0,
                     dative: list[bool] | None = None) -> str:
    """The merged atoms of a composed label: the heteroatom with its H and `charge`, each group's
    SMILES bonded by its `*`, and [*:1]..[*:n] for the skeleton bonds (none for a free anion).
    `dative[k-1]`: skeleton bond k is a dative bond from the heteroatom ([*:1]<-N, a donor on a metal)."""
    rw = Chem.RWMol()
    x = rw.AddAtom(Chem.Atom(element))
    rw.GetAtomWithIdx(x).SetNumExplicitHs(n_h)
    rw.GetAtomWithIdx(x).SetFormalCharge(charge)
    rw.GetAtomWithIdx(x).SetNoImplicit(True)
    for k in range(1, n_outer + 1):
        d = rw.AddAtom(Chem.Atom(0))
        rw.GetAtomWithIdx(d).SetAtomMapNum(k)
        rw.AddBond(x, d, Chem.BondType.DATIVE if dative and dative[k - 1] else Chem.BondType.SINGLE)
    for g in groups:
        gm = Chem.MolFromSmiles(g)
        off = rw.GetNumAtoms()
        star = next(a.GetIdx() for a in gm.GetAtoms() if a.GetAtomicNum() == 0)
        nb = gm.GetAtomWithIdx(star).GetNeighbors()[0].GetIdx()
        combo = Chem.RWMol(Chem.CombineMols(rw, gm))
        combo.AddBond(x, off + nb, Chem.BondType.SINGLE)
        combo.RemoveAtom(off + star)
        rw = combo
    m = rw.GetMol()
    Chem.SanitizeMol(m)
    return Chem.MolToSmiles(m)


def apply_flips(mol: Chem.Mol, flips) -> None:
    """flip_about for each (m, n) atom-map pair, in order; a molfile's stored wedges become chiral
    tags first (_wedges_to_tags)."""
    if flips:
        _wedges_to_tags(mol)
    for m, n in flips or ():
        flip_about(mol, m, n)


def _orient_molfile(mol: Chem.Mol, rotate_deg, flip_h: bool, flip_v: bool) -> None:
    if rotate_deg or flip_h or flip_v:
        # mirror images of wedged drawings invert stereo, so wedges must be re-derived
        if flip_h ^ flip_v:
            _wedges_to_tags(mol)
        orient(mol, rotate_deg, flip_h, flip_v)


def from_smiles(smiles: str, name: str, bond_length: float, kekule: list[str] | None = None,
                rotate_deg: float | str | None = "auto", flip_h: bool = False, flip_v: bool = False,
                abbreviate: list[str] | None = None, lewis: str | None = None, lewis_lines: bool = False,
                chair: ChairSpec | None = None, registry: abbrev.Registry | None = None,
                chicken_foot: bool = True, lewis_geometry: str = "vsepr",
                lewis_shapes: dict[int, str] | None = None, flips=(), wedge_on=(), show_h=(), stubs=None,
                bicyclic: str | None = None, preset=None) -> Molecule:
    """`lewis` (a LEWIS_MODES value): a Lewis structure with every H an atom and every atom
    labeled, laid out by lewis_layout with `bond_length` as the bond length (lewis.bond_length),
    `lewis_geometry` (vsepr | lattice) and `lewis_shapes` (atom map -> shape);
    `lewis_lines`: its bonds drawn as lines (shared only). `chair`: drawn as a chair (chair.py).
    `chicken_foot` false skips chicken_feet. `flips`: (m, n) atom maps for flip_about, in order;
    `wedge_on`: (center, neighbor) atom maps for the wedges (_wedge_on). `show_h`: atom ids whose
    H's are drawn (show_hs). `stubs`: see _rotation_without_stubs. `bicyclic`: a bridged bicyclic
    cage is drawn on its template in this view (bicyclic.py). `preset`: for chair and bicyclic, their templates."""
    if lewis is not None:
        mol = Chem.AddHs(parse_smiles(smiles, hypervalent=True))
        Chem.RemoveStereochemistry(mol)
        lewis_layout(mol, bond_length, name, lewis_geometry, lewis_shapes)
        orient(mol, 0.0 if rotate_deg in (None, "auto") else rotate_deg, flip_h, flip_v)  # a multiple of 90
        set_coords(mol, [(round(x, 6) + 0.0, round(y, 6) + 0.0) for x, y in coords(mol)])
        m = to_molecule(mol, name, bond_length, scale=1.0)
        for a in m.atoms:
            a.show_label = True
        m.lewis, m.lewis_lines = lewis, lewis_lines
        if lewis == "oxidation_state":  # each nonzero oxidation state drawn as a charge text (display only)
            for a, ox in zip(m.atoms, oxidation_states(m)):
                if ox:
                    a.charge_label = f"{abs(ox) if abs(ox) > 1 else ''}{'+' if ox > 0 else '-'}"
        return m
    opts = LayoutOptions(rotate=rotate_deg, flip_h=flip_h, flip_v=flip_v, chicken_foot=chicken_foot, stubs=stubs,
                         registry=registry, abbreviate=abbreviate, preset=preset, chair=chair, bicyclic=bicyclic)
    return prepare(show_hs(parse_smiles(smiles, kekule), show_h), name, bond_length, opts, flips=flips,
                   wedge_on=wedge_on).molecule()


@dataclass
class ChairSpec:
    """A chair species' options (chair.layout; atom maps). The templates are the preset's chair section."""
    ring: list[int] | None = None
    flip: bool | None = None
    axial: list[int] = field(default_factory=list)
    equatorial: list[int] = field(default_factory=list)
    start: int | None = None
    rings: list[list[int]] | None = None
    boat: bool = False


@dataclass
class LayoutOptions:
    """How prepare lays a species out. A feature's layout (features.py) reads its preset section
    from `preset` (haptic, coordination, chair, bicyclic)."""
    rotate: float | str | None = None  # degrees, "auto", or None: auto (SMILES) / as drawn (molfile)
    flip_h: bool = False
    flip_v: bool = False
    chicken_foot: bool = True  # false skips chicken_feet (the spec's per-species override)
    stubs: object = None  # see _rotation_without_stubs: mol -> stub bonds its drawing clips
    registry: abbrev.Registry | None = None
    abbreviate: list[str] | None = None
    preset: object = None  # preset.Preset
    chair: ChairSpec | None = None  # drawn as a chair (chair.py)
    bicyclic: str | None = None  # a bridged bicyclic cage's view on its template (bicyclic.py); None: laid out flat


def from_molfile(path_or_text: str | Path, name: str, bond_length: float, kekule: list[str] | None = None,
                 rotate_deg: float | str | None = None, flip_h: bool = False, flip_v: bool = False,
                 abbreviate: list[str] | None = None, registry: abbrev.Registry | None = None,
                 flips=(), wedge_on=(), show_h=()) -> Molecule:
    """A molfile species on its own layout, oriented as asked (prepare, from_file)."""
    text = Path(path_or_text).read_text() if isinstance(path_or_text, Path) else path_or_text
    opts = LayoutOptions(rotate=rotate_deg, flip_h=flip_h, flip_v=flip_v, abbreviate=abbreviate, registry=registry)
    return prepare(show_hs(parse_molfile(text, kekule), show_h), name, bond_length, opts, from_file=True, flips=flips,
                   wedge_on=wedge_on).molecule()


# --------------------------------------------------------------------------- Lewis layout


def _atom_name(a: Chem.Atom) -> str:
    return f"{a.GetSymbol()} (map {a.GetAtomMapNum()})" if a.GetAtomMapNum() else \
        f"{a.GetSymbol()} (atom {a.GetIdx() + 1} in the SMILES)"


def oxidation_states(m: Molecule) -> list[int]:
    """Each atom's oxidation state: its formal charge plus, per bond, +order when the other atom
    is more electronegative (ELECTRONEGATIVITY), -order when less, 0 when equal; the bookkeeping
    of Lewis oxidation_state (dots.DotPlacement.bond_dots: the more electronegative atom gets the
    bond's electrons). User decision 2026-10-28: the oxidation_state view draws them."""
    def en(a):
        if a.element not in ELECTRONEGATIVITY:
            raise ValueError(f"lewis oxidation_state: no electronegativity for {a.element} (atom {a.id}); "
                             f"known: {', '.join(ELECTRONEGATIVITY)}")
        return ELECTRONEGATIVITY[a.element]
    out = [a.charge for a in m.atoms]
    for b in m.bonds:
        ea, eb = en(m.atoms[b.a]), en(m.atoms[b.b])
        if ea != eb:
            hi, lo = (b.a, b.b) if ea > eb else (b.b, b.a)
            out[hi] -= b.order
            out[lo] += b.order
    return out


LEWIS_GEOMETRIES = ("vsepr", "lattice")
LEWIS_SHAPES = ("linear", "bent", "trigonal", "square", "tbp", "octahedral", "pbp")


def lewis_domains(a: Chem.Atom) -> tuple[int, int]:
    """(bonds, free domains) of a Lewis atom: its neighbors, and its lone pairs plus one for any
    unpaired electrons (nonbonding: a singlet carbene's two radicals are a pair)."""
    lp, rad = nonbonding(a)
    return a.GetDegree(), lp + (1 if rad else 0)


def lewis_shape_fits(shape: str, bonds: int, free: int) -> bool:
    """Whether `shape` can be drawn for an atom with `bonds` bonds and `free` free domains
    (references/schema/lewis.md, Shapes)."""
    return {"linear": bonds == 2 and free <= 2,
            "bent": bonds == 2 and free <= 2,
            "trigonal": (bonds == 3 and free <= 1) or (bonds == 2 and free == 1),
            "square": 2 <= bonds <= 4 and bonds + free <= 4,
            "tbp": bonds >= 2 and bonds + free == 5 and free <= 3,
            "octahedral": bonds >= 4 and bonds + free == 6,
            "pbp": bonds >= 6 and bonds + free == 7}[shape]


def lewis_default_shape(bonds: int, free: int) -> str | None:
    """The VSEPR default (user decisions 2026-11-30): 2 domains linear, 3 trigonal (bent with a
    free domain), 4 square (AX2E2 straight), 5 trigonal bipyramid, 6 octahedral (projections),
    7 pentagonal bipyramid (IF7; drawn evenly spaced). None for a terminal atom, or when no
    shape fits."""
    if bonds < 2:
        return None
    shape = {2: "linear", 3: "trigonal" if bonds == 3 else "bent", 4: "square", 5: "tbp",
             6: "octahedral", 7: "pbp"}.get(bonds + free)
    return shape if shape and lewis_shape_fits(shape, bonds, free) else None


def lewis_shape_domains(shape: str, bonds: int, free: int) -> tuple[list[float], list[float]]:
    """(bond domains, free domains) of a shape in its own orientation (degrees, counter-clockwise
    from the right, y up). Bonds take the bond domains (`square`: any `bonds` of them, the rest
    free); free domains hold the lone pairs and radicals. Directions are on a 30 degree grid,
    except bent's two pairs, which split the 240 degree gap evenly (50, 130), and pbp's seven
    domains, which no 30 degree grid holds 60 degrees apart: evenly spaced, 360/7 apart, the
    first up (IF7; a free domain, IF6-'s pair, takes the one up). The 2D drawing doesn't tell
    its axial and equatorial domains apart."""
    if shape == "linear":
        return [0.0, 180.0], [90.0, 270.0][:free]
    if shape == "bent" or (shape == "trigonal" and bonds == 2):
        return [210.0, 330.0], {0: [], 1: [90.0], 2: [50.0, 130.0]}[free]
    if shape == "trigonal" and free:  # a pair beside three bonds (ammonia drawn flat): in a 120 degree gap
        return [0.0, 120.0, 240.0], [60.0]
    if shape == "trigonal":  # up first (formaldehyde's C=O; user decision 2026-12-01)
        return [90.0, 210.0, 330.0], []
    if shape == "square":
        return [0.0, 180.0, 90.0, 270.0], []
    if shape == "tbp":  # axial 90 / 270, equatorial 180 / 30 / 330; free domains equatorial
        eq = {0: [], 1: [180.0], 2: [30.0, 330.0], 3: [180.0, 30.0, 330.0]}[free]
        return [d for d in (90.0, 270.0, 180.0, 30.0, 330.0) if d not in eq], eq
    if shape == "pbp":
        dom = [round(90.0 + k * 360.0 / 7.0, 6) % 360.0 for k in range(7)]
        return dom[free:], dom[:free]
    eq = {0: [], 1: [90.0], 2: [90.0, 270.0]}[free]  # octahedral: free domains trans
    return [d for d in (90.0, 270.0, 30.0, 150.0, 210.0, 330.0) if d not in eq], eq


def _lewis_shape(a: Chem.Atom, geometry: str, overrides: dict[int, str], where: str) -> str | None:
    """Atom a's Lewis shape: the per-atom override (by atom map), else the default for its
    domains; None for terminal atoms and `lattice` (every atom a square cross)."""
    bonds, free = lewis_domains(a)
    shape = overrides.get(a.GetAtomMapNum()) if a.GetAtomMapNum() else None
    if shape is not None:
        if bonds < 2:
            raise ValueError(f"{where}shapes: atom {_atom_name(a)} is terminal; only atoms with 2 or more "
                             "bonds have a shape")
        if not lewis_shape_fits(shape, bonds, free):
            can = [s for s in LEWIS_SHAPES if lewis_shape_fits(s, bonds, free)]
            raise ValueError(f"{where}shapes: {shape} does not fit atom {_atom_name(a)} ({bonds} bonds, "
                             f"{free} lone pair{'s' if free != 1 else ''} or radical); it can be "
                             f"{', '.join(can) if can else 'none of ' + ', '.join(LEWIS_SHAPES)}")
        return shape
    if geometry == "lattice" or bonds < 2:
        return None
    shape = lewis_default_shape(bonds, free)
    if shape is None:
        raise ValueError(f"{where}atom {_atom_name(a)} has {bonds} bonds and {free} lone pairs or radicals; "
                         "a Lewis structure draws at most 7 electron domains (VSEPR shapes up to octahedral, "
                         "and pbp for 6 or 7 bonds)")
    return shape


def _ccw_key(d: float) -> tuple[float, float]:
    """Sort key: up first, then right (degrees, y up)."""
    return round(-math.sin(math.radians(d)), 9), round(-math.cos(math.radians(d)), 9)


def lewis_layout(mol: Chem.Mol, bond_length: float, name: str = "", geometry: str = "vsepr",
                 shapes: dict[int, str] | None = None) -> None:
    """Lewis structure layout: every bond `bond_length` long, whatever its order. Acyclic
    molecules only.

    - geometry `lattice` (user decision 2026-10-26): every bond on a square lattice, at most 4
      neighbors per atom.
    - geometry `vsepr` (user decisions 2026-11-30): each atom with 2 or more bonds takes a shape
      (lewis_default_shape from its domains, or `shapes`: atom map -> shape) and its bonds point
      along that shape's bond domains (lewis_shape_domains); every direction is on a 30 degree
      grid but pbp's (IF7: 360/7 apart). The shape is stored on the atom (LEWIS_SHAPE_PROP) for draw_mol's lone pairs.
    - Root: the heavy-atom tree center (least eccentricity; ties: more neighbors, then lower
      index). Its heavy neighbors take the shape's bond domains in order (lattice: right, left,
      up, down; trigonal: up first, to a multiply bonded neighbor, user decision 2026-12-01);
      H atoms fill what is left.
    - Each other atom: its shape turned so one bond domain points back at its parent (tbp: an
      axial one first); its largest heavy branch continues as straight as the shape allows, the
      others go up then down (right then left); H atoms fill the remaining directions.
    - Two atoms never come within 0.6 bond lengths. Non-bonded atoms one step apart would look
      bonded: the search (preferred orders first, every order of an atom's heavy branches) keeps
      the placement with the fewest such pairs; draw_mol keeps their facing sides free of lone
      pairs. A methyl next to a three-way lattice center cannot avoid one.
    Writes the conformer (pt, SVG frame flipped as set_coords expects)."""
    where = f"lewis {name}: " if name else "lewis: "
    if geometry not in LEWIS_GEOMETRIES:
        raise ValueError(f"{where}geometry must be one of {', '.join(LEWIS_GEOMETRIES)} (got {geometry!r})")
    shapes = dict(shapes or {})
    maps = {a.GetAtomMapNum() for a in mol.GetAtoms()} - {0}
    for m in sorted(set(shapes) - maps):
        raise ValueError(f"{where}shapes: no atom has map number {m}")
    for m, s in shapes.items():
        if s not in LEWIS_SHAPES:
            raise ValueError(f"{where}shapes: {m}: {s!r} is not a shape ({', '.join(LEWIS_SHAPES)})")
    if mol.GetRingInfo().NumRings():
        a = next(a for a in mol.GetAtoms() if a.IsInRing())
        raise ValueError(f"{where}rings are not supported (atom {_atom_name(a)} is in a ring); "
                         "Lewis structures are drawn for acyclic molecules only")
    if geometry == "lattice":
        for a in mol.GetAtoms():
            if a.GetDegree() > 4 and a.GetAtomMapNum() not in shapes:
                raise ValueError(f"{where}atom {_atom_name(a)} has {a.GetDegree()} neighbors; the square lattice "
                                 "places at most 4 (one per side); geometry: vsepr places up to 6")
    n = mol.GetNumAtoms()
    shape_of: dict[int, str | None] = {a.GetIdx(): _lewis_shape(a, geometry, shapes, where) for a in mol.GetAtoms()}
    nbrs = [[x.GetIdx() for x in a.GetNeighbors()] for a in mol.GetAtoms()]
    heavy = {a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() != 1} or set(range(n))

    def ecc(i: int) -> int:
        dist, todo = {i: 0}, [i]
        while todo:
            j = todo.pop(0)
            for k in nbrs[j]:
                if k in heavy and k not in dist:
                    dist[k] = dist[j] + 1
                    todo.append(k)
        return max(dist.values())
    root = min(sorted(heavy), key=lambda i: (ecc(i), -len(nbrs[i])))

    parent, order, todo = {root: None}, [], [root]
    while todo:  # breadth-first; atoms not reached are in other fragments
        i = todo.pop(0)
        order.append(i)
        for k in nbrs[i]:
            if k not in parent:
                parent[k] = i
                todo.append(k)
    if len(order) != n:
        raise ValueError(f"{where}draw each molecule of a salt or mixture as its own species")

    def size(i: int) -> tuple[int, int]:  # (heavy atoms, all atoms) in the branch from i
        out, stack = [0, 0], [i]
        while stack:
            j = stack.pop()
            out[0] += j in heavy
            out[1] += 1
            stack += [k for k in nbrs[j] if parent.get(k) == j]
        return out[0], out[1]
    def order_of(i: int, k: int) -> float:
        return mol.GetBondBetweenAtoms(i, k).GetBondTypeAsDouble()
    kids = {i: sorted((k for k in nbrs[i] if parent[k] == i), key=lambda k: (k not in heavy, [-x for x in size(k)], k))
            for i in order}
    if shape_of[root] == "trigonal":  # a trigonal root's multiple bond goes up (H2C=O, nitrate, acetic acid)
        kids[root].sort(key=lambda k: (k not in heavy, -order_of(root, k)))

    def bond_domains(i: int) -> list[float]:
        s = shape_of[i]
        if s is None:  # lattice, or a terminal atom: today's square cross
            return [0.0, 180.0, 90.0, 270.0]
        return lewis_shape_domains(s, *lewis_domains(mol.GetAtomWithIdx(i)))[0]

    def directions(i: int, into: float | None):
        """Each set of directions atom i's children may take (degrees, y up), preferred first:
        the shape turned (and mirrored) so a bond domain points back at the parent."""
        dom = bond_domains(i)
        if into is None:
            yield dom
            return
        back, seen = (into + 180.0) % 360.0, set()
        for k in range(len(dom)):
            for sgn in (1.0, -1.0):
                rot = back - sgn * dom[k]
                rest = [(sgn * d + rot) % 360.0 for j, d in enumerate(dom) if j != k]
                rest = [round(d, 6) % 360.0 for d in rest]
                key = tuple(sorted(rest))
                if key in seen:
                    continue
                seen.add(key)
                yield sorted(rest, key=lambda d: (round(abs(angle_diff(d, into)), 6), _ccw_key(d)))

    def options(i: int, into: float | None):
        """Each way to give atom i's children directions: heavy children over every ordering
        (preferred first), H children in the remaining directions in order."""
        hv = [k for k in kids[i] if k in heavy]
        hs = [k for k in kids[i] if k not in heavy]
        for dirs in directions(i, into):
            if len(dirs) < len(hv) + len(hs):
                continue
            for perm in itertools.permutations(dirs, len(hv)):
                rest = [d for d in dirs if d not in perm]
                yield list(zip(hv, perm)) + list(zip(hs, rest))

    def step(d: float) -> tuple[float, float]:
        r = math.radians(d)
        return round(math.cos(r), 12) + 0.0, round(math.sin(r), 12) + 0.0

    pos: dict[int, tuple[float, float]] = {root: (0.0, 0.0)}  # y up
    ang: dict[int, float | None] = {root: None}  # direction from the parent
    best: list = [None, None]  # (cost, positions)
    tried = [0]

    def search(k: int, cost: int) -> None:
        if best[0] is not None and (cost >= best[0] or best[0] == 0):
            return
        if k == len(order):
            best[0], best[1] = cost, dict(pos)
            return
        tried[0] += 1
        if tried[0] > LEWIS_SEARCH_LIMIT and best[0] is not None:
            return
        i = order[k]
        pi = pos[i]
        for opt in options(i, ang[i]):
            new = {c: tuple(a + b for a, b in zip(pi, step(d))) for c, d in opt}
            pts = list(new.values())
            if any(math.dist(p, q) < 0.6 for p in pts for q in pos.values()) or \
                    any(math.dist(p, q) < 0.6 for x, p in enumerate(pts) for q in pts[x + 1:]):
                continue
            added = sum(1 for p in pts for j, q in pos.items() if j != i and math.dist(p, q) < 1.05)
            for c, d in opt:
                pos[c], ang[c] = new[c], d
            search(k + 1, cost + added)
            for c, _ in opt:
                del pos[c], ang[c]
    search(0, 0)
    if best[1] is None:
        raise ValueError(f"{where}no layout keeps every atom apart (too many branches around one center, as in "
                         "neopentane); draw it with bond lines instead")
    if mol.GetNumConformers() == 0:
        mol.AddConformer(Chem.Conformer(n), assignId=True)
    set_coords(mol, [(best[1][i][0] * bond_length, -best[1][i][1] * bond_length) for i in range(n)])
    for a in mol.GetAtoms():
        if shape_of[a.GetIdx()] is not None:
            a.SetProp(LEWIS_SHAPE_PROP, shape_of[a.GetIdx()])
        elif a.HasProp(LEWIS_SHAPE_PROP):
            a.ClearProp(LEWIS_SHAPE_PROP)


# --------------------------------------------------------------------------- scheme alignment (M2)


@dataclass
class Prepared:
    """An RDKit mol with its final 2D layout, and the pt-per-unit scale to draw it at."""
    mol: Chem.Mol
    name: str
    bond_length: float
    scale: float
    aligned_to: str | None = None
    matched: list[tuple[int, int]] = field(default_factory=list)  # (reference idx, idx)
    depth: dict[int, float] | None = None  # chairs: atom idx -> Atom.z
    geometric_stereo: list[int] | None = None  # atoms whose stereo the drawn geometry shows: a chair's ring, a cage's flat atoms
    chair_summary: str | None = None  # chairs: chair.summary (axial / equatorial substituents)
    cage: str | None = None  # a bridged bicyclic drawn on its template (bicyclic.py): its name
    cage_placed: list[int] | None = None  # ... its atoms in template vertex order (a product keeps them)
    cage_mirror: bool = False  # ... on the template's mirror image
    wedge_on: list[tuple[int, int]] = field(default_factory=list)  # (center, neighbor) atom maps (_wedge_on)
    own_layout: bool = False  # its own layout, aligned to nothing; nothing aligns to it: a haptic (haptic.py) or
    # coordination (coordination.py) complex, a transition state (ts.py)

    def molecule(self) -> Molecule:
        m = to_molecule(self.mol, self.name, self.bond_length, self.scale, self.depth,
                        set(self.geometric_stereo or ()), self.wedge_on)
        m.chair_summary = self.chair_summary
        m.cage = self.cage
        return m


def _mcs_copy(mol: Chem.Mol) -> Chem.Mol:
    """Copy for MCS: aromaticity perceived (so Kekulé forms don't matter) and each atom's
    isotope set to its element, or to a per-label code for abbreviations (OMe != OBn)."""
    c = Chem.Mol(mol)
    for a in c.GetAtoms():
        if a.GetAtomicNum():
            a.SetIsotope(a.GetAtomicNum())
        else:  # a stable per-label code below the map codes (1000 + map)
            lab = a.GetProp("atomLabel") if a.HasProp("atomLabel") else ""
            a.SetIsotope(200 + zlib.crc32(lab.encode()) % 700 if lab else 199)
    Chem.FastFindRings(c)
    Chem.SetAromaticity(c)
    return c


def _attach_element(a: Chem.Atom) -> str | None:
    """The element an atom stands for at its position: its own, or a label's attachment element
    (OTBS, OTf: O); None for a text label."""
    if a.GetAtomicNum():
        return a.GetSymbol()
    if not (a.HasProp(ABBREV_PROP) or a.HasProp("atomLabel") or a.HasProp("molFileAlias")):
        return None
    el = label_info(a).element
    return None if el == "*" else el


def _attached_leaves(ref: Chem.Mol, mol: Chem.Mol, pairs: list[tuple[int, int]]) -> list[tuple[int, int]]:
    """`pairs` plus the unmatched terminal atoms the MCS left off a matched atom because one side
    is an abbreviation: diol's CH2-OH and the silyl ether's CH2-OTBS (O vs a label attached through
    O), or OTBS vs OTf. Paired only where each side has exactly one such atom of that element on
    the matched atom."""
    if not pairs:
        return pairs
    r_used, m_used = {r for r, _ in pairs}, {m for _, m in pairs}
    extra = []
    for r, m in pairs:
        def leaves(x: Chem.Mol, i: int, used: set[int]) -> dict[str, list[int]]:
            out: dict[str, list[int]] = {}
            for n in x.GetAtomWithIdx(i).GetNeighbors():
                el = _attach_element(n)
                if n.GetIdx() not in used and n.GetDegree() == 1 and el:
                    out.setdefault(el, []).append(n.GetIdx())
            return out
        lr, lm = leaves(ref, r, r_used), leaves(mol, m, m_used)
        for el in lr.keys() & lm.keys():
            a, b = lr[el], lm[el]
            if len(a) == 1 and len(b) == 1 and (ref.GetAtomWithIdx(a[0]).GetAtomicNum() == 0
                                                or mol.GetAtomWithIdx(b[0]).GetAtomicNum() == 0):
                extra.append((a[0], b[0]))
                r_used.add(a[0])
                m_used.add(b[0])
    return pairs + extra


def correspondence(ref: Chem.Mol, mol: Chem.Mol) -> list[tuple[int, int]]:
    """(reference atom idx, atom idx) pairs: _correspondence's, plus the terminal atoms an
    abbreviation kept out of it (_attached_leaves: CH2-OH and CH2-OTBS)."""
    return _attached_leaves(ref, mol, _correspondence(ref, mol))


def _correspondence(ref: Chem.Mol, mol: Chem.Mol) -> list[tuple[int, int]]:
    """(reference atom idx, atom idx) pairs. With at least two shared atom-map numbers: a maximum
    common substructure seeded by them (each shared map its own atom type, other atoms by element
    or abbreviation, any bond order, rings only to rings, so cyclohexene's C=C still matches
    norcarane's C–C and its unmapped CH2s count), or the map pairs alone if that MCS leaves a map
    out. Else the maximum common substructure (same elements and abbreviations, same bond orders
    with aromatic rings matched as aromatic, complete rings only). Fewer than 3 atoms: none."""
    maps_r = idx_by_map(ref)
    maps_m = idx_by_map(mol)
    common = sorted(maps_r.keys() & maps_m.keys())
    r, m = _mcs_copy(ref), _mcs_copy(mol)
    if len(common) >= 2:
        by_map = [(maps_r[k], maps_m[k]) for k in common]
        for k in common:
            r.GetAtomWithIdx(maps_r[k]).SetIsotope(1000 + k)
            m.GetAtomWithIdx(maps_m[k]).SetIsotope(1000 + k)
        res = rdFMCS.FindMCS([r, m], atomCompare=rdFMCS.AtomCompare.CompareIsotopes,
                             bondCompare=rdFMCS.BondCompare.CompareAny, ringMatchesRingOnly=True,
                             timeout=MCS_TIMEOUT)
        if res.numAtoms <= len(common):
            return by_map
        patt = Chem.MolFromSmarts(res.smartsString)
        pairs = list(zip(r.GetSubstructMatch(patt), m.GetSubstructMatch(patt)))
        return pairs if set(by_map) <= set(pairs) else by_map
    res = rdFMCS.FindMCS([r, m], atomCompare=rdFMCS.AtomCompare.CompareIsotopes,
                         bondCompare=rdFMCS.BondCompare.CompareOrder, ringMatchesRingOnly=True,
                         completeRingsOnly=True, timeout=MCS_TIMEOUT)
    if res.numAtoms < 3:
        return _swapped_end(r, m)
    patt = Chem.MolFromSmarts(res.smartsString)
    return list(zip(r.GetSubstructMatch(patt), m.GetSubstructMatch(patt)))


def order_change_extension(ref: Chem.Mol, mol: Chem.Mol, pairs: list[tuple[int, int]]) -> list[tuple[int, int]]:
    """`pairs` (an unmapped correspondence, matched with equal bond orders) grown across bonds whose
    order changed: a maximum common substructure seeded by them (each pair its own atom type, other
    atoms by element or abbreviation, any bond order, rings only to rings, complete rings only).
    An iminium turning its enamine (N=C to N–C, C–CH3 to C=CH2) matches on one side of the changed
    bonds only, and the other side was laid out afresh, sometimes mirrored (inbox 2026-12-07: the
    proline enamine's prolyl ring turned over). Empty when it adds nothing, the species share two
    atom maps (_correspondence already ignores bond orders then), or the seed doesn't survive."""
    if len(pairs) < 3:
        return []
    maps_r = {a.GetAtomMapNum() for a in ref.GetAtoms() if a.GetAtomMapNum()}
    maps_m = {a.GetAtomMapNum() for a in mol.GetAtoms() if a.GetAtomMapNum()}
    if len(maps_r & maps_m) >= 2:
        return []
    r, m = _mcs_copy(ref), _mcs_copy(mol)
    for k, (i, j) in enumerate(pairs):
        r.GetAtomWithIdx(i).SetIsotope(1000 + k)
        m.GetAtomWithIdx(j).SetIsotope(1000 + k)
    res = rdFMCS.FindMCS([r, m], atomCompare=rdFMCS.AtomCompare.CompareIsotopes,
                         bondCompare=rdFMCS.BondCompare.CompareAny, ringMatchesRingOnly=True,
                         completeRingsOnly=True, timeout=MCS_TIMEOUT)
    if res.numAtoms <= len(pairs):
        return []
    patt = Chem.MolFromSmarts(res.smartsString)
    out = list(zip(r.GetSubstructMatch(patt), m.GetSubstructMatch(patt)))
    return out if set(pairs) <= set(out) else []


def _swapped_end(r: Chem.Mol, m: Chem.Mol) -> list[tuple[int, int]]:
    """A small species whose one terminal atom changed (CH3CH2Br -> CH3CH2N3: two atoms in common, too
    few to align): the match with any element, kept when it differs in exactly one atom, terminal in both,
    so the new group takes the old one's place (r4 no_reaction, user 2026-12-04: N3 had landed on the far
    side). r, m: _mcs_copy()s (isotope = element or label code)."""
    res = rdFMCS.FindMCS([r, m], atomCompare=rdFMCS.AtomCompare.CompareAny,
                         bondCompare=rdFMCS.BondCompare.CompareOrder, ringMatchesRingOnly=True,
                         completeRingsOnly=True, timeout=MCS_TIMEOUT)
    if res.numAtoms < 3:
        return []
    patt = Chem.MolFromSmarts(res.smartsString)
    pairs = list(zip(r.GetSubstructMatch(patt), m.GetSubstructMatch(patt)))
    swapped = [(i, j) for i, j in pairs if r.GetAtomWithIdx(i).GetIsotope() != m.GetAtomWithIdx(j).GetIsotope()]
    if len(swapped) != 1:
        return []
    i, j = swapped[0]
    return pairs if r.GetAtomWithIdx(i).GetDegree() == 1 and m.GetAtomWithIdx(j).GetDegree() == 1 else []


def _scale_conformer(mol: Chem.Mol, k: float) -> None:
    conf = mol.GetConformer()
    for i in range(mol.GetNumAtoms()):
        p = conf.GetAtomPosition(i)
        conf.SetAtomPosition(i, (p.x * k, p.y * k, 0.0))


def _max_deviation(mol: Chem.Mol, ref: Chem.Mol, pairs) -> float:
    c, cr = mol.GetConformer(), ref.GetConformer()
    return max(math.dist((c.GetAtomPosition(m).x, c.GetAtomPosition(m).y),
                         (cr.GetAtomPosition(r).x, cr.GetAtomPosition(r).y)) for r, m in pairs)


class AlignmentError(RuntimeError):
    """align_coords could not hold the matched atoms at the reference's coordinates."""


def align_coords(mol: Chem.Mol, ref: Chem.Mol, pairs: list[tuple[int, int]], chicken_foot: bool = True) -> None:
    """Lay out `mol` with the matched atoms fixed at the reference's coordinates. CoordGen
    (coordMap) first; it holds them only to ~0.005 A, so if that misses ALIGN_TOL use RDKit's
    GenerateDepictionMatching2DStructure, which holds them exactly. RDKit lays new atoms out at
    1.5 A bonds, so the reference is scaled to 1.5 A for it and the result scaled back."""
    conf = ref.GetConformer()
    params = rdCoordGen.CoordGenParams()
    params.SetCoordMap({m: Geometry.Point2D(conf.GetAtomPosition(r).x, conf.GetAtomPosition(r).y)
                        for r, m in pairs})
    m = dative_as_single(mol)
    rdCoordGen.AddCoords(m, params)
    take_conformer(mol, m)
    pinned = frozenset(mi for _, mi in pairs) if chicken_foot else None
    if chicken_foot:
        chicken_feet(mol, fixed=pinned)
    if _max_deviation(mol, ref, pairs) <= ALIGN_TOL:
        return
    pts = coords(ref)
    med = statistics.median(math.dist(pts[b.GetBeginAtomIdx()], pts[b.GetEndAtomIdx()]) for b in ref.GetBonds())
    tmp = Chem.Mol(dative_as_single(ref))
    _scale_conformer(tmp, STANDARD_BOND / med)
    with prefer_coordgen(True):  # as before 12-16, when layout_2d left CoordGen on for the process
        rdDepictor.GenerateDepictionMatching2DStructure(m, tmp, list(pairs), -1, True)
    take_conformer(mol, m)
    _scale_conformer(mol, med / STANDARD_BOND)
    if chicken_foot:
        chicken_feet(mol, fixed=pinned)
    dev = _max_deviation(mol, ref, pairs)
    if dev > ALIGN_TOL:
        raise AlignmentError(f"alignment left matched atoms {dev:.4f} A from their reference positions")


def _outward_hs(mol: Chem.Mol) -> None:
    """Move each terminal H that lies inside a ring through its own atom to the widest gap
    between that atom's other bonds that is not inside one of its rings, at the same bond length.
    Pinning (align_coords) holds a ring-fusion atom's ring bonds where the reference had them and
    CoordGen can then put its new H (show_h) inside a ring, crowding its bonds (inbox 2026-12-04:
    a quinone Diels-Alder adduct's fusion H's inside the enone's rings). Wedges are worked out
    later from the coordinates, so the stereo stays right."""
    pts = coords(mol)
    rings = mol.GetRingInfo().AtomRings()
    conf = mol.GetConformer()
    for h in mol.GetAtoms():
        if h.GetAtomicNum() != 1 or h.GetDegree() != 1:
            continue
        c = h.GetNeighbors()[0].GetIdx()
        own = [[pts[i] for i in r] for r in rings if c in r]
        if not any(point_in_polygon(pts[h.GetIdx()], poly) for poly in own):
            continue
        p, r = pts[c], math.dist(pts[c], pts[h.GetIdx()])
        angs = sorted(math.atan2(pts[n.GetIdx()][1] - p[1], pts[n.GetIdx()][0] - p[0])
                      for n in mol.GetAtomWithIdx(c).GetNeighbors() if n.GetIdx() != h.GetIdx())
        best = None
        for a, b in zip(angs, angs[1:] + [angs[0] + 2 * math.pi]):
            mid = (a + b) / 2
            q = (p[0] + r * math.cos(mid), p[1] + r * math.sin(mid))
            if not any(point_in_polygon(q, poly) for poly in own) and (best is None or b - a > best[0]):
                best = (b - a, q)
        if best:
            conf.SetAtomPosition(h.GetIdx(), (best[1][0], -best[1][1], 0.0))
            pts[h.GetIdx()] = best[1]


def stable_core(ref: Chem.Mol, mol: Chem.Mol, pairs: list[tuple[int, int]]) -> list[tuple[int, int]]:
    """The matched atoms worth pinning: those whose neighbor count is unchanged, and of them only
    the largest connected group. An atom that changes its neighbors (the sp3 C of a sigma
    complex becoming sp2 in nitrobenzene) and what hangs off it are laid out afresh, so their
    bonds get proper angles. None if that leaves fewer than 3 atoms (prepare then orients
    the species' own layout instead of pinning it)."""
    keep = {m: r for r, m in pairs if ref.GetAtomWithIdx(r).GetDegree() == mol.GetAtomWithIdx(m).GetDegree()
            or _bent_by_loss(ref, mol, r, m, pairs)}
    if len(keep) == len(pairs):
        return pairs if len(pairs) >= 3 else []
    groups, seen = [], set()
    for start in keep:
        if start in seen:
            continue
        group, todo = set(), [start]
        while todo:
            a = todo.pop()
            if a in group:
                continue
            group.add(a)
            todo += [n.GetIdx() for n in mol.GetAtomWithIdx(a).GetNeighbors() if n.GetIdx() in keep]
        seen |= group
        groups.append(group)
    best = max(groups, key=len, default=set())
    if len(best) < 3:
        return []
    return [(r, m) for r, m in pairs if m in best]


BENT_KEEP_DEG = (100.0, 140.0)  # unmeasured: a trigonal atom left with two bonds this far apart keeps them (_bent_by_loss)


def _bent_by_loss(ref: Chem.Mol, mol: Chem.Mol, r: int, m: int, pairs: list[tuple[int, int]]) -> bool:
    """Reference atom r, trigonal and atom-mapped to m, that only loses a neighbor and keeps the
    other two bonds at a bent angle (BENT_KEEP_DEG) in the reference: diphenyldiazomethane's C turning
    diphenylcarbene's. Its two bonds already have the angle of a bent two-coordinate atom, so it
    stays pinned with what hangs off it (user review 2026-12-02: m4_carbene's carbene kept the
    reactant's horizontal diphenylmethylene)."""
    a, b = ref.GetAtomWithIdx(r), mol.GetAtomWithIdx(m)
    if a.GetDegree() != 3 or b.GetDegree() != 2 or not a.GetAtomMapNum() or a.GetAtomMapNum() != b.GetAtomMapNum():
        return False  # mapped atoms only: the spec says they are the same atom
    to_ref = dict((mm, rr) for rr, mm in pairs)
    nbs = [to_ref.get(n.GetIdx()) for n in b.GetNeighbors()]
    if None in nbs or any(ref.GetBondBetweenAtoms(r, n) is None for n in nbs):
        return False
    pts = coords(ref)
    p, q, t = pts[r], pts[nbs[0]], pts[nbs[1]]
    v, w = (q[0] - p[0], q[1] - p[1]), (t[0] - p[0], t[1] - p[1])
    cos = (v[0] * w[0] + v[1] * w[1]) / max(math.hypot(*v) * math.hypot(*w), 1e-12)
    ang = math.degrees(math.acos(max(-1.0, min(1.0, cos))))
    return BENT_KEEP_DEG[0] <= ang <= BENT_KEEP_DEG[1]


def terminal_extension(ref: Chem.Mol, mol: Chem.Mol, pairs: list[tuple[int, int]],
                       core: list[tuple[int, int]]) -> list[tuple[int, int]]:
    """`core` plus the matched atoms it left out that are terminal in the reference or in `mol`
    and bonded in both to a core atom: an OH turning OTBS (or back) keeps its bond's direction,
    and only what it gains is laid out afresh. Unchanged if there are none (or no core)."""
    if not core:
        return core
    in_core = {m: r for r, m in core}
    extra = []
    for r, m in pairs:
        if m in in_core or min(ref.GetAtomWithIdx(r).GetDegree(), mol.GetAtomWithIdx(m).GetDegree()) != 1:
            continue
        if any(n.GetIdx() in in_core and ref.GetBondBetweenAtoms(r, in_core[n.GetIdx()]) is not None
               for n in mol.GetAtomWithIdx(m).GetNeighbors()):
            extra.append((r, m))
    return core + extra


LINEAR_TOL = 10.0  # degrees an sp atom may deviate from 180° after alignment (a choice, not a style value)
BOND_TOL = 0.15  # fraction a pinned layout's bond may differ from its median (a choice, not a style value)
ANGLE_TOL = 15.0  # degrees a pinned acyclic 2- or 3-bond atom's narrowest gap may fall below 120° (a choice)
OVERLAID_PER_BOND = 0.25  # non-bonded atoms nearer than this x the median bond overlap (a choice; geometry_checks too)


def bent_linear_atoms(mol: Chem.Mol) -> list[int]:
    """Atoms that must be drawn straight (two neighbors and a triple bond or two double bonds:
    O=N+=O, C≡N, allenes) but whose layout bends them by more than LINEAR_TOL."""
    pts = coords(mol)
    out = []
    for a in mol.GetAtoms():
        bonds = a.GetBonds()
        orders = sorted(b.GetBondType() for b in bonds)
        if len(bonds) != 2 or not (Chem.BondType.TRIPLE in orders
                                   or orders == [Chem.BondType.DOUBLE, Chem.BondType.DOUBLE]):
            continue
        p, (q, r) = pts[a.GetIdx()], (pts[n.GetIdx()] for n in a.GetNeighbors())
        v, w = (q[0] - p[0], q[1] - p[1]), (r[0] - p[0], r[1] - p[1])
        cos = (v[0] * w[0] + v[1] * w[1]) / max(math.hypot(*v) * math.hypot(*w), 1e-12)
        if 180.0 - math.degrees(math.acos(max(-1.0, min(1.0, cos)))) > LINEAR_TOL:
            out.append(a.GetIdx())
    return out


def off_arm_metals(mol: Chem.Mol) -> list[int]:
    """Metals _square_planar draws on arms (a cross or a line) whose layout puts a bond more
    than LINEAR_TOL off them (a Pd(II) pinned to Pd(0)'s P-Pd-P, its new ligands placed by
    CoordGen), or whose order round the cross contradicts the SMILES's @SP (cis for trans)."""
    pts = coords(mol)
    out = []
    for a in mol.GetAtoms():
        i = a.GetIdx()
        if not _arm_metal(mol, i):
            continue
        c = pts[i]
        dirs = [direction_deg(c, pts[n.GetIdx()]) for n in a.GetNeighbors()]
        if any(_off(d - dirs[0], _ARM_STEP[a.GetDegree()]) > LINEAR_TOL for d in dirs):
            out.append(i)
            continue
        drawn = sorted((n.GetIdx() for n in a.GetNeighbors()),
                       key=lambda j: math.atan2(-(pts[j][1] - c[1]), pts[j][0] - c[0]))
        want = _cross_order(mol, i, pts)
        turns = [want[k:] + want[:k] for k in range(len(want))]
        if drawn not in turns + [t[::-1] for t in turns]:  # either way round (a mirror image)
            out.append(i)
    return out


def uneven_bonds(mol: Chem.Mol) -> list[int]:
    """Bonds longer or shorter than the median by more than BOND_TOL (a ring closed across
    pinned atoms, as in perkin's tetrahedral intermediate)."""
    pts = coords(mol)
    lengths = [math.dist(pts[b.GetBeginAtomIdx()], pts[b.GetEndAtomIdx()]) for b in mol.GetBonds()]
    if not lengths:
        return []
    med = statistics.median(lengths)
    return [i for i, d in enumerate(lengths) if abs(d / med - 1) > BOND_TOL]


def crowded_atoms(mol: Chem.Mol) -> list[int]:
    """Acyclic atoms with 2 or 3 neighbors whose narrowest angle between bonds is under
    120° - ANGLE_TOL (a trigonal anion pinned to a tetrahedral drawing's 60° gap)."""
    pts = coords(mol)
    ring = mol.GetRingInfo()
    out = []
    for a in mol.GetAtoms():
        if a.GetDegree() not in (2, 3) or ring.NumAtomRings(a.GetIdx()):
            continue
        p = pts[a.GetIdx()]
        dirs = sorted(direction_deg(p, pts[n.GetIdx()]) % 360
                      for n in a.GetNeighbors())
        gaps = [b - a_ for a_, b in zip(dirs, dirs[1:])] + [360 - dirs[-1] + dirs[0]]
        if min(gaps) < 120 - ANGLE_TOL:
            out.append(a.GetIdx())
    return out


def overlaid_atoms(mol: Chem.Mol) -> list[int]:
    """Atoms of a layout that lays one group over another: non-bonded atoms nearer than
    OVERLAID_PER_BOND x the median bond, or the ends of two bonds with no shared atom that
    cross (a tolyl pinned across a PMe3 on the core shared with the reactant). The layout-time
    twin of label_checks.check_overlaid."""
    pts = coords(mol)
    ends = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in mol.GetBonds()]
    if not ends:
        return []
    lim = OVERLAID_PER_BOND * statistics.median(math.dist(pts[i], pts[j]) for i, j in ends)
    bonded = {frozenset(e) for e in ends}
    out = set()
    for i, j in itertools.combinations(range(mol.GetNumAtoms()), 2):
        if frozenset((i, j)) not in bonded and math.dist(pts[i], pts[j]) < lim:
            out |= {i, j}
    for e1, e2 in itertools.combinations(ends, 2):
        if not set(e1) & set(e2) and segments_cross(*(pts[i] for i in e1 + e2)):
            out |= set(e1 + e2)
    return sorted(out)


def _fit_angle(pts: list[Point], ref_pts: list[Point], pairs) -> tuple[float, float]:
    """(rotation in deg, residual): the rigid rotation that best carries the matched atoms of
    `pts` onto `ref_pts` (2D Kabsch on centered points; screen frame, as geometry.rotate)."""
    p = [pts[m] for _, m in pairs]
    q = [ref_pts[r] for r, _ in pairs]
    cp = (statistics.fmean(x for x, _ in p), statistics.fmean(y for _, y in p))
    cq = (statistics.fmean(x for x, _ in q), statistics.fmean(y for _, y in q))
    p = [(x - cp[0], -(y - cp[1])) for x, y in p]  # y up, so the angle is counter-clockwise
    q = [(x - cq[0], -(y - cq[1])) for x, y in q]
    dot = sum(a[0] * b[0] + a[1] * b[1] for a, b in zip(p, q))
    cross = sum(a[0] * b[1] - a[1] * b[0] for a, b in zip(p, q))
    t = math.degrees(math.atan2(cross, dot))
    k = math.cos(math.radians(t))
    s_ = math.sin(math.radians(t))
    res = sum((a[0] * k - a[1] * s_ - b[0]) ** 2 + (a[0] * s_ + a[1] * k - b[1]) ** 2 for a, b in zip(p, q))
    return t, res


def _collinear(pts: list[Point]) -> bool:
    if len(pts) < 3:
        return True
    a = pts[0]
    b = max(pts, key=lambda p: math.dist(p, a))
    d = math.dist(a, b)
    return d < 1e-9 or all(abs((b[0] - a[0]) * (p[1] - a[1]) - (b[1] - a[1]) * (p[0] - a[0])) / d < 0.05 * d
                           for p in pts)


def orient_to(mol: Chem.Mol, ref: Chem.Mol, pairs: list[tuple[int, int]], relayout: bool = True,
              chicken_foot: bool = True, stubs=None) -> None:
    """Orient mode: the species' own layout (CoordGen, unless `relayout` is off: a molfile keeps
    its coordinates), turned (and mirrored, when at least 3 non-collinear atoms are matched and
    `relayout` is on) to best fit the matched atoms onto the reference's, then snapped to the
    best auto_rotation within 30° of that fit, so bonds sit on ChemDraw's grid and still point
    the way the reactant's did (with `stubs`, the best one there whose drawing has no stub bond:
    _rotation_without_stubs). Nothing is pinned."""
    if relayout:
        layout_2d(mol, chicken_foot)
    pts, ref_pts = coords(mol), coords(ref)
    fits = [(pts, *_fit_angle(pts, ref_pts, pairs))]
    if relayout and not _collinear([ref_pts[r] for r, _ in pairs]):
        mirrored = [(-x, y) for x, y in pts]
        fits.append((mirrored, *_fit_angle(mirrored, ref_pts, pairs)))
    pts, t, _ = min(fits, key=lambda f: f[2])
    r = _rotation_without_stubs(mol, pts, auto_rotations(mol, pts, near=t), stubs)
    set_coords(mol, [rotate(p, r) for p in pts])


def prepare(mol: Chem.Mol, name: str, bond_length: float, opts: LayoutOptions | None = None, *,
            from_file: bool = False, refs: list[Prepared] | None = None, flips=(), wedge_on=()) -> Prepared:
    """_layout, then the species' local edits on the final layout: `flips` ((m, n) atom maps,
    flip_about in order; a product aligned to this species takes the flipped coordinates) and
    `wedge_on` ((center, neighbor) atom maps, kept for to_molecule)."""
    p = _layout(mol, name, bond_length, opts or LayoutOptions(), from_file, refs)
    apply_flips(p.mol, flips)
    p.wedge_on = list(wedge_on)
    if p.wedge_on:  # its errors now, where the caller names the species
        _stereo(Chem.Mol(p.mol), p.wedge_on, set(p.geometric_stereo or ()))
    return p


def _layout(mol: Chem.Mol, name: str, bond_length: float, opts: LayoutOptions, from_file: bool = False,
            refs: list[Prepared] | None = None) -> Prepared:
    """Condense abbreviations, then the first species feature (features.FEATURES, in order) whose
    layout takes it: a polymer, a chain end, a haptic or coordination complex, a transition state,
    a chair, a bridged bicyclic cage. Each has its own layout and aligns to nothing (nothing aligns
    to a chair or cage either: its pseudo-3D coordinates would bend a flat drawing).

    Otherwise lay out against the best of `refs`: the one whose stable
    core (stable_core) is largest, then with the most matched atoms. Pin mode: with a core of at
    least 3 atoms, those atoms keep the reference's coordinates (align_coords), first the core of the
    match grown across bonds whose order changed (order_change_extension), then the core with the
    matched terminal atoms on it (terminal_extension: an OH turning OTBS), then without; with no core, all
    matched atoms (≥ 3) do, which suits a trigonal center turning tetrahedral (acetone to the
    cyanohydrin alkoxide). Either is rejected if it bends an sp atom (nitronium on bent HNO3
    atoms), stretches a bond (a ring closed across pinned atoms), crowds an acyclic atom's
    bonds (a trigonal anion on chloroform's tetrahedron), lays one group over another
    (overlaid_atoms: Suzuki's tolyl across a PMe3) or takes a metal off its cross or line
    (off_arm_metals), or can't be held at all (AlignmentError); one that draws a stub bond between
    two labels (`stubs`) gives way to orient mode when that draws none (inbox 2026-12-07: the
    Tsuji–Trost σ-allyl cation pinned to the square-planar Pd(II) left a P–Pd stub). Otherwise orient mode (orient_to): the species' own layout, turned the way the
    matched atoms point in the reference; nothing pinned. No reference: its own layout (SMILES:
    CoordGen, a feature's relayout (atrop), then the orientation, default auto; molfile: its own
    layout, oriented as asked)."""
    from . import features
    mol = condense(mol, opts.abbreviate, name, opts.registry)
    for f in features.FEATURES:
        if f.layout is not None:
            p = f.layout(mol, name, bond_length, opts, from_file, refs)
            if p is not None:
                p.own_layout = f.own_layout
                return p
    chicken_foot, stubs = opts.chicken_foot, opts.stubs
    best = None
    for ref in refs or []:
        if ref.geometric_stereo is not None or ref.own_layout:  # a chair or cage, or its own layout
            continue
        pairs = correspondence(ref.mol, mol)
        if not pairs:
            continue
        core = stable_core(ref.mol, mol, pairs)
        key = (len(core) >= 3, len(core), len(pairs))
        if best is None or key > best[0]:
            best = (key, ref, pairs, core)
    if best:
        _, ref, pairs, core = best
        wide = terminal_extension(ref.mol, mol, pairs, core)
        tries = ([wide] if wide != core else []) + [core] + ([pairs] if not core and len(pairs) >= 3 else [])
        grown = order_change_extension(ref.mol, mol, pairs)
        grown_core = stable_core(ref.mol, mol, grown) if grown else []
        if len(grown_core) > len(core):  # first: the match across bonds whose order changed
            tries = [grown_core] + tries
        stubby = None  # the first pinned layout that draws a stub bond (`stubs`)
        for pins in tries:
            if not pins:
                continue
            pinned = Chem.Mol(mol)
            try:
                align_coords(pinned, ref.mol, pins, chicken_foot)
            except AlignmentError:  # RDKit can't hold them either (a ligand's P pinned as a cross)
                continue
            if not (bent_linear_atoms(pinned) or uneven_bonds(pinned) or crowded_atoms(pinned)
                    or overlaid_atoms(pinned) or off_arm_metals(pinned)):
                _outward_hs(pinned)
                p = Prepared(pinned, name, bond_length, ref.scale, ref.name, pins)  # `matched`: the pinned atoms
                if stubs is None or not stubs(Chem.Mol(pinned))[0]:  # stubs only: a pinned layout's crowded
                    return p  # bonds are stretched (stretch.py), its alignment kept
                stubby = stubby or p
        orient_to(mol, ref.mol, pairs, relayout=not from_file, chicken_foot=chicken_foot, stubs=stubs)
        if stubby is not None and stubs(Chem.Mol(mol))[0]:
            return stubby  # turning it doesn't clear the stub either: keep the pinned atoms
        return Prepared(mol, name, bond_length, layout_scale(mol, bond_length), ref.name)
    rotate_deg = opts.rotate
    if from_file:
        _orient_molfile(mol, rotate_deg or 0.0, opts.flip_h, opts.flip_v)
    else:
        layout_2d(mol, chicken_foot)
        for f in features.FEATURES:  # a feature's own changes to the CoordGen layout (atrop: the axis)
            if f.relayout is not None and f.relayout(mol) and rotate_deg in (None, "auto"):
                rotate_deg = 0.0  # it keeps the layout's turn (atrop: the axis stays vertical, style-spec.md §24)
        orient(mol, "auto" if rotate_deg is None else rotate_deg, opts.flip_h, opts.flip_v, stubs)
    return Prepared(mol, name, bond_length, layout_scale(mol, bond_length))


def bridged_atoms(m: Molecule) -> list[int]:
    """Atoms of the molecule's bridged ring systems: two SSSR rings that share three or more atoms
    (norbornane, camphor, tropanes, morphine, reserpine's lactone). CoordGen draws only the simplest
    readably (inbox 2026-12-04)."""
    out: set[int] = set()
    for r1, r2 in itertools.combinations(m.rings, 2):
        if len(set(r1) & set(r2)) >= 3:
            out |= set(r1) | set(r2)
    return sorted(out)


def translate(m: Molecule, d: Point) -> None:
    for a in m.atoms:
        a.x, a.y = add(a.p, d)


def centroid(m: Molecule) -> Point:
    return (statistics.fmean(a.x for a in m.atoms), statistics.fmean(a.y for a in m.atoms))
