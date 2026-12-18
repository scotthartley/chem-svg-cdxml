"""Scheme spec: YAML validated with pydantic (references/schema/).

    preset: acs1996                      # or acs1996_x0.8, acs1996_x0.6, any in presets/, or a .yaml path
                                         # (relative to the spec; references/extending.md)
    species:
      ester:  {smiles: "COC(=O)c1ccc(O)cc1", abbreviate: [OMe]}
      bnbr:   {smiles: "BrCc1ccccc1"}
      ether:  {smiles: "COC(=O)c1ccc(OCc2ccccc2)cc1", abbreviate: [OMe, OBn]}
      alanine:
        molfile: templates/m1/m1_set_x1.0__3.mol
        orientation: {rotate: 30, flip_h: false, flip_v: false}
    steps:                               # M2: one linear row
      - {from: [ester, bnbr], to: ether, above: K2CO3, below: "acetone, reflux"}
      - {to: alcohol, stages: ["*n*-BuLi, THF, −78 °C", "H3O+"]}   # from: the previous `to`
    numbers: {ester: 1, bnbr: 2, ether: "3a"}
    align: auto                          # or false; per species: align: false | align_to: <name>

A spec without `steps` is an M1 spec: its species are drawn side by side, unchanged from M1.

M3 mechanisms: a step lists curved arrows, drawn on its reactants and checked by electrons.py.

    steps:
      - from: [hydroxide, mebr]
        to: [methanol, bromide]
        arrows:
          - {type: two_electron, from: "lp(1)", to: "between(1,2)"}
          - {from: "bond(2-3)", to: "atom(3)"}         # type defaults to two_electron
    species:
      ether: {smiles: "...", show_lone_pairs: [4]}     # also draw these atoms' lone pairs
    overrides:
      arrows: [{step: 1, index: 0, bow: left, bulge: 0.6, tail_side: top}]

Endpoints use atom-map numbers: from lp(n), bond(a-b) / bond(a=b) / bond(a#b) (the written
order is checked), electron(n) (a radical); to atom(n) or between(a,b) (a new or stronger bond).

M4: resonance steps, several sequences, and wrapping into rows.

    layout: {width: 504}                 # pt; default: the preset's scheme.wrap_width
    steps:
      - {from: [benzene, nitronium], to: sigma_a, arrows: [...]}
      - resonance: [sigma_a, sigma_b, sigma_c]     # the first is the previous step's product
        arrows: [[...], [...]]                     # one list per contributor except the last
      - {from: [sigma_c, bisulfate], to: [nitrobenzene, acid]}
      - {new_row: true, from: [...], to: ...}     # a new sequence, on a new row

A step's `from` starts with one or more of the previous step's drawn products, in order, and
further reactants are added ("+ X"; above the arrow in a mechanism step). `omit: [names]` keeps
products for the electron bookkeeping but leaves them out of the drawing (a later step that adds
one draws it there); `over: [names]` puts added reactants above a mechanism step's arrow (the
first step's or a new row's too). A resonance step may follow a step with several products: the
first product opens the bracket and the rest are drawn after it ("+ HX").

Arrows: a step's arrow_type is forward (default), equilibrium (⇌), equilibrium_products or
equilibrium_reactants (unbalanced: the long shaft points to the favored side), retro (⇒, a
retrosynthetic step: from the target to its precursors), no_reaction (→ crossed out) or
no_reaction_hash (→ with two slashes); the last three on scheme steps without curved arrows. arrow_head
(standard | large) sets every reaction, equilibrium and ↔ head; default: the preset's.

    arrow_head: standard                 # e.g. to match a ChemDraw drawing with default heads at x1.0
    steps:
      - {from: acid, to: [base, hydronium], arrow_type: equilibrium_reactants, above: H2O}

Generic atoms (X, R, Nu): write a real element in the SMILES as a stand-in and relabel it by
atom-map number; the electron bookkeeping keeps the stand-in (Cl for a radical X·).

    species:
      xrad: {smiles: "[Cl:9]"}
      hx:   {smiles: "[H:7][Cl:9]"}
    labels: {9: X}                       # drawn X, HX

Lewis structures (M1 only): every atom labeled, bonds drawn as electrons, each center in its
VSEPR shape (geometry: lattice puts every bond on a square lattice); shapes overrides one atom.

    species:
      ccl4: {smiles: "ClC(Cl)(Cl)Cl", lewis: true}                  # = {electrons: shared}
      co2:  {smiles: "O=C=O", lewis: {electrons: formal_charge}}     # or oxidation_state
      hcn:  {smiles: "C#N", lewis: {bonds: lines}}                   # bond lines, lone pairs as dots
      water: {smiles: "[OH2:1]", lewis: {shapes: {1: bent}}}         # 120°; default straight

Charges: a formal charge of ±1 draws a plain sign, ±2 or more "2+" / "2−". Circled signs (⊕ / ⊖,
±1 only) for the whole spec, with a per-species override; charge_labels draws a text instead
(an oxidation state), by atom-map number, without changing the chemistry.

    charges: {circled: true}
    species:
      nitro: {smiles: "C[N+](=O)[O-]", circled_charges: false}
      iron:  {smiles: "[Fe+2:1]", charge_labels: {1: "+3"}}

Salts and solvates (display only; the SMILES is the free base): after the whole structure, or
inside one amine's label by atom-map number.

    species:
      pen:  {smiles: "CC(C)(S)[C@H](N)C(=O)O", salt: HCl}             # structure·HCl
      bnam: {smiles: "[NH2:1]Cc1ccccc1", salt: {atom: 1, text: HCl}}   # NH2·HCl (HCl·H2N facing left)

Bracketed ions (display only): [ structure ] with the overall charge at the ']' top right, by
default the SMILES's net charge; the atoms' own charges are hidden unless atom_charges: true.

    species:
      sulfate:  {smiles: "[O-]S(=O)(=O)[O-]", bracket: true}             # [SO4]2−
      ammonium: {smiles: "[NH4+]", lewis: true, bracket: true}           # [NH4]+, plain N
      copper:   {smiles: "N->[Cu](<-N)(<-N)<-N", bracket: {charge: "2+"}}  # override
      nitrate:  {smiles: "[O-][N+](=O)[O-]", bracket: {atom_charges: true}}
"""

from __future__ import annotations

import copy
import re
from dataclasses import dataclass, replace
from pathlib import Path
from typing import Annotated, Literal, Union

import yaml
from pydantic import (BaseModel, ConfigDict, Discriminator, Field, Tag, ValidationInfo, field_validator,
                      model_validator)
from rdkit import Chem

from . import abbrev, chem, colors, features, polymer, richtext
from . import formula as formulas
from . import coordination as coordination_mod
from .charges import parse_charge_text
from .preset import available, is_path

REPO_ROOT = Path(__file__).resolve().parents[2]
ArrowType = Literal["forward", "equilibrium", "equilibrium_products", "equilibrium_reactants", "retro", "no_reaction",
                    "no_reaction_hash"]  # arrows.ARROW_TYPES
STRAIGHT_ONLY = ("retro", "no_reaction", "no_reaction_hash")  # arrows.STRAIGHT_ONLY: scheme steps only, no curved arrows
LABEL_TEXT = re.compile(r"^[A-Z][a-z]?'*$")  # a generic atom label: X, R, Nu, R'
PRIME = "\u2032"  # ′: a generic label's apostrophe as drawn (R' → R′)


@dataclass(frozen=True)
class Endpoint:
    """A parsed arrow endpoint: kind lp | bond | electron | atom | between; atoms are map
    numbers; order is the bond order written in bond(a-b) (1), bond(a=b) (2), bond(a#b) (3)."""
    kind: str
    atoms: tuple[int, ...]
    order: int | None = None
    text: str = ""


_ENDPOINT = re.compile(r"^\s*(lp|atom|electron)\(\s*(\d+)\s*\)\s*$|^\s*bond\(\s*(\d+)\s*([-=#])\s*(\d+)\s*\)\s*$"
                       r"|^\s*between\(\s*(\d+)\s*,\s*(\d+)\s*\)\s*$")
SOURCES = ("lp", "bond", "electron")
TARGETS = ("atom", "between")


def parse_endpoint(text: str) -> Endpoint:
    m = _ENDPOINT.match(text)
    if not m:
        raise ValueError(f"arrow endpoint {text!r}: expected lp(n), bond(a-b), bond(a=b), bond(a#b), electron(n), "
                         "atom(n) or between(a,b) with atom-map numbers")
    if m.group(1):
        return Endpoint(m.group(1), (int(m.group(2)),), text=text.strip())
    if m.group(3):
        a, b = int(m.group(3)), int(m.group(5))
        if a == b:
            raise ValueError(f"arrow endpoint {text!r}: a bond needs two different atoms")
        return Endpoint("bond", (a, b), {"-": 1, "=": 2, "#": 3}[m.group(4)], text.strip())
    a, b = int(m.group(6)), int(m.group(7))
    if a == b:
        raise ValueError(f"arrow endpoint {text!r}: between needs two different atoms")
    return Endpoint("between", (a, b), text=text.strip())


def _color(v, where: str) -> str:
    if v is None:
        raise ValueError(f"{where}: color is empty; a hex colour must be quoted in YAML (color: '#D55E00'), "
                         "or # starts a comment")
    return colors.parse(v)


class CurvedArrow(BaseModel):
    model_config = ConfigDict(extra="forbid", populate_by_name=True)
    type: Literal["two_electron", "fishhook"] = "two_electron"
    from_: str = Field(alias="from")
    to: str
    color: str | None = None  # the arrow's ink: a palette or CSS name or '#RRGGBB' (colors.py); default black

    @field_validator("color", mode="before")
    @classmethod
    def _arrow_color(cls, v):
        return _color(v, "curved arrow")

    @field_validator("from_")
    @classmethod
    def _source(cls, v):
        e = parse_endpoint(v)
        if e.kind not in SOURCES:
            raise ValueError(f"arrow from {v!r}: an arrow starts at lp(n), bond(a-b) or electron(n)")
        return v

    @field_validator("to")
    @classmethod
    def _target(cls, v):
        e = parse_endpoint(v)
        if e.kind not in TARGETS:
            raise ValueError(f"arrow to {v!r}: an arrow ends at atom(n) or between(a,b)")
        return v

    @property
    def source(self) -> Endpoint:
        return parse_endpoint(self.from_)

    @property
    def target(self) -> Endpoint:
        return parse_endpoint(self.to)

    @property
    def electrons(self) -> int:
        return 2 if self.type == "two_electron" else 1


class ArrowOverride(BaseModel):
    """Semantic adjustments to one curved arrow (design.md §5): no raw coordinates."""
    model_config = ConfigDict(extra="forbid", allow_inf_nan=False)
    step: int  # 1-based
    index: int  # 0-based, in the step's `arrows` list
    bow: Literal["left", "right"] | None = None  # side of the tail -> head direction the arrow leaves toward
    tail_side: Literal["top", "right", "bottom", "left"] | None = None  # which lone pair (lp tails)
    approach: Literal["top", "right", "bottom", "left"] | None = None  # the side of the target the head comes in from
    bulge: float | None = Field(None, ge=0.1, le=2)  # handle lengths × this (1: automatic; smaller is flatter)

    @model_validator(mode="before")
    @classmethod
    def _retired(cls, data):
        if isinstance(data, dict):
            if "curvature" in data:
                raise ValueError("overrides.arrows: curvature is retired: use bulge (0.1-2, handle lengths × this; "
                                 "smaller is flatter) or approach (top|right|bottom|left: the side the head comes in from)")
            if "shape" in data:
                raise ValueError("overrides.arrows: shape is retired: every arrow is one curve set by its end "
                                 "directions; use approach (top|right|bottom|left) or bulge (0.1-2)")
        return data


class Overrides(BaseModel):
    model_config = ConfigDict(extra="forbid")
    arrows: list[ArrowOverride] = Field(default_factory=list)


class Orientation(BaseModel):
    model_config = ConfigDict(extra="forbid", allow_inf_nan=False)
    rotate: float | Literal["auto"] | None = None  # degrees, counter-clockwise on screen
    flip_h: bool = False
    flip_v: bool = False


class LewisOptions(BaseModel):
    model_config = ConfigDict(extra="forbid")
    # shared: each bond as 1-3 shared pairs; formal_charge: each bond's electrons split between its
    # atoms; oxidation_state: all to the more electronegative atom (references/schema/lewis.md)
    electrons: Literal["shared", "formal_charge", "oxidation_state"] = "shared"
    # dots: shared pairs as dots; lines: bond lines between the labels (shared only)
    bonds: Literal["dots", "lines"] = "dots"
    # vsepr: each center in its VSEPR shape on a 30° grid; lattice: every bond on a square lattice
    geometry: Literal["vsepr", "lattice"] = "vsepr"
    # atom-map number -> shape, overriding the default (lewis.lewis_shape_fits says which fit)
    shapes: dict[int, Literal["linear", "bent", "trigonal", "square", "tbp", "octahedral", "pbp"]] = Field(default_factory=dict)

    @model_validator(mode="after")
    def _lines_shared(self):
        if self.bonds == "lines" and self.electrons != "shared":
            raise ValueError(f"lewis: bonds: lines draws shared pairs as lines; electrons: {self.electrons} "
                             "needs bonds: dots")
        return self


class ChargeOptions(BaseModel):
    model_config = ConfigDict(extra="forbid")
    circled: bool = False  # ±1 signs in a ring (⊕ / ⊖); a species' circled_charges overrides it


class ChairOptions(BaseModel):
    """Draw the species' six-membered ring as a chair (chair.py, style-spec.md §14.1). Atoms are
    atom-map numbers."""
    model_config = ConfigDict(extra="forbid")
    ring: list[int] | None = None  # the ring's six atoms, when there is more than one six-membered ring
    flip: bool = False  # the other ring flip (default: the bulkier groups equatorial, by A-values)
    axial: list[int] = Field(default_factory=list)  # substituent atoms that must be axial (picks the flip)
    equatorial: list[int] = Field(default_factory=list)
    start: int | None = None  # ring atom drawn on the right tip of the chair
    rings: list[list[int]] | None = None  # a fused or spiro pair drawn together (style-spec.md §14.3)
    boat: bool = False  # the ring as a boat (§14.3)

    @model_validator(mode="after")
    def _consistent(self):
        if self.ring is not None and len(set(self.ring)) != 6:
            raise ValueError(f"chair: ring must list six atom-map numbers (got {self.ring})")
        if self.rings is not None:
            if self.ring is not None:
                raise ValueError("chair: give ring or rings, not both")
            if len(self.rings) != 2 or any(len(set(r)) not in (5, 6) for r in self.rings):
                raise ValueError(f"chair: rings must list two rings of five or six atom-map numbers (got {self.rings})")
        if self.boat and (self.flip or self.axial or self.equatorial or self.rings):
            raise ValueError("chair: a boat takes no flip, axial, equatorial or rings")
        if self.flip and (self.axial or self.equatorial):
            raise ValueError("chair: give flip or axial / equatorial, not both (axial / equatorial pick the flip)")
        return self


class AbbrevDef(BaseModel):
    """A spec's own abbreviation (abbrev.py, style-spec.md §3.5). `smiles` with one `*` (the bond
    to the rest); none for a text label (drawn through `labels:`). `kind`: group (merges into a
    heteroatom's label: O + Xyz -> OXyz), formula (default with smiles) or text (default without).
    `text`: richtext markup (*t*-Bu); `reversed`: the right-justified text where the rule is wrong."""
    model_config = ConfigDict(extra="forbid")
    smiles: str | None = None
    kind: Literal["group", "formula", "text"] | None = None
    text: str | None = None
    reversed: str | None = None
    nickname: bool | None = None


class PolymerRepeat(BaseModel):
    """A repeat inside a unit (style-spec.md §17.2, polymer_2_x1.0), bracketed with its own subscript: its
    atoms by map number in the unit's SMILES; branches off them that hold no `*` and don't lead back to the
    chain belong to it too (a phenyl needn't be mapped). Exactly two bonds leave it, its crossing bonds. On
    the unit's backbone it is nested (-[...(OCH2CH2)m...]n-); on a branch it is a graft, drawn down from the
    backbone with its brackets across the branch, its free end a further `*` in the unit, or with `end` an
    end group: `end` is the map number of its first atom, bonded to the repeat, and that atom's branch is
    drawn after the bracket (-(CH2CH2O)m-CH3; inbox 2026-12-16). `shape`: round (parentheses, the
    reference's) or square."""
    model_config = ConfigDict(extra="forbid")
    atoms: list[int] = Field(min_length=1)
    end: int | None = None
    label: int | str = "m"
    shape: Literal["round", "square"] = "round"


class PolymerUnit(BaseModel):
    """A repeat unit: SMILES with two `*`, the first the head (drawn on the left), the second the tail.
    `label`: a block's subscript (block copolymers only). `bracket: false`: a block copolymer's
    segment drawn without brackets, between two blocks (explicit atoms joining them). `repeats`: repeats
    inside the unit (PolymerRepeat); a graft's free end is a further `*`, bonded to the graft's repeat."""
    model_config = ConfigDict(extra="forbid")
    smiles: str
    label: int | str | None = None
    bracket: bool = True
    repeats: list[PolymerRepeat] = Field(default_factory=list)


BLOCK_LABELS = "lmn"  # default block subscripts, the last block's n (polymer_x1.0: m, n)


class Polymer(BaseModel):
    """A polymer drawn with repeat-unit brackets (polymer.py, style-spec.md §17). `start` / `end`: end
    groups, SMILES with one `*` (the bond to the chain); without one the chain end is a dangling bond.
    kind homo: one unit; random: one bracket pair round all units, a slash across each bond between
    them, `ratio` (e.g. "70:30") centered below; block: one bracket pair per unit, `label` per unit.
    `label`: the subscript of homo and random (n, x, 10, n-1; letters are set italic)."""
    model_config = ConfigDict(extra="forbid")
    units: list[PolymerUnit] = Field(min_length=1)
    start: str | None = None
    end: str | None = None
    kind: Literal["homo", "random", "block"] = "homo"
    label: int | str | None = None
    ratio: str | None = None
    crosslink: "Crosslink | None" = None

    @field_validator("units", mode="before")
    @classmethod
    def _unit_strings(cls, v):
        return [{"smiles": u} if isinstance(u, str) else u for u in v] if isinstance(v, list) else v

    @model_validator(mode="after")
    def _kind(self):
        n = len(self.units)
        if self.kind == "homo" and n != 1:
            raise ValueError(f"polymer: kind homo takes one unit ({n} given); use kind random or block for a copolymer")
        if self.kind != "homo" and n < 2:
            raise ValueError(f"polymer: kind {self.kind} needs two or more units")
        if self.ratio is not None and self.kind != "random":
            raise ValueError("polymer: ratio is drawn under a random copolymer only (kind: random)")
        if self.kind == "block":
            if self.label is not None:
                raise ValueError("polymer: a block copolymer's subscripts go on its units (units: [{smiles, label}])")
        elif any(u.label is not None for u in self.units):
            raise ValueError("polymer: unit labels are for block copolymers; use polymer.label")
        loose = [k for k, u in enumerate(self.units) if not u.bracket]
        if loose and self.kind != "block":
            raise ValueError("polymer: bracket: false is for a block copolymer's segment between blocks (kind: block)")
        for k in loose:
            if k in (0, n - 1):
                side = "start" if k == 0 else "end"
                raise ValueError(f"polymer: unit {k + 1} has bracket: false at the chain's {side}; "
                                 f"give its atoms as polymer.{side} instead")
            if self.units[k].label is not None:
                raise ValueError(f"polymer: unit {k + 1} has bracket: false, so no subscript: drop its label")
        blocks = [u for u in self.units if u.bracket]
        if self.kind == "block" and len(blocks) > len(BLOCK_LABELS) and any(u.label is None for u in blocks):
            raise ValueError(f"polymer: more than {len(BLOCK_LABELS)} blocks: give each unit a label")
        for k, u in enumerate(self.units, 1):
            if u.repeats and not u.bracket:
                raise ValueError(f"polymer: unit {k} has bracket: false; a repeat goes in a bracketed unit")
            seen: set[int] = set()
            for r in u.repeats:
                if seen & set(r.atoms):
                    raise ValueError(f"polymer: unit {k}: atom {min(seen & set(r.atoms))} is in two repeats; "
                                     "repeats can't share atoms")
                seen |= set(r.atoms)
        if self.crosslink is not None:
            other = self.crosslink.polymer
            if other.crosslink is not None:
                raise ValueError("polymer: crosslink: the crosslinked chain can't have a crosslink of its own")
            for what, q in (("polymer", self), ("polymer.crosslink.polymer", other)):
                if q.kind == "block":
                    raise ValueError(f"{what}: a crosslinked chain is homo or random (kind block isn't drawn crosslinked)")
        return self

    def labels(self) -> list[str]:
        """The subscript of each bracket pair, left to right (bracket: false units have none)."""
        if self.kind != "block":
            return [str(self.label) if self.label is not None else "n"]
        blocks = [u for u in self.units if u.bracket]
        default = BLOCK_LABELS[len(BLOCK_LABELS) - len(blocks):]
        return [str(u.label) if u.label is not None else default[k] for k, u in enumerate(blocks)]


class Crosslink(BaseModel):
    """A second chain joined to the polymer by one bond (style-spec.md §17.2, polymer_2_x1.0): `polymer`, a
    homo or random polymer drawn below the first, and `bond`, the map numbers of the bond's atoms, the first in
    this polymer's units, the second in the crosslinked chain's. Chains with the same subscript share one
    bracketed group (four brackets), as the reference's."""
    model_config = ConfigDict(extra="forbid")
    polymer: Polymer
    bond: tuple[int, int]


Polymer.model_rebuild()


SALT_DOTS = "·•⋅"  # U+00B7 (drawn), U+2022, U+22C5: a salt text starting with one is an error


class Salt(BaseModel):
    """A species' salt or solvate, drawn after a middle dot (inbox 2026-12-01; style-spec.md §3.7,
    unmeasured): after the whole structure (atom None: "structure·HCl"), or inside the label of
    the atom with map number `atom` (NH2·HCl, HCl·H2N). Display only: the bookkeeping sees the
    free-base SMILES."""
    model_config = ConfigDict(extra="forbid")
    text: str  # richtext (HCl, 2HCl, H2O, TFA, *p*-TsOH); the "·" is drawn, not written
    atom: int | None = None  # a map number on one labeled atom of the species

    @model_validator(mode="before")
    @classmethod
    def _short(cls, data):
        return {"text": str(data)} if isinstance(data, (str, int, float)) else data

    @field_validator("text")
    @classmethod
    def _text(cls, v):
        v = v.strip()
        if not v:
            raise ValueError("salt: the text is empty (salt: HCl)")
        if v[0] in SALT_DOTS:
            raise ValueError(f"salt: {v!r}: write it without the dot (salt: {v[1:].strip()}); the '·' is drawn")
        richtext.check_glyphs(richtext.parse(v), v, "salt")
        return v


def charge_text(n: int) -> str:
    """A net charge as drawn text: 1 -> "+", -2 -> "2−" (digits first, U+2212); 0 is an error."""
    if not n:
        raise ValueError("a charge of 0 has no text")
    return f"{abs(n) if abs(n) > 1 else ''}{'+' if n > 0 else '−'}"


class Bracket(BaseModel):
    """A species drawn in square brackets with its overall charge at the ']' top right ([NH4]⁺,
    [SO4]²⁻; style-spec.md §20, user decisions 2026-12-03, unmeasured placement). Display only."""
    model_config = ConfigDict(extra="forbid")
    # None: the SMILES's net formal charge (none drawn when neutral); else a charge text ("2-", "+3")
    charge: str | None = None
    atom_charges: bool = False  # true: the atoms' own charges are drawn inside the bracket as well

    @model_validator(mode="before")
    @classmethod
    def _short(cls, data):
        return {} if data is True else data

    @field_validator("charge", mode="before")
    @classmethod
    def _charge(cls, v):
        if v is None:
            return v
        if isinstance(v, bool):
            raise ValueError(f"bracket.charge: {v!r} is not a charge text (write \"2-\", \"+\", \"3+\")")
        if isinstance(v, int):  # charge: -2 (YAML reads it as a number)
            if v == 0:
                raise ValueError("bracket.charge: 0: leave charge out for a neutral species (no charge is drawn)")
            return charge_text(v)
        v = str(v).strip()
        try:
            parse_charge_text(v)
        except ValueError as e:
            raise ValueError(f"bracket.charge: {e}") from None
        return v.replace("-", "−")


def map_pairs(items) -> list[tuple[int, int]]:
    """'m-n' strings (bonds, flip_about, wedge_on, partial bonds) as (m, n) atom-map pairs."""
    return [tuple(int(x) for x in str(p).split("-")) for p in items]


class Highlight(BaseModel):
    """One colour's highlighted atoms and bonds (style-spec.md §18). An atom is coloured whole: its
    label with its H's, its charge sign and its dots; a bond with all its lines (a wedge, a hash).
    Atoms are atom-map numbers, bonds "m-n" pairs of them."""
    model_config = ConfigDict(extra="forbid")
    atoms: list[int] = Field(default_factory=list)
    bonds: list[str] = Field(default_factory=list)
    color: str = colors.PALETTE[colors.DEFAULT]

    @field_validator("color", mode="before")
    @classmethod
    def _hl_color(cls, v):
        return _color(v, "highlight")

    @field_validator("bonds")
    @classmethod
    def _bond_pairs(cls, v):
        for p in v:
            parts = str(p).split("-")
            if len(parts) != 2 or not all(x.strip().isdigit() for x in parts) or parts[0].strip() == parts[1].strip():
                raise ValueError(f"highlight: bonds entry {p!r} must look like '1-2' (the atom ids of a bond: map number, else 1-based index)")
        return v

    @model_validator(mode="after")
    def _something(self):
        if not self.atoms and not self.bonds:
            raise ValueError("highlight: give atoms (map numbers) or bonds ('1-2'), or both")
        return self

    def pairs(self) -> list[tuple[int, int]]:
        return map_pairs(self.bonds)


def _highlights(v):
    """highlight: one group (a mapping) or a list of them."""
    return [v] if isinstance(v, dict) else v


def highlight_colors(groups: list[Highlight], where: str) -> tuple[dict[int, str], dict[frozenset, str]]:
    """(atom map -> colour, {m, n} -> colour) of highlight groups; an atom or bond given two
    different colours is an error naming `where`."""
    atoms: dict[int, str] = {}
    bonds: dict[frozenset, str] = {}
    for g in groups:
        for key, d, items in (("atom", atoms, g.atoms), ("bond", bonds, [frozenset(p) for p in g.pairs()])):
            for k in items:
                if d.get(k, g.color) != g.color:
                    shown = k if key == "atom" else "-".join(map(str, sorted(k)))
                    raise ValueError(f"{where}highlight: {key} {shown} has two colours ({d[k]} and {g.color})")
                d[k] = g.color
    return atoms, bonds


PARTIAL_CHARGE_TEXT = {"+": "+", "-": "-", "−": "-", "δ+": "+", "δ-": "-", "δ−": "-"}


class TransitionState(BaseModel):
    """A species drawn as a transition state (ts.py, style-spec.md §19): its partial and hydrogen
    bonds (atom-map pairs, bonded in the SMILES), δ labels, explicit wedges and hashes (a TS center has
    no tetrahedral chirality to work them out from), and the ‡ brackets."""
    model_config = ConfigDict(extra="forbid")
    partial: list[str] = Field(default_factory=list)  # "m-n": dashed; a double bond in the SMILES: solid + dashed
    hbond: list[str] = Field(default_factory=list)  # "m-n": dotted hydrogen bond, one end an H atom
    partial_charges: dict[int, str] = Field(default_factory=dict)  # map -> "+" | "-" (δ+ / δ−)
    wedge: list[str] = Field(default_factory=list)  # "c-n": a wedge from c (narrow end) to n
    hash: list[str] = Field(default_factory=list)  # "c-n": a hashed wedge from c to n
    brackets: bool = True  # [ ]‡ round the species and its δ labels

    @field_validator("partial", "hbond", "wedge", "hash")
    @classmethod
    def _pairs(cls, v, info):
        for p in v:
            parts = str(p).split("-")
            if len(parts) != 2 or not all(x.strip().isdigit() for x in parts):
                raise ValueError(f"transition_state.{info.field_name} entry {p!r} must look like '1-2' "
                                 "(the atom-map numbers of a bond)")
        return v

    @field_validator("partial_charges")
    @classmethod
    def _charges(cls, v):
        out = {}
        for m, t in v.items():
            key = str(t).strip()
            if key not in PARTIAL_CHARGE_TEXT:
                raise ValueError(f"transition_state.partial_charges: {m}: {t!r} must be '+' or '-' (drawn δ+ / δ−)")
            out[m] = PARTIAL_CHARGE_TEXT[key]
        return out

    def pairs(self, key: str) -> list[tuple[int, int]]:
        return map_pairs(getattr(self, key))


class Loop(BaseModel):
    """A propagation loop beside the species (loop.py, style-spec.md §15.6): a small circular arrow
    for a step that gives the species back (Pn• + M → Pn+1•), its `text` (richtext, one line or a
    list: "+ M", k_p) outside it. `side`: where it sits (default: top; in a cycle, the side facing
    away from the circle's center). `smiles`: the monomer drawn as a structure beyond the text, in
    place of "M"."""
    model_config = ConfigDict(extra="forbid")
    text: str | list[str] = Field(default_factory=list)
    smiles: str | None = None
    side: Literal["top", "bottom", "left", "right"] | None = None
    direction: Literal["clockwise", "counterclockwise"] = "clockwise"

    @property
    def lines(self) -> list[str]:
        return [self.text] if isinstance(self.text, str) else list(self.text)

    @model_validator(mode="after")
    def _lines(self):
        blank = [k for k, t in enumerate(self.lines, 1) if not t.strip()]
        if blank:
            raise ValueError(f"loop text: line {blank[0]} is empty; leave it out")
        return self


class Haptic(BaseModel):
    """A metal bound to several atoms of one ligand at once (haptic.py, style-spec.md §21): η² (a bonded
    pair: an alkene), η³ (a chain of three: an allyl) or η⁵ / η⁶ (a whole ring: Cp, an arene). The ligand
    is its own fragment of the SMILES (`.`), not bonded to the metal."""
    model_config = ConfigDict(extra="forbid")
    metal: int  # atom-map number of the metal
    atoms: list[int] = Field(default_factory=list)  # atom-map numbers of the bound atoms
    ring: int | None = None  # in place of atoms (η⁵ / η⁶): the atom-map number of one atom of the bound ring

    @model_validator(mode="after")
    def _one(self):
        if bool(self.atoms) == (self.ring is not None):
            raise ValueError("haptic: give atoms (the bound atoms' map numbers) or ring (one ring atom's map number)")
        return self

    @field_validator("atoms")
    @classmethod
    def _eta(cls, v):
        if not v:
            return v
        if len(set(v)) != len(v):
            raise ValueError(f"haptic.atoms {v}: an atom is listed twice")
        if len(v) not in (2, 3, 5, 6):
            raise ValueError(f"haptic.atoms: η{len(v)} is not drawn; give 2 (alkene), 3 (allyl), 5 or 6 atoms "
                             "(a whole ring: Cp, an arene)")
        return v


class Coordination(BaseModel):
    """A metal's ligands at fixed directions (coordination.py, style-spec.md §22): `ligands` the donor atoms'
    map numbers in the shape's slot order (coordination.SLOT_NAMES), so cis / trans and Δ / Λ are the
    spec's choice. A chelate's two donors take two cis slots."""
    model_config = ConfigDict(extra="forbid")
    metal: int  # atom-map number of the metal
    shape: Literal["linear", "T", "square_planar", "tetrahedral", "trigonal_bipyramidal", "octahedral"]
    ligands: list[int]  # atom-map numbers of the donor atoms, in slot order

    @model_validator(mode="after")
    def _count(self):
        n = len(coordination_mod.SLOTS[self.shape])
        if len(self.ligands) != n:
            raise ValueError(f"coordination ({self.shape}, metal {self.metal}): {n} ligands in slot order "
                             f"({', '.join(coordination_mod.SLOT_NAMES[self.shape])}), got {len(self.ligands)}")
        if len(set(self.ligands)) != len(self.ligands):
            raise ValueError(f"coordination (metal {self.metal}): a ligand is listed twice")
        return self


class Axial(BaseModel):
    """A biaryl's chirality axis (atrop.py, style-spec.md §24): `axis` the two axis atoms' map numbers ("a-b", a
    drawn on top), `config` Ra / Sa or P / M (Ra = M, Sa = P), `ortho` syn (the halves mirror images, their
    higher-ranked ortho atoms on one side) or anti."""
    model_config = ConfigDict(extra="forbid")
    axis: str
    config: Literal["Ra", "Sa", "P", "M"]
    ortho: Literal["syn", "anti"] = "syn"

    @field_validator("axis", mode="before")
    @classmethod
    def _axis(cls, v):
        parts = str(v).split("-")
        if len(parts) != 2 or not all(p.strip().isdigit() for p in parts) or parts[0].strip() == parts[1].strip():
            raise ValueError(f"axial.axis {v!r}: two atom-map numbers, \"a-b\"")
        return f"{int(parts[0])}-{int(parts[1])}"

    def pair(self) -> tuple[int, int]:
        a, b = self.axis.split("-")
        return int(a), int(b)


class Species(BaseModel):
    model_config = ConfigDict(extra="forbid")
    smiles: str | None = None
    molfile: str | None = None
    polymer: Polymer | None = None  # in place of smiles / molfile: repeat units in brackets (style-spec.md §17)
    chain_ends: list[int] = Field(default_factory=list)  # atom maps of [*:k] atoms drawn as wavy chain ends
    bond_lengths: dict[str, float] = Field(default_factory=dict)  # "m-n" (atom maps) -> x bond_length (acyclic bonds)
    # crowded bonds between two labels drawn longer (stretch.py, style-spec.md §25): auto (the smallest step that clears
    # them, after auto rotation), off, or a factor (1.25, 1.5: that step on every crowded bond)
    long_bonds: Literal["auto", "off"] | float = "auto"
    flip_about: list[str] = Field(default_factory=list)  # "m-n" (atom maps): mirror the smaller side of acyclic bond m-n, in order
    wedge_on: list[str] = Field(default_factory=list)  # "c-n" (atom maps): stereocenter c's wedge or hash on its bond to n
    orientation: Orientation | None = None
    kekule: list[str] | None = None  # "m=n" atom-map pairs that are double bonds
    # explicit labels on terminal carbons (CH3): atom ids are atom-map numbers if set, else 1-based atom indices.
    # Molfile atom aliases (CH3, H3C, ...) are honored as well.
    show_carbons: Literal["none", "terminal"] | list[int | str] = "none"
    abbreviate: list[str] | None = None  # collapse these groups to labels (abbrev registry ∪ spec abbreviations): OMe, OBn, ...
    align: bool = True  # take the orientation of the species it is drawn from (steps); false = own layout
    align_to: str | None = None  # align to this species instead
    chicken_foot: bool = True  # false: keep CoordGen's layout round tBu / SiMe3 / SO3H-type centers (chem.chicken_feet)
    show_lone_pairs: list[int] = Field(default_factory=list)  # atom-map numbers whose lone pairs are drawn (M3)
    lewis: bool | LewisOptions | None = None  # Lewis structure (M1 only): true = {electrons: shared}
    circled_charges: bool | None = None  # None: the spec's charges.circled
    charge_labels: dict[int, str] = Field(default_factory=dict)  # atom-map number -> drawn charge text (+3, 2−); display only
    chair: bool | ChairOptions | None = None  # draw the six-membered ring as a chair (true = ChairOptions())
    front: list[str] = Field(default_factory=list)  # "m-n" bonds (atom maps) drawn whole where bonds cross (§14.2)
    # a bridged bicyclic cage (norbornane, [2.2.2], [3.2.1], [3.3.1]) on ChemDraw's template (bicyclic.py,
    # style-spec.md §23): perspective (the default), flat ([2.2.1] and [2.2.2]: the two longest bridges a
    # hexagon), or false (RDKit's layout)
    bicyclic: Literal["perspective", "flat", False] = "perspective"
    # carbenes / nitrenes ([C], [CH2], [N]) kept as two unpaired electrons; others are singlets (a lone pair).
    # Atom ids as in show_carbons.
    triplet: list[int | str] = Field(default_factory=list)
    # atoms whose implicit H's are drawn as H atoms (a stereocenter's H with its wedge); ids as in show_carbons
    show_h: list[int | str] = Field(default_factory=list)
    # display only, like coefficients: "HCl" (after the structure) or {atom: <map>, text: HCl} (in that label)
    salt: Salt | None = None
    # the molecular formula the structure should have (C8H8O2, C2H3O2-); checked by validate.py (formula.py)
    formula: str | None = None

    @field_validator("formula", mode="before")
    @classmethod
    def _formula_text(cls, v):
        if v is None:
            return v
        v = str(v).strip()
        try:
            formulas.parse(v)
        except ValueError as e:
            raise ValueError(str(e)) from None
        return v

    @model_validator(mode="after")
    def _formula_polymer(self):
        if self.formula is not None and self.polymer is not None and self.polymer.kind != "homo":
            raise ValueError(f"formula: a {self.polymer.kind} copolymer has no single repeat unit to check (on a "
                             "polymer, formula is the repeat unit's, kind homo only); leave formula out")
        return self

    # coloured atoms and bonds (style-spec.md §18): {atoms: [maps], bonds: ["1-2"], color} or a list of them
    highlight: list[Highlight] = Field(default_factory=list)

    @field_validator("highlight", mode="before")
    @classmethod
    def _highlight_list(cls, v):
        return _highlights(v)

    @model_validator(mode="after")
    def _highlight_once(self):
        highlight_colors(self.highlight, "")
        return self

    transition_state: TransitionState | None = None  # partial / hydrogen bonds, δ labels, [ ]‡ (ts.py)
    # η² / η³ / η⁵ / η⁶ ligands on a metal (haptic.py, style-spec.md §21): [{metal: 11, atoms: [1, 2, 3, 4, 5]}]
    haptic: list[Haptic] = Field(default_factory=list)
    aromatic_circles: bool = False  # aromatic rings drawn as a circle in single bonds (style-spec.md §21)
    loop: Loop | None = None  # a propagation loop beside the species (style-spec.md §15.6)

    @model_validator(mode="after")
    def _haptic(self):
        if not self.haptic and not self.aromatic_circles:
            return self
        key = "haptic" if self.haptic else "aromatic_circles"
        clash = [k for k, on in (("molfile", self.molfile is not None), ("polymer", self.polymer is not None),
                                 ("lewis", self.lewis not in (None, False)), ("chair", self.chair not in (None, False)),
                                 ("transition_state", self.transition_state is not None)) if on]
        if clash:
            raise ValueError(f"{key} can't be combined with {', '.join(clash)}")
        if self.haptic and self.align_to is not None:
            raise ValueError("haptic can't be combined with align_to (a haptic complex has its own layout, aligned to nothing)")
        seen: set[int] = set()
        for h in self.haptic:
            twice = seen & set(h.atoms)
            if twice:
                raise ValueError(f"haptic: atom {min(twice)} is in two haptic groups")
            seen |= set(h.atoms)
        rings = [h.ring for h in self.haptic if h.ring is not None]
        if len(set(rings)) != len(rings):
            raise ValueError(f"haptic: ring {rings[0]} is given twice")
        return self
    # atropisomers (atrop.py, style-spec.md §24): [{axis: "1-2", config: Ra}], each half marked as a ring in perspective
    axial: list[Axial] = Field(default_factory=list)

    @model_validator(mode="after")
    def _axial(self):
        if not self.axial:
            return self
        clash = [k for k, on in (("molfile", self.molfile is not None), ("polymer", self.polymer is not None),
                                 ("lewis", self.lewis not in (None, False)), ("chair", self.chair not in (None, False)),
                                 ("transition_state", self.transition_state is not None), ("haptic", bool(self.haptic)),
                                 ("aromatic_circles", self.aromatic_circles), ("coordination", bool(self.coordination))) if on]
        if clash:
            why = {"molfile": "draw the wedges in the molfile", "aromatic_circles": "a marked ring keeps its Kekulé bonds"}
            raise ValueError(f"axial can't be combined with {clash[0]}" + (f" ({why[clash[0]]})" if clash[0] in why else ""))
        return self

    @model_validator(mode="after")
    def _long_bonds_forced(self):
        """A forced long_bonds factor on a species whose bonds follow their own rules is refused; auto
        leaves them alone without a word."""
        if isinstance(self.long_bonds, str):
            return self
        clash = [k for k, on in (("lewis", self.lewis not in (None, False)), ("polymer", self.polymer is not None),
                                 ("transition_state", self.transition_state is not None)) if on]
        if clash:
            raise ValueError(f"long_bonds {self.long_bonds} can't be combined with {clash[0]} (its bonds are laid "
                             "out by its own rules; use bond_lengths on one bond instead)" if clash[0] != "lewis" else
                             f"long_bonds {self.long_bonds} can't be combined with lewis (lewis.bond_length sets its bonds)")
        return self

    # a metal's ligands at fixed directions (coordination.py, style-spec.md §22):
    # [{metal: 5, shape: octahedral, ligands: [1, 2, 3, 4, 6, 7]}], the ligands in the shape's slot order
    coordination: list[Coordination] = Field(default_factory=list)

    @model_validator(mode="after")
    def _coordination(self):
        if not self.coordination:
            return self
        clash = [k for k, on in (("molfile", self.molfile is not None), ("polymer", self.polymer is not None),
                                 ("lewis", self.lewis not in (None, False)), ("chair", self.chair not in (None, False)),
                                 ("transition_state", self.transition_state is not None),
                                 ("align_to", self.align_to is not None)) if on]
        if clash:
            why = {"molfile": "a molfile keeps its own layout", "align_to": "a coordination complex has its own "
                   "layout, aligned to nothing"}
            raise ValueError(f"coordination can't be combined with {clash[0]}"
                             + (f" ({why[clash[0]]})" if clash[0] in why else ""))
        metals = [c.metal for c in self.coordination]
        if len(set(metals)) != len(metals):
            raise ValueError("coordination: a metal is given twice")
        seen: set[int] = set()
        for c in self.coordination:
            twice = seen & set(c.ligands)
            if twice:
                raise ValueError(f"coordination: atom {min(twice)} is a ligand of two metals (a bridging ligand is not drawn yet)")
            seen |= set(c.ligands)
        by_metal = {c.metal: c for c in self.coordination}
        for k, h in enumerate(self.haptic):  # an η² / η³ group takes one slot, named by any of its atoms
            where = f"haptic {k + 1} (metal {h.metal})"
            c = by_metal.get(h.metal)
            if c is None:
                raise ValueError(f"{where}: its metal has no coordination entry; in a species with coordination, "
                                 "give every haptic metal one (its η group takes a slot)")
            if h.ring is not None:
                raise ValueError(f"{where}: an η⁵ / η⁶ ring can't take a coordination slot (it is drawn in perspective "
                                 "straight above or below its metal); leave coordination out: haptic lays out its "
                                 "piano stool or sandwich")
            named = [m for m in c.ligands if m in h.atoms]
            if len(named) != 1:
                raise ValueError(f"{where}: name its slot in coordination's ligands by one of its atoms {h.atoms} "
                                 f"({'none' if not named else 'more than one'} listed)")
        return self

    # [ structure ] with the overall charge at the top right (style-spec.md §20): true = {} (the net charge)
    bracket: Bracket | None = None

    @field_validator("bracket", mode="before")
    @classmethod
    def _bracket_off(cls, v):
        return None if v is False else v

    @model_validator(mode="after")
    def _bracket(self):
        if self.bracket is None:
            return self
        clash = [k for k, on in (("transition_state", self.transition_state is not None),
                                 ("polymer", self.polymer is not None), ("salt", self.salt is not None)) if on]
        if clash:
            why = {"transition_state": "a transition state already has its brackets",
                   "polymer": "a polymer has its own brackets",
                   "salt": "the salt's text would land inside the bracket"}[clash[0]]
            raise ValueError(f"bracket can't be combined with {', '.join(clash)} ({why})")
        return self

    @model_validator(mode="after")
    def _ts(self):
        if self.transition_state is None:
            return self
        clash = [k for k, on in (("molfile", self.molfile is not None), ("polymer", self.polymer is not None),
                                 ("lewis", self.lewis not in (None, False)), ("chair", self.chair not in (None, False)),
                                 ("chain_ends", bool(self.chain_ends)), ("salt", self.salt is not None),
                                 ("align_to", self.align_to is not None), ("triplet", bool(self.triplet))) if on]
        if clash:
            raise ValueError(f"transition_state can't be combined with {', '.join(clash)} (a transition state is "
                             "drawn from a SMILES with its own layout, aligned to nothing)")
        both = sorted(set(self.charge_labels) & set(self.transition_state.partial_charges))
        if both:
            raise ValueError(f"transition_state.partial_charges and charge_labels both on atom {both[0]}: give it one")
        return self

    @model_validator(mode="after")
    def _salt(self):
        if self.salt is None:
            return self
        clash = [k for k, on in (("lewis", self.lewis not in (None, False)), ("chair", self.chair not in (None, False)),
                                 ("polymer", self.polymer is not None)) if on]
        if clash:
            raise ValueError(f"salt can't be combined with {', '.join(clash)}")
        return self

    @model_validator(mode="after")
    def _one_source(self):
        if sum(x is not None for x in (self.smiles, self.molfile, self.polymer)) != 1:
            raise ValueError("give exactly one of smiles, molfile or polymer")
        for key in ("smiles", "molfile"):
            if getattr(self, key) is not None and not getattr(self, key).strip():
                raise ValueError(f"{key} is empty")
        if self.polymer is not None:
            clash = [k for k, on in (("kekule", bool(self.kekule)), ("orientation", self.orientation is not None),
                                     ("lewis", self.lewis not in (None, False)), ("chair", self.chair not in (None, False)),
                                     ("align_to", self.align_to is not None)) if on]
            if clash:
                raise ValueError(f"polymer can't be combined with {', '.join(clash)} (a polymer is laid out along "
                                 "its backbone, head to tail left to right)")
        return self

    @field_validator("long_bonds", mode="before")
    @classmethod
    def _long_bonds_bool(cls, v):
        return ("auto" if v else "off") if isinstance(v, bool) else v

    @field_validator("long_bonds")
    @classmethod
    def _long_bonds(cls, v):
        if not isinstance(v, str) and not 1.0 < v <= 2.0:
            raise ValueError(f"long_bonds {v}: give auto, off, or a factor of the bond length above 1 (1.25, 1.5)")
        return v

    @field_validator("bond_lengths")
    @classmethod
    def _bond_lengths(cls, v):
        for p, k in v.items():
            parts = str(p).split("-")
            if len(parts) != 2 or not all(x.strip().isdigit() for x in parts):
                raise ValueError(f"bond_lengths key {p!r} must look like '1-2' (the atom ids of a bond: map number, else 1-based index)")
            if not 0.5 <= k <= 5:
                raise ValueError(f"bond_lengths {p}: {k} is not a factor of the bond length between 0.5 and 5")
        return v

    @field_validator("flip_about", "wedge_on")
    @classmethod
    def _map_pairs(cls, v, info):
        for p in v:
            parts = str(p).split("-")
            if len(parts) != 2 or not all(x.strip().isdigit() for x in parts):
                raise ValueError(f"{info.field_name} entry {p!r} must look like '1-2' (the atom ids of a bond: map number, else 1-based index)")
        return v

    @model_validator(mode="after")
    def _layout_edits(self):
        for key, on, kinds in (("flip_about", self.flip_about, ("lewis", "chair", "polymer")),
                               ("wedge_on", self.wedge_on, ("lewis",))):
            if not on:
                continue
            clash = [k for k, set_ in (("lewis", self.lewis not in (None, False)), ("chair", self.chair not in (None, False)),
                                       ("polymer", self.polymer is not None)) if set_ and k in kinds]
            if clash:
                raise ValueError(f"{key} can't be combined with {', '.join(clash)}")
        return self

    @model_validator(mode="after")
    def _show_h(self):
        if not self.show_h:
            return self
        clash = [k for k, on in (("lewis", self.lewis not in (None, False)), ("polymer", self.polymer is not None),
                                 ("molfile", self.molfile is not None)) if on]
        if clash:
            why = {"lewis": "a Lewis structure already draws every H", "polymer": "give the H in the unit's SMILES",
                   "molfile": "draw the H atom in the molfile, with its wedge or hash"}[clash[0]]
            raise ValueError(f"show_h can't be combined with {clash[0]} ({why})")
        return self

    def map_pairs(self, key: str) -> list[tuple[int, int]]:
        """flip_about / wedge_on as (m, n) atom-map pairs."""
        return map_pairs(getattr(self, key))

    @model_validator(mode="after")
    def _lewis(self):
        if self.lewis is True:
            self.lewis = LewisOptions()
        elif self.lewis is False:
            self.lewis = None
        if self.lewis is None:
            return self
        clash = [k for k, on in (("molfile", self.molfile is not None), ("kekule", bool(self.kekule)),
                                 ("abbreviate", bool(self.abbreviate)), ("show_carbons", self.show_carbons != "none"),
                                 ("show_lone_pairs", bool(self.show_lone_pairs))) if on]
        if clash:
            implied = " (a Lewis structure already labels every atom and draws every lone pair)" \
                if {"show_carbons", "show_lone_pairs"} & set(clash) else ""
            raise ValueError(f"lewis can't be combined with {', '.join(clash)}{implied}")
        rot = self.orientation.rotate if self.orientation else None
        if rot == "auto" or (rot is not None and float(rot) % 90):
            raise ValueError(f"lewis: orientation.rotate must be a multiple of 90 (got {rot!r}); flips are allowed")
        return self

    @model_validator(mode="after")
    def _chair(self):
        if self.chair is True:
            self.chair = ChairOptions()
        elif self.chair is False:
            self.chair = None
        if self.chair is None:
            return self
        clash = [k for k, on in (("lewis", self.lewis is not None), ("molfile", self.molfile is not None),
                                 ("orientation", self.orientation is not None)) if on]
        if clash:
            hint = " (a chair has its own layout; chair: {start: <map>} picks the atom on the right tip)" \
                if "orientation" in clash else ""
            raise ValueError(f"chair can't be combined with {', '.join(clash)}{hint}")
        return self

    @field_validator("front")
    @classmethod
    def _front_pairs(cls, v):
        for p in v:
            parts = p.split("-")
            if len(parts) != 2 or not all(x.strip().isdigit() for x in parts):
                raise ValueError(f"front entry {p!r} must look like '1-2' (the atom ids of a bond: map number, else 1-based index)")
        return v

    @property
    def lewis_mode(self) -> str | None:
        return self.lewis.electrons if isinstance(self.lewis, LewisOptions) else None

    @field_validator("charge_labels")
    @classmethod
    def _charge_text(cls, v):
        for m, t in v.items():
            try:
                parse_charge_text(t)
            except ValueError as e:
                raise ValueError(f"charge_labels: {m}: {e}") from None
        return v

    @field_validator("kekule")
    @classmethod
    def _pairs(cls, v):
        for p in v or []:
            parts = p.split("=")
            if len(parts) != 2 or not all(x.strip().isdigit() for x in parts):
                raise ValueError(f"kekule entry {p!r} must look like '1=2' (atom-map numbers)")
        return v



Names = str | list[str]


def _names(v: Names | None) -> list[str]:
    return [] if v is None else [v] if isinstance(v, str) else list(v)


class Step(BaseModel):
    model_config = ConfigDict(extra="forbid", populate_by_name=True)
    from_: Names | None = Field(None, alias="from")  # default: the previous step's `to`
    new_row: bool = False  # start a new sequence on a new row (`from` required)
    to: Names
    above: Names | None = None  # conditions above the arrow, one string per line
    below: Names | None = None
    stages: list[str] | None = None  # numbered, left-justified: the first ⌈n/2⌉ above, the rest below
    arrow_type: ArrowType = "forward"  # the step's arrow: forward, equilibrium (balanced or favoring one side), retro, no_reaction(_hash)
    arrows: list[CurvedArrow] = Field(default_factory=list)  # M3 curved arrows, drawn on the reactants
    omit: list[str] = Field(default_factory=list)  # products the bookkeeping uses but the drawing leaves out
    over: list[str] | None = None  # reactants drawn above the arrow (default: a later mechanism step's added ones)
    coefficients: dict[str, int | str] = Field(default_factory=dict)  # reactant -> text drawn before it ("n"; richtext)
    label: Names | None = None  # the row's label, left of it (C19): the first step or a new_row step; a list: one line each

    @model_validator(mode="before")
    @classmethod
    def _species_keys(cls, data):
        if isinstance(data, dict):
            misplaced = [k for k in ("align", "align_to", "orientation") if k in data]
            if misplaced:
                raise ValueError(f"{'/'.join(misplaced)} {'belongs' if len(misplaced) == 1 else 'belong'} on the species (species.<name>.{misplaced[0]}), "
                                 "not on a step")
        return data

    @model_validator(mode="after")
    def _stages(self):
        if self.stages is not None:
            if self.above is not None or self.below is not None:
                raise ValueError("give either stages or above/below, not both")
            if not self.stages:
                raise ValueError("stages: give at least one")
        if isinstance(self.label, list) and not self.label:
            raise ValueError("label: give at least one line, or leave it out")
        for key in ("above", "below", "stages", "label"):
            blank = [k for k, t in enumerate(_names(getattr(self, key)), 1) if not t.strip()]
            if blank:
                raise ValueError(f"{key}: line {blank[0]} is empty; leave it out (an empty line draws nothing)")
        blank = [n for n, t in self.coefficients.items() if not str(t).strip()]
        if blank:
            raise ValueError(f"coefficients: {blank[0]}'s is empty; leave it out")
        return self

    @model_validator(mode="after")
    def _omit_over(self):
        bad = [n for n in self.omit if n not in self.products]
        if bad:
            raise ValueError(f"omit: {', '.join(bad)} not in this step's `to` {self.products}")
        if self.omit and not self.drawn_products:
            raise ValueError("omit: every product is omitted; at least one product must stay drawn")
        bad = [n for n in self.coefficients if n not in self.sources]
        if bad:
            raise ValueError(f"coefficients: {', '.join(bad)} not in this step's `from` {self.sources}")
        if self.arrow_type in STRAIGHT_ONLY and self.arrows:
            raise ValueError(f"arrow_type {self.arrow_type} can't carry curved `arrows`: a mechanism step's arrow is "
                             "forward or equilibrium (a retrosynthetic or no-reaction step has no mechanism)")
        if self.over is not None and not self.arrows:
            raise ValueError("over: reactants go over the arrow only in a mechanism step (one with curved `arrows`); "
                             "write a reagent with no arrows as text (above: ...)")
        return self

    @property
    def sources(self) -> list[str]:
        return _names(self.from_)

    @property
    def label_lines(self) -> list[str]:
        return _names(self.label)

    @property
    def products(self) -> list[str]:
        return _names(self.to)

    @property
    def drawn_products(self) -> list[str]:
        return [n for n in self.products if n not in self.omit]

    @property
    def arrow_lists(self) -> list[list[CurvedArrow]]:
        return [self.arrows]

    @property
    def all_arrows(self) -> list[CurvedArrow]:
        return self.arrows

    def lines(self) -> tuple[list[str], list[str]]:
        """(above, below) text lines; stages are numbered."""
        if self.stages:
            numbered = [f"{i}. {t}" for i, t in enumerate(self.stages, 1)]
            k = (len(numbered) + 1) // 2  # first ⌈n/2⌉ above (user decision 2026-10-28)
            return numbered[:k], numbered[k:]
        return _names(self.above), _names(self.below)


class ResonanceStep(BaseModel):
    """Resonance contributors in square brackets, joined by double-headed arrows. Curved arrows:
    list k is drawn on contributor k and gives contributor k + 1."""
    model_config = ConfigDict(extra="forbid")
    resonance: list[str] = Field(min_length=2)
    arrows: list[list[CurvedArrow]] = Field(default_factory=list)

    @model_validator(mode="before")
    @classmethod
    def _no_arrow_type(cls, data):
        if isinstance(data, dict) and "arrow_type" in data:
            raise ValueError("arrow_type belongs on a reaction step; a resonance step's arrows are always ↔")
        if isinstance(data, dict) and "label" in data:
            raise ValueError("label (a row label) goes on a reaction step that starts a row (the first step, or one "
                             "with new_row: true), not on a resonance step; start the row with a reaction step")
        return data

    @model_validator(mode="after")
    def _lists(self):
        if self.arrows and len(self.arrows) != len(self.resonance) - 1:
            raise ValueError(f"resonance arrows: {len(self.arrows)} list(s) given for {len(self.resonance)} contributors; "
                             "give one list per contributor except the last (list k turns contributor k into k + 1)")
        return self

    @property
    def sources(self) -> list[str]:
        return self.resonance[:1]

    @property
    def products(self) -> list[str]:
        return self.resonance[-1:]

    @property
    def drawn_products(self) -> list[str]:
        return self.products

    @property
    def arrow_lists(self) -> list[list[CurvedArrow]]:
        return self.arrows

    @property
    def all_arrows(self) -> list[CurvedArrow]:
        return [a for lst in self.arrows for a in lst]


AnyStep = Annotated[Union[Annotated[Step, Tag("reaction")], Annotated[ResonanceStep, Tag("resonance")]],
                    Discriminator(lambda v: "resonance" if (isinstance(v, dict) and "resonance" in v)
                                  or isinstance(v, ResonanceStep) else "reaction")]


class CycleTail(BaseModel):
    """A species entering or leaving a cycle step: drawn text, or a species drawn as a structure;
    both on one tail draw the structure, "+" and the text ({species: carbene, text: N2}: one
    arrow to diphenylcarbene + N₂)."""
    model_config = ConfigDict(extra="forbid")
    text: str | None = None
    species: str | None = None

    @model_validator(mode="before")
    @classmethod
    def _shorthand(cls, data):
        return {"text": data} if isinstance(data, str) else data

    @model_validator(mode="after")
    def _one(self):
        if self.text is None and self.species is None:
            raise ValueError("a tail gives text, species, or both (the species + the text on one tail)")
        return self


class CycleStep(BaseModel):
    """`from` / `to`: one species, or a list drawn at one place on the circle with "+" between."""
    model_config = ConfigDict(extra="forbid", populate_by_name=True)
    from_: str | list[str] = Field(alias="from")
    to: str | list[str]
    label: Names | None = None  # drawn inside the circle, by the arc; a list: one line each, centered
    in_: list[CycleTail] = Field(default_factory=list, alias="in")  # entering: a tail that joins the arc
    out: list[CycleTail] = Field(default_factory=list)  # leaving: a tail that branches off it, with a head
    arrow_type: ArrowType = "forward"

    @field_validator("arrow_type")
    @classmethod
    def _arc_kind(cls, v):
        if v in STRAIGHT_ONLY:
            raise ValueError(f"arrow_type {v} is for scheme steps; a cycle's arcs are forward or equilibrium "
                             "(no arc form of it is measured)")
        return v

    @field_validator("in_", "out", mode="before")
    @classmethod
    def _listify(cls, v):
        return [v] if isinstance(v, (str, dict)) else v

    @field_validator("from_", "to")
    @classmethod
    def _not_empty(cls, v):
        if isinstance(v, list) and not v:
            raise ValueError("a cycle step's from / to names at least one species")
        return v

    @field_validator("label")
    @classmethod
    def _label_lines(cls, v):
        if isinstance(v, list):
            if not v:
                raise ValueError("label: give at least one line, or leave it out")
            blank = [k for k, t in enumerate(v, 1) if not t.strip()]
            if blank:
                raise ValueError(f"label: line {blank[0]} is empty; leave it out (an empty line draws nothing)")
        return v

    @property
    def label_lines(self) -> list[str]:
        return _names(self.label)

    @property
    def sources(self) -> list[str]:
        return [self.from_] if isinstance(self.from_, str) else list(self.from_)

    @property
    def targets(self) -> list[str]:
        return [self.to] if isinstance(self.to, str) else list(self.to)


class BranchStep(BaseModel):
    """One straight step of an off-cycle branch: `from` / `to` (a species, or a list drawn as a
    scheme row with "+" between), conditions beside its arrow."""
    model_config = ConfigDict(extra="forbid", populate_by_name=True)
    from_: str | list[str] = Field(alias="from")
    to: str | list[str]
    above: Names | None = None
    below: Names | None = None
    arrow_type: ArrowType = "forward"

    @model_validator(mode="before")
    @classmethod
    def _no_cycle_keys(cls, data):
        if isinstance(data, dict):
            if "arrows" in data:
                raise ValueError("a branch step has no curved arrows (draw a mechanism as a scheme)")
            bad = [k for k in ("label", "in", "out") if k in data]
            if bad:
                raise ValueError(f"{'/'.join(bad)}: a branch step's text goes above / below its arrow, and its "
                                 "species are in its from / to (tails are for steps on the circle)")
        return data

    @field_validator("arrow_type")
    @classmethod
    def _straight(cls, v):
        if v == "retro":
            raise ValueError("arrow_type retro is for retrosynthesis schemes; a branch step is a reaction "
                             "(forward, equilibrium, no_reaction)")
        return v

    @field_validator("from_", "to")
    @classmethod
    def _not_empty(cls, v):
        if isinstance(v, list) and not v:
            raise ValueError("a branch step's from / to names at least one species")
        return v

    @model_validator(mode="after")
    def _lines(self):
        for key in ("above", "below"):
            blank = [k for k, t in enumerate(_names(getattr(self, key)), 1) if not t.strip()]
            if blank:
                raise ValueError(f"{key}: line {blank[0]} is empty; leave it out (an empty line draws nothing)")
        return self

    @property
    def sources(self) -> list[str]:
        return [self.from_] if isinstance(self.from_, str) else list(self.from_)

    @property
    def targets(self) -> list[str]:
        return [self.to] if isinstance(self.to, str) else list(self.to)

    @property
    def above_lines(self) -> list[str]:
        return _names(self.above)

    @property
    def below_lines(self) -> list[str]:
        return _names(self.below)


class CycleBranch(BaseModel):
    """An off-cycle branch (style-spec.md §15.5): a chain of straight steps on the line from the
    circle's centre through one species, entering the cycle (the last `to` is on the circle: a
    precatalyst activated) or leaving it (the first `from` is: a resting state, deactivation).
    `angle`: the line's direction (degrees counter-clockwise from 3 o'clock) in place of the radial."""
    model_config = ConfigDict(extra="forbid", allow_inf_nan=False)
    steps: list[BranchStep] = Field(min_length=1)
    angle: float | None = None

    @model_validator(mode="after")
    def _chain(self):
        for k, (a, b) in enumerate(zip(self.steps, self.steps[1:]), 1):
            if a.targets != b.sources:
                raise ValueError(f"branch step {k}: `to` {a.to!r} must be the `from` of step {k + 1} ({b.from_!r}); "
                                 "a branch is one chain of steps")
        return self

    @property
    def positions(self) -> list[list[str]]:
        """Every place along the chain, from the first `from` to the last `to`."""
        return [st.sources for st in self.steps] + [self.steps[-1].targets]

    def ends(self, members: list[str]) -> tuple[str, list[list[str]]]:
        """("in" | "out", the chain's places off the circle, from the circle outward), given the
        circle's species. Raises when the chain doesn't have exactly one end (one species) on it."""
        pos = self.positions
        on = [k for k, p in enumerate(pos) if any(n in members for n in p)]
        first, last = pos[0], pos[-1]
        if not on:
            raise ValueError("branch: neither end is a species on the circle; a branch enters the cycle (its last "
                             "`to` is on the circle) or leaves it (its first `from` is)")
        if on == [0, len(pos) - 1]:
            raise ValueError("branch: both ends are on the circle; a branch has one end on it (a step between two "
                             "species on the circle is a cycle step)")
        if any(k not in (0, len(pos) - 1) for k in on):
            raise ValueError(f"branch: {', '.join(n for k in on for n in pos[k] if n in members)} is on the circle "
                             "partway along the chain; only one end of a branch is on it")
        end = pos[on[0]]
        if len(end) != 1:
            raise ValueError(f"branch: its end on the circle is one species, not a list ({end})")
        if on[0] == 0:
            return "out", pos[1:]
        return "in", pos[-2::-1]

    @property
    def species(self) -> list[str]:
        return [n for p in self.positions for n in p]


class Cycle(BaseModel):
    """A catalytic cycle (references/schema/cycles.md, style-spec.md §15): species on a circle,
    `start` at 12 o'clock (or `start_at`), the steps in order round it, the last back to the first."""
    model_config = ConfigDict(extra="forbid", allow_inf_nan=False)
    start: str | None = None  # default: the first step's `from` (a species of it, when that is a list)
    start_at: Literal["top", "left", "bottom", "right"] | float = "top"  # or degrees counter-clockwise from 3 o'clock
    direction: Literal["clockwise", "counterclockwise"] = "clockwise"
    stack: Literal["auto", "row", "column"] = "auto"  # list positions: auto = column near 3/9 o'clock, else row
    center: str | None = None  # text in the middle
    steps: list[CycleStep] = Field(min_length=2)
    branches: list[CycleBranch] = Field(default_factory=list)  # off-cycle chains (style-spec.md §15.5)

    def ordered_steps(self) -> list[CycleStep]:
        """The steps from `start` on (step k leaves positions[k])."""
        k = next((i for i, st in enumerate(self.steps) if self.start in st.sources), 0)
        return self.steps[k:] + self.steps[:k]

    @property
    def positions(self) -> list[list[str]]:
        """The species at each place round the circle, from `start` in the direction of travel."""
        return [st.sources for st in self.ordered_steps()]

    @property
    def members(self) -> list[str]:
        """Every species on the circle, position by position."""
        return [n for pos in self.positions for n in pos]

    @property
    def start_deg(self) -> float:
        """Where the start species sits: degrees counter-clockwise from 3 o'clock."""
        return {"top": 90.0, "left": 180.0, "bottom": 270.0, "right": 0.0}.get(self.start_at, self.start_at)

    @property
    def tail_species(self) -> list[str]:
        return [t.species for st in self.steps for t in st.in_ + st.out if t.species]

    @property
    def branch_species(self) -> list[str]:
        """The species of the branches off the circle, branch by branch from the circle outward."""
        out = []
        for b in self.branches:
            try:
                out += [n for p in b.ends(self.members)[1] for n in p]
            except ValueError:
                out += [n for n in b.species if n not in self.members]
        return out

    @model_validator(mode="after")
    def _closed(self):
        for k, st in enumerate(self.steps):
            nxt = self.steps[(k + 1) % len(self.steps)]
            if st.targets != nxt.sources:
                last = k == len(self.steps) - 1
                raise ValueError(f"cycle step {k + 1}: `to` {st.to!r} must be the `from` of "
                                 f"{'the first step (the cycle closes)' if last else f'step {k + 2}'} ({nxt.from_!r})")
        names = [n for st in self.steps for n in st.sources]
        dup = sorted({n for n in names if names.count(n) > 1})
        if dup:
            raise ValueError(f"cycle: {', '.join(dup)} appear{'s' if len(dup) == 1 else ''} twice round the circle; "
                             "each species is drawn once (a second copy needs its own name)")
        if self.start is not None and self.start not in names:
            raise ValueError(f"cycle: start {self.start!r} is not one of the cycle's species ({', '.join(names)})")
        return self


class NamedCycle(Cycle):
    """One of several interacting cycles (`cycles:`): a cycle with a name, for `links`."""
    name: str

    @field_validator("name")
    @classmethod
    def _id(cls, v):
        if not re.fullmatch(r"[A-Za-z][A-Za-z0-9_]*", v):
            raise ValueError(f"cycle name {v!r}: letters, digits and _, starting with a letter (it is part of SVG ids)")
        return v


class CycleLink(BaseModel):
    """A link between two of `cycles:` (references/schema/cycles.md, "Interacting cycles"):
    `mesh: [a, b]`, each a species on a circle standing for the step that leaves it. The two steps
    are one event (transmetalation, SET); their arcs touch (cycles turning opposite ways run
    alongside like gears, the same way antiparallel). A species made in one cycle and used in
    another is drawn twice instead, as a tail of each (two names, one SMILES)."""
    model_config = ConfigDict(extra="forbid")
    mesh: list[str] = Field(min_length=2, max_length=2)

    @model_validator(mode="after")
    def _two(self):
        if self.mesh[0] == self.mesh[1]:
            raise ValueError(f"mesh: {self.mesh[0]!r} twice; a mesh names a step of each of two cycles")
        return self


class Layout(BaseModel):
    model_config = ConfigDict(extra="forbid", allow_inf_nan=False)
    width: float | None = Field(None, gt=0)  # pt; rows wrap to stay within it (default: preset scheme.wrap_width)
    # pt between the ink boxes of species drawn side by side (a spec without steps or cycle); default: the pitch a
    # '+' would give, 2 x scheme.plus_gap + the '+' width (placed.m1_placed; inbox 2026-12-07)
    species_gap: float | None = Field(None, ge=0)


@dataclass(frozen=True)
class ArrowSet:
    """One set of curved arrows applied together: a reaction step's arrows on its reactants, or
    one resonance list on contributor k (giving contributor k + 1). `offset` is the index of
    arrows[0] in the step's flattened list (overrides.arrows index, group names)."""
    step: int
    sources: tuple[str, ...]
    products: tuple[str, ...]
    arrows: tuple[CurvedArrow, ...]
    offset: int = 0
    contributor: int | None = None  # resonance: k (0-based)


def kept_products(src: list[str], prev: list[str]) -> int:
    """How many of the previous step's (drawn) products `src` starts with."""
    k = 0
    while k < min(len(src), len(prev)) and src[k] == prev[k]:
        k += 1
    return k


SCHEMA_VERSION = 1  # the spec schema this version reads: a spec's optional top-level `schema:` (missing: 1)

# Deprecated spec keys (references/schema/index.md, Compatibility): old dotted path -> new dotted
# path with the same parent, `*` for every entry of a mapping or list ("species.*.old_key" ->
# "species.*.new_key"). A spec with an old key still validates, rewritten to the new key, and
# validate.py prints `deprecated: <old> → use <new>`. Keys are removed only in schema 2. Empty:
# nothing has been renamed in schema 1.
DEPRECATED_KEYS: dict[str, str] = {}


def _check_schema(data: dict) -> None:
    """The top-level `schema:` (removed from `data`): a whole number ≥ 1, at most SCHEMA_VERSION."""
    if "schema" not in data:
        return
    v = data.pop("schema")
    if not isinstance(v, int) or isinstance(v, bool) or v < 1:
        raise ValueError(f"schema: {v!r} must be a whole number ≥ 1 (the spec schema version; "
                         f"this chem-svg-cdxml reads schema {SCHEMA_VERSION}, and a missing `schema:` means 1)")
    if v > SCHEMA_VERSION:
        raise ValueError(f"this spec needs schema {v}; this chem-svg-cdxml supports schema {SCHEMA_VERSION}: "
                         "upgrade chem-svg-cdxml to draw it")


def _renames(node, old: list[str], new_key: str, where: str, hits: list[tuple[str, str]]) -> None:
    """Rename `old` (the remaining path segments) to `new_key` under `node`, in place; each rename's
    (old path, new path) goes to `hits`. Both keys present is an error."""
    head, rest = old[0], old[1:]
    if head == "*":  # never the last segment (upgrade_keys)
        items = node.items() if isinstance(node, dict) else enumerate(node, 1) if isinstance(node, list) else []
        for k, child in items:
            _renames(child, rest, new_key, f"{where}.{k}".lstrip("."), hits)
        return
    if not isinstance(node, dict) or head not in node:
        return
    path = f"{where}.{head}".lstrip(".")
    if rest:
        _renames(node[head], rest, new_key, path, hits)
        return
    new_path = f"{where}.{new_key}".lstrip(".")
    if new_key in node:
        raise ValueError(f"{path} is deprecated and {new_path} is also given; keep only {new_path}")
    node[new_key] = node.pop(head)
    hits.append((path, new_path))


def upgrade_keys(data) -> list[tuple[str, str]]:
    """Rewrite DEPRECATED_KEYS in the raw spec `data`, in place: (old path, new path) per key renamed."""
    hits: list[tuple[str, str]] = []
    if not isinstance(data, dict):
        return hits
    for old, new in DEPRECATED_KEYS.items():
        o, n = old.split("."), new.split(".")
        if o[:-1] != n[:-1] or "*" in (o[-1], n[-1]):
            raise AssertionError(f"DEPRECATED_KEYS: {old} -> {new} must keep the parent path and end in a key")
        _renames(data, o, n[-1], "", hits)
    return hits


class Spec(BaseModel):
    model_config = ConfigDict(extra="forbid")
    preset: str = "acs1996"
    species: dict[str, Species] = Field(min_length=1)
    steps: list[AnyStep] | None = None
    cycle: Cycle | None = None  # a catalytic cycle, in place of steps
    cycles: list[NamedCycle] | None = Field(None, min_length=2)  # interacting cycles, in place of steps / cycle
    links: list[CycleLink] = Field(default_factory=list)  # between `cycles`
    arrange: Literal["row", "column"] = "row"  # `cycles`: the first meshed pair side by side or stacked
    layout: Layout = Field(default_factory=Layout)
    numbers: dict[str, int | str] | None = None
    # text under a species, after its number (C18): richtext markup, a list for several lines
    captions: dict[str, Names] | None = None
    align: Literal["auto"] | bool = "auto"
    arrow_head: Literal["standard", "large"] | None = None  # reaction, equilibrium and ↔ heads; default: the preset's
    labels: dict[int, str] = Field(default_factory=dict)  # atom-map number -> drawn symbol (X) or registry text label (L, dppf); chemistry keeps the SMILES element
    # the spec's own abbreviations, added to the registry (abbrev.py): key -> {smiles, text, reversed, nickname, kind}
    abbreviations: dict[str, AbbrevDef] = Field(default_factory=dict)
    charges: ChargeOptions = Field(default_factory=ChargeOptions)
    overrides: Overrides = Field(default_factory=Overrides)
    # coloured atoms and bonds in every species that has them (atom maps are scheme-wide); a
    # species' own highlight wins for its atoms (style-spec.md §18)
    highlight: list[Highlight] = Field(default_factory=list)

    @field_validator("highlight", mode="before")
    @classmethod
    def _highlight_list(cls, v):
        return _highlights(v)

    @model_validator(mode="after")
    def _highlight_once(self):
        highlight_colors(self.highlight, "")
        return self

    @model_validator(mode="after")
    def _species_gap_m1(self):
        if self.layout.species_gap is not None and (self.steps is not None or self.all_cycles):
            raise ValueError("layout.species_gap spaces species drawn side by side: not with steps or cycle")
        return self

    @model_validator(mode="before")
    @classmethod
    def _files(cls, data, info: ValidationInfo):
        """The `schema:` version and deprecated keys (DEPRECATED_KEYS, rewritten to the new ones); a
        `preset:` path and `abbreviations:` files, resolved against the spec's folder (load_spec's
        context `base_dir`; the working directory without one). `abbreviations:` is a dict, a path, or a
        list of paths and dicts, merged in order (references/extending.md)."""
        if not isinstance(data, dict):
            return data
        base = Path((info.context or {}).get("base_dir", "."))
        data = dict(data)
        _check_schema(data)
        if DEPRECATED_KEYS:
            data = copy.deepcopy(data)
            upgrade_keys(data)
        p = data.get("preset")
        if isinstance(p, str) and is_path(p):
            data["preset"] = str((base / Path(p).expanduser()).resolve())
        ab = data.get("abbreviations")
        if isinstance(ab, (str, list)):
            merged: dict = {}
            for item in [ab] if isinstance(ab, str) else ab:
                if isinstance(item, str):
                    f = (base / Path(item).expanduser()).resolve()
                    if not f.exists():
                        raise ValueError(f"abbreviations file {item!r} not found (looked for {f})")
                    item = yaml.safe_load(f.read_text()) or {}
                    if not isinstance(item, dict):
                        raise ValueError(f"abbreviations file {f}: expected a mapping key -> {{smiles, text, ...}}")
                if not isinstance(item, dict):
                    raise ValueError("abbreviations: each list item is a file path or a mapping")
                merged.update(item)
            data["abbreviations"] = merged
        return data

    @field_validator("preset")
    @classmethod
    def _known(cls, v):
        if is_path(v):
            if not Path(v).exists():
                raise ValueError(f"preset file {v!r} not found")
            return v
        if v not in available():
            raise ValueError(f"unknown preset {v!r}; available: {', '.join(available())} (or a path to a .yaml preset)")
        return v

    @property
    def registry(self) -> abbrev.Registry:
        """The abbreviation registry with this spec's `abbreviations:` entries."""
        return abbrev.default().with_entries({k: d.model_dump(exclude_none=True) for k, d in self.abbreviations.items()})

    @model_validator(mode="after")
    def _labels_and_abbrevs(self):
        try:
            reg = self.registry
        except ValueError as e:
            raise ValueError(f"abbreviations: {e}") from None
        for m, t in self.labels.items():
            e = reg.get(t)
            if not LABEL_TEXT.match(t) and (e is None or e.kind != "text"):
                raise ValueError(f"labels: {m}: {t!r} must be a plain symbol (a capital letter, an optional "
                                 "lower-case one and primes: X, R, Nu, R') or a text abbreviation (L, Ln, dppf, "
                                 "XPhos; or one defined under `abbreviations:` with no smiles)")
        for name, sp in self.species.items():
            unknown = [a for a in sp.abbreviate or [] if a not in reg]
            if unknown:
                raise ValueError(f"species {name}: unknown abbreviation {', '.join(unknown)}; define it under "
                                 f"`abbreviations:` (known: {', '.join(reg.keys())})")
        for key in self.abbreviations:
            try:
                abbrev.markup(key, "left", reg)
            except ValueError as e:
                raise ValueError(f"abbreviations: {e}") from None
        return self

    @model_validator(mode="after")
    def _formulas(self, info: ValidationInfo):
        """A `formula:` on a species with generic atoms (`*`, an R group, a `labels:` atom) can't be
        checked: refuse it. A species that doesn't parse is skipped (validation reports it)."""
        base = Path((info.context or {}).get("base_dir", "."))
        for name, sp in self.species.items():
            if sp.formula is None or "~" in name:
                continue
            try:
                mols = formula_mols(sp, base, name)
            except (ValueError, FileNotFoundError, RuntimeError):
                continue
            if sp.polymer is not None and (sp.polymer.crosslink is not None or any(u.repeats for u in sp.polymer.units)):
                raise ValueError(f"species {name}: formula can't be checked on a polymer with repeats or a crosslink "
                                 "(its repeat unit holds other repeats or chains); leave formula out")
            generic = sum(formulas.count(m, set(self.labels))[2] for m in mols) - (sum(polymer_stars(m) for m in mols) if sp.polymer else 0)
            if generic:
                raise ValueError(f"species {name}: formula can't be checked: the structure has {generic} generic "
                                 "atom(s) (*, an R group, or an atom drawn as a labels: text), which a formula "
                                 "doesn't count; leave formula out")
        return self

    @model_validator(mode="after")
    def _scheme(self):
        names = set(self.species)
        for key, n in [("numbers", k) for k in self.numbers or {}] + [("captions", k) for k in self.captions or {}] + [
                ("align_to", sp.align_to) for sp in self.species.values() if sp.align_to]:
            if n not in names:
                raise ValueError(f"{key}: unknown species {n!r}")
        blank = [n for n, t in (self.numbers or {}).items() if not str(t).strip()]
        if blank:
            raise ValueError(f"numbers: {blank[0]}'s number is empty; leave {blank[0]} out of numbers")
        for n, v in (self.captions or {}).items():
            if isinstance(v, list) and not v:
                raise ValueError(f"captions: {n}: give at least one line, or leave {n} out of captions")
            blank = [k for k, t in enumerate(_names(v), 1) if not t.strip()]
            if blank:
                raise ValueError(f"captions: {n}: line {blank[0]} is empty; leave it out (an empty line draws nothing)")
        lewis = [n for n, sp in self.species.items() if sp.lewis_mode]
        ts_names = [n for n, sp in self.species.items() if sp.transition_state is not None]
        if self.all_cycles and ts_names:
            raise ValueError(f"transition_state species can't be in a catalytic cycle (its species are intermediates): "
                             f"{', '.join(ts_names)}; draw the transition state in a scheme step")
        if self.cycles is not None:
            return self._check_cycles(names, lewis)
        if self.links or "arrange" in self.model_fields_set:
            raise ValueError("links and arrange are for interacting cycles (`cycles:`)")
        if self.cycle is not None:
            return self._check_cycle(names, lewis)
        if self.steps and lewis:
            raise ValueError(f"lewis species are drawn only as single species (a spec without steps), not in schemes: {', '.join(lewis)}")
        if not self.steps:
            if self.overrides.arrows:
                raise ValueError("overrides.arrows need steps with arrows")
            return self
        prev: list[str] = []  # the previous step's drawn products, as written
        prev_ids: list[str] = []  # ... and as occurrence ids
        seen: dict[str, int] = {}

        def occurrence(n: str, aligned: bool) -> str:
            """A species' id at this place in the scheme: its name the first time, then a clone
            `name~k` (declared in `species:` to set its own align/orientation, else copied)."""
            seen[n] = seen.get(n, 0) + 1
            if seen[n] == 1:
                return n
            cid = f"{n}~{seen[n]}"
            if cid not in self.species:
                clone = self.species[n].model_copy(deep=True)
                if aligned and clone.align:
                    clone.orientation = None  # it takes the orientation of its own predecessor
                self.species[cid] = clone
            return cid

        for i, st in enumerate(self.steps, 1):
            if isinstance(st, ResonanceStep):
                for n in st.resonance:
                    if n not in names:
                        raise ValueError(f"step {i}: unknown species {n!r}")
                for n in st.resonance:
                    why = features.resonance_refusal(self.species[n], n)
                    if why:
                        raise ValueError(f"step {i}: {why}")
                if prev and prev[0] != st.resonance[0]:
                    raise ValueError(f"step {i}: the first contributor {st.resonance[0]!r} must be the previous step's "
                                     f"first product (it has {prev}); the bracket opens with it and the other "
                                     "products follow the bracket")
                written = st.products
                st.resonance = (prev_ids[:1] if prev else [occurrence(st.resonance[0], False)]) + \
                    [occurrence(n, True) for n in st.resonance[1:]]
                prev, prev_ids = written, st.products
                continue
            if st.label is not None and i > 1 and not st.new_row:
                raise ValueError(f"step {i}: label (a row label) goes on the step that starts a row: the first step, "
                                 "or one with new_row: true (a row the scheme wraps onto has no label)")
            if st.arrows:
                looped = [n for n in st.sources + st.products if n in self.species and self.species[n].loop is not None]
                if looped:
                    raise ValueError(f"step {i}: {', '.join(looped)} has a loop; a mechanism step's species can't (the "
                                     "loop stands for steps the curved arrows would draw; leave loop out)")
            if st.new_row and not st.sources:
                raise ValueError(f"step {i}: a step with new_row needs `from` (it starts a new sequence)")
            src = st.sources or prev
            if not src:
                raise ValueError(f"step {i}: the first step needs `from`")
            for n in src + st.products:
                if n not in names:
                    raise ValueError(f"step {i}: unknown species {n!r}")
            if st.arrows:
                tsn = [n for n in src + st.products + list(st.omit) if n in self.species
                       and self.species[n].transition_state is not None]
                if tsn:
                    raise ValueError(f"step {i}: transition_state species {tsn[0]!r} can't be in a step with curved "
                                     "arrows (electrons can't be counted through its partial bonds); draw the "
                                     "transition state between plain steps: reactants -> [TS] -> products")
                hap = [n for n in src + st.products + list(st.omit) if n in self.species and self.species[n].haptic]
                if hap:
                    raise ValueError(f"step {i}: haptic species {hap[0]!r} can't be in a step with curved arrows "
                                     "(electrons can't be counted through its η bonds); draw it in a plain step")
                arom = [n for n in src + st.products + list(st.omit) if n in self.species
                        and self.species[n].aromatic_circles]
                if arom:
                    raise ValueError(f"step {i}: species {arom[0]!r} with aromatic_circles can't be in a step with curved "
                                     "arrows (the arrows move its rings' double bonds, which a circle hides); leave "
                                     "aromatic_circles out")
                poly = [n for n in src + st.products if self.species[n].polymer is not None]
                if poly:
                    raise ValueError(f"step {i}: polymer species {poly[0]!r} can't be in a step with curved arrows (its "
                                     "atoms are inside repeat-unit brackets); draw the chain as a SMILES species with "
                                     "chain_ends ([*:1]... with chain_ends: [1]), as in examples/m7/m7_propagation_x1.0.yaml")
            kept = 0 if st.new_row or not prev else kept_products(src, prev)
            if prev and not st.new_row and not kept:
                raise ValueError(f"step {i}: `from` {src} must start with the previous step's first product "
                                 f"{prev[0]!r} (then any more of {prev} in order; products it doesn't take should be "
                                 "omitted, omit: [...]): the steps form one linear chain; start another with new_row: true")
            if not st.products:
                raise ValueError(f"step {i}: `to` is empty")
            for key, tags in (("numbers", self.numbers), ("captions", self.captions)):
                tagged = [n for n in st.omit if n in (tags or {})]
                if tagged:
                    what = "a compound number" if key == "numbers" else "a caption"
                    raise ValueError(f"step {i}: omit: {', '.join(tagged)} has {what}, but an omitted "
                                     f"product is not drawn; drop it from `{key}:` or keep it drawn")
            if st.over is not None:
                bad = [n for n in st.over if n not in src[kept:]]
                if bad:
                    raise ValueError(f"step {i}: over: {', '.join(bad)} must be reactants this step adds "
                                     f"({src[kept:] or 'none'}), not products of the previous step it keeps")
                if not kept and set(src) <= set(st.over):
                    raise ValueError(f"step {i}: over: every reactant is over the arrow; at least one must stay inline")
            written = st.products
            ids = prev_ids[:kept] + [occurrence(n, False) for n in src[kept:]]
            if st.over is not None:
                st.over = [ids[src.index(n)] for n in st.over]
            st.from_ = ids
            # omitted products take no occurrence (they're never drawn): a later step that adds one
            # draws it there for the first time
            st.to = [n if n in st.omit else occurrence(n, True) for n in written]
            prev, prev_ids = [n for n in written if n not in st.omit], st.drawn_products
        order = self.order()
        omitted = {n for st in self.steps if isinstance(st, Step) for n in st.omit}
        unused = sorted(names - set(order) - omitted)
        if unused:
            raise ValueError(f"species not used in any step: {', '.join(unused)}")
        for o in self.overrides.arrows:
            if not 1 <= o.step <= len(self.steps) or not 0 <= o.index < len(self.steps[o.step - 1].all_arrows):
                raise ValueError(f"overrides.arrows: step {o.step} has no arrow with index {o.index} "
                                 "(steps are 1-based, arrow indices 0-based; a resonance step counts its lists in order)")
        return self

    @property
    def all_cycles(self) -> list[Cycle]:
        """The spec's cycles: `cycle`, or each of `cycles` (empty for a scheme or species)."""
        return [self.cycle] if self.cycle is not None else list(self.cycles or [])

    def cycle_of(self, name: str) -> Cycle | None:
        """The cycle that has species `name` on its circle."""
        return next((c for c in self.all_cycles if name in c.members), None)

    def _check_cycles(self, names: set[str], lewis: list[str]):
        if self.steps or self.cycle is not None:
            raise ValueError("give one of steps (a scheme), cycle or cycles")
        cyc = self.cycles
        seen: set[str] = set()
        for c in cyc:
            if c.name in seen:
                raise ValueError(f"cycles: two cycles are named {c.name!r}")
            seen.add(c.name)
            if "start_at" in c.model_fields_set:
                raise ValueError(f"cycles: {c.name}: start_at is set by the meshes (each meshed arc faces its "
                                 "partner); leave it out and use `arrange: row | column`")
        members = [n for c in cyc for n in c.members]
        dup = sorted({n for n in members if members.count(n) > 1})
        if dup:
            raise ValueError(f"cycles: {', '.join(dup)} on two circles; each species is drawn once "
                             "(one made in a cycle and used in another: give it a second name, a tail of each)")
        for c in cyc:
            self._check_cycle(names - set(members) | set(c.members), lewis, c, f"cycle {c.name}", unused=False)
        tails = [n for c in cyc for n in c.tail_species]
        for ln in self.links:
            where = []
            for n in ln.mesh:
                c = self.cycle_of(n)
                if c is None:
                    raise ValueError(f"links: {n!r} is not a species on a cycle (a link names the species "
                                     "whose step it joins)")
                where.append(c)
            if where[0] is where[1]:
                raise ValueError(f"links: {ln.mesh[0]!r} and {ln.mesh[1]!r} are on the same cycle "
                                 f"({where[0].name}); a mesh joins two cycles")
        dup = sorted({n for n in tails if tails.count(n) > 1})
        if dup:
            raise ValueError(f"cycles: tail species {', '.join(dup)} used twice; each is drawn once "
                             "(give the second its own name)")
        meshes = self.links
        steps = [n for ln in meshes for n in ln.mesh]
        for n in steps:
            if steps.count(n) > 1:
                raise ValueError(f"links: the step from {n!r} is in two meshes; a step meshes once")
        # the meshes must join every cycle in a tree (each later cycle placed by one partner)
        parent = {c.name: c.name for c in cyc}

        def root(x: str) -> str:
            while parent[x] != x:
                x = parent[x]
            return x
        for ln in meshes:
            a, b = (root(self.cycle_of(n).name) for n in ln.mesh)
            if a == b:
                raise ValueError(f"links: mesh {ln.mesh} closes a ring of meshes; the meshes join the cycles "
                                 "in a chain or tree (a pair of cycles meshes once)")
            parent[a] = b
        apart = sorted({root(c.name) for c in cyc})
        if len(apart) > 1:
            groups = [sorted(c.name for c in cyc if root(c.name) == r) for r in apart]
            raise ValueError(f"cycles: the meshes leave {' and '.join('/'.join(g) for g in groups)} apart; "
                             "every cycle meshes with another")
        meshed = {n for ln in meshes for n in ln.mesh}
        for c in cyc:
            for b, br in enumerate(c.branches, 1):
                end = br.positions[0 if br.ends(c.members)[0] == "out" else -1][0]
                if end in meshed and br.angle is None:
                    raise ValueError(f"cycle {c.name} branch {b}: {end!r} is meshed; the line from its circle's "
                                     "centre through it points at the partner cycle: give the branch an `angle`")
        branch = [n for c in cyc for n in c.branch_species]
        dup = sorted({n for n in branch if branch.count(n) > 1})
        if dup:
            raise ValueError(f"cycles: branch species {', '.join(dup)} used twice; each is drawn once")
        unused = sorted(names - set(members) - set(tails) - set(branch))
        if unused:
            raise ValueError(f"species not used in the cycles: {', '.join(unused)}")
        return self

    def _check_cycle(self, names: set[str], lewis: list[str], c: Cycle | None = None, what: str = "cycle",
                     unused: bool = True):
        c = c or self.cycle
        if self.steps:
            raise ValueError("give either steps (a scheme) or cycle, not both")
        if lewis:
            raise ValueError(f"lewis species are drawn only as single species (a spec without steps), not in schemes: {', '.join(lewis)}")
        if self.overrides.arrows:
            raise ValueError("overrides.arrows need steps with arrows; a cycle has no curved arrows")
        for k, st in enumerate(c.steps, 1):
            for n in st.sources + st.targets:
                if n not in names:
                    raise ValueError(f"{what} step {k}: unknown species {n!r}")
            for t in st.in_ + st.out:
                if t.species is not None and t.species not in names:
                    raise ValueError(f"{what} step {k}: tail species {t.species!r} is not in species")
                if t.species in c.members:
                    raise ValueError(f"{what} step {k}: {t.species!r} is on the circle; a tail's species is drawn "
                                     "outside it (give it its own name, or write it as text)")
        tails = c.tail_species
        dup = sorted({n for n in tails if tails.count(n) > 1})
        if dup:
            raise ValueError(f"{what}: tail species {', '.join(dup)} used twice; each is drawn once")
        circles = {n for cy in self.all_cycles for n in cy.members}
        for b, br in enumerate(c.branches, 1):
            try:
                _, chain = br.ends(c.members)
            except ValueError as e:
                raise ValueError(f"{what} {e}".replace("branch:", f"branch {b}:", 1)) from None
            for n in br.species:
                if n not in names and n not in circles:
                    raise ValueError(f"{what} branch {b}: unknown species {n!r}")
            for n in (n for p in chain for n in p):
                if n in circles:
                    raise ValueError(f"{what} branch {b}: {n!r} is on a circle; a branch's other species are drawn "
                                     "off it (give it its own name)")
                if n in tails:
                    raise ValueError(f"{what} branch {b}: {n!r} is a tail species; each species is drawn once "
                                     "(give it its own name)")
        dup = sorted({n for n in c.branch_species if c.branch_species.count(n) > 1})
        if dup:
            raise ValueError(f"{what}: branch species {', '.join(dup)} used twice; each is drawn once")
        left = sorted(names - set(c.members) - set(tails) - set(c.branch_species))
        if unused and left:
            raise ValueError(f"species not used in the cycle: {', '.join(left)}")
        return self

    def arrow_override(self, step: int, index: int) -> ArrowOverride:
        for o in self.overrides.arrows:
            if (o.step, o.index) == (step, index):
                return o
        return ArrowOverride(step=step, index=index)

    def order(self) -> list[str]:
        """Species in drawing order, left to right and row by row (a cycle: round the circle from
        its start, then the tails' species)."""
        if self.all_cycles:
            return [n for c in self.all_cycles for n in c.members + c.tail_species + c.branch_species]
        if not self.steps:
            return list(self.species)
        out: list[str] = []
        prev: list[str] = []
        for st in self.steps:
            if isinstance(st, ResonanceStep):
                out += st.resonance[1:] if prev else st.resonance
            elif st.new_row or not prev:
                out += st.sources + st.drawn_products
            else:
                out += st.sources[kept_products(st.sources, prev):] + st.drawn_products
            prev = st.drawn_products
        return out

    def kept(self, i: int) -> int:
        """Step i (1-based): how many of the previous step's products its reactants keep (0 for
        the first step and new rows)."""
        st = self.steps[i - 1]
        if i == 1 or isinstance(st, ResonanceStep) or st.new_row:
            return 0
        return kept_products(st.sources, self.steps[i - 2].drawn_products)

    def caption_lines(self, name: str) -> list[str]:
        """Species `name`'s caption, one string per line ([] without one)."""
        return _names((self.captions or {}).get(name))

    def over_names(self, i: int) -> list[str]:
        """Step i (1-based): the reactants drawn above its arrow: its `over`, else the reactants
        a later mechanism step adds."""
        st = self.steps[i - 1]
        if isinstance(st, ResonanceStep):
            return []
        if st.over is not None:
            return list(st.over)
        return st.sources[self.kept(i):] if st.arrows and i > 1 and not st.new_row else []

    def arrow_sets(self) -> list[ArrowSet]:
        """Every set of curved arrows, in step order (ArrowSet)."""
        out = []
        for i, st in enumerate(self.steps or [], 1):
            if isinstance(st, ResonanceStep):
                off = 0
                for k, lst in enumerate(st.arrows):
                    if lst:
                        out.append(ArrowSet(i, (st.resonance[k],), (st.resonance[k + 1],), tuple(lst), off, k))
                    off += len(lst)
            elif st.arrows:
                out.append(ArrowSet(i, tuple(st.sources), tuple(st.products), tuple(st.arrows)))
        return out


def load_spec(path: Path | str) -> Spec:
    """The spec at `path`; a `preset:` path and `abbreviations:` files are relative to its folder."""
    path = Path(path)
    return Spec.model_validate(yaml.safe_load(path.read_text()), context={"base_dir": path.parent})


def resolve_molfile(ref: str, base_dir: Path) -> Path:
    for root in (base_dir, REPO_ROOT):
        p = (root / ref).expanduser()
        if p.exists():
            return p
    raise FileNotFoundError(f"molfile {ref!r} not found relative to {base_dir} or {REPO_ROOT}")


def parse_species(sp: Species, base_dir: Path, name: str = ""):
    """(mol, from a molfile). Atoms in the species' triplet: carry chem.TRIPLET_PROP."""
    try:
        mol, from_file = features.source(sp), False  # a polymer, a transition state
        if mol is None and sp.smiles is not None:
            mol = chem.parse_smiles(sp.smiles, sp.kekule, hypervalent=sp.lewis not in (None, False))
        elif mol is None:
            mol, from_file = chem.parse_molfile(resolve_molfile(sp.molfile, base_dir).read_text(), sp.kekule), True
        mol = chem.show_hs(mol, sp.show_h)
        features.mark(mol, sp)
        mark_triplets(mol, sp.triplet)
        mark_chain_ends(mol, sp.chain_ends)
    except ValueError as e:
        raise ValueError(f"species {name}: {e}" if name else str(e)) from None
    return mol, from_file


def polymer_stars(mol: Chem.Mol) -> int:
    """A repeat unit's connection points (its unmapped `*`: head, tail and any graft's free end), which a polymer's
    formula doesn't count as generic atoms."""
    return sum(1 for a in mol.GetAtoms() if a.GetAtomicNum() == 0 and not a.GetAtomMapNum())


def formula_mols(sp: Species, base_dir: Path, name: str = "") -> list[Chem.Mol]:
    """What a species' formula counts (formula.py): the parsed species, or a polymer's repeat units
    (each with its two unmapped `*`, which the caller discounts)."""
    if sp.polymer is not None:
        units = sp.polymer.units + (sp.polymer.crosslink.polymer.units if sp.polymer.crosslink else [])
        try:
            return [chem.parse_smiles(u.smiles) for u in units]
        except ValueError as e:
            raise ValueError(f"species {name}: {e}") from None
    return [parse_species(sp, base_dir, name)[0]]


def atom_id(a) -> str:
    """The show_carbons / triplet id: the atom-map number if set, else the 1-based index."""
    return str(a.GetAtomMapNum() or a.GetIdx() + 1)


def mark_triplets(mol: Chem.Mol, ids: list[int | str]) -> None:
    """Set chem.TRIPLET_PROP on the atoms `ids` names; each must have exactly two unpaired electrons."""
    want = {str(x) for x in ids}
    if not want:
        return
    # an atom-map number wins over an unmapped atom's index that happens to equal it
    # (c1ccc(cc1)[C:10]c1ccccc1: the ring atom at index 10 is not atom 10)
    by_id = {atom_id(a): a for a in sorted(mol.GetAtoms(), key=lambda a: a.GetAtomMapNum() > 0)}
    for x in sorted(want, key=lambda t: (len(t), t)):
        a = by_id.get(x)
        if a is None:
            raise ValueError(f"triplet: no atom with id {x} (the atom-map number, else the 1-based atom index)")
        if a.GetNumRadicalElectrons() != 2:
            raise ValueError(f"triplet: atom {x} ({a.GetSymbol()}) has {a.GetNumRadicalElectrons()} unpaired "
                             "electrons; triplet is for carbenes/nitrenes written [C] / [CH2] / [N]")
        a.SetIntProp(chem.TRIPLET_PROP, 1)


def mark_chain_ends(mol: Chem.Mol, maps: list[int]) -> None:
    """Set chem.POLY_END "wavy" on the [*:k] atoms `maps` names (each a '*' with one bond)."""
    by_map = {a.GetAtomMapNum(): a for a in mol.GetAtoms() if a.GetAtomMapNum()}
    for k in maps:
        a = by_map.get(k)
        if a is None:
            raise ValueError(f"chain_ends: no atom has map number {k}")
        if a.GetAtomicNum() != 0 or a.GetDegree() != 1:
            raise ValueError(f"chain_ends: atom {k} must be a '*' with one bond ([*:{k}]), not {a.GetSymbol()} "
                             f"with {a.GetDegree()}")
        a.SetProp(chem.POLY_END, "wavy")


def parsed_species(spec: Spec, base_dir: Path) -> dict[str, Chem.Mol]:
    """Each species as parsed (Kekulé, explicit H atoms kept, abbreviations not collapsed):
    the full chemistry, for electron bookkeeping."""
    return {n: parse_species(sp, base_dir, n)[0] for n, sp in spec.species.items()}
