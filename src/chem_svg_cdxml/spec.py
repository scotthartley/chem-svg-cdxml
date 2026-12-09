"""Scheme spec: YAML validated with pydantic (references/scheme-schema.md).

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
      arrows: [{step: 1, index: 0, bow: left, curvature: 0.6, tail_side: top}]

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
import math
import re
from dataclasses import dataclass, replace
from pathlib import Path
from typing import Annotated, Literal, Union

import yaml
from pydantic import (BaseModel, ConfigDict, Discriminator, Field, Tag, ValidationInfo, field_validator,
                      model_validator)
from rdkit import Chem

from . import abbrev, chem, colors, polymer, richtext
from . import formula as formulas
from . import ts as ts_mod
from .draw_mol import Drawer, is_labeled, parse_charge_text, salt_blocked
from .geometry import point_box_dist, segment_box_dist
from .preset import available, is_path, load_preset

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
    bow: Literal["left", "right"] | None = None  # side of the tail -> head direction the curve bulges to
    curvature: float | None = Field(None, gt=0, le=3)  # control offset / chord
    tail_side: Literal["top", "right", "bottom", "left"] | None = None  # which lone pair (lp tails)
    shape: Literal["arc", "tangent"] | None = None  # force an arc, or a curve set by its end directions (a C or an S)

    @model_validator(mode="after")
    def _shape_vs_curvature(self):
        if self.shape == "tangent" and self.curvature is not None:
            raise ValueError("overrides.arrows: curvature applies to arcs, not shape: tangent")
        return self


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
    # atoms; oxidation_state: all to the more electronegative atom (references/scheme-schema.md)
    electrons: Literal["shared", "formal_charge", "oxidation_state"] = "shared"
    # dots: shared pairs as dots; lines: bond lines between the labels (shared only)
    bonds: Literal["dots", "lines"] = "dots"
    # vsepr: each center in its VSEPR shape on a 30° grid; lattice: every bond on a square lattice
    geometry: Literal["vsepr", "lattice"] = "vsepr"
    # atom-map number -> shape, overriding the default (chem.lewis_shape_fits says which fit)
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

    @model_validator(mode="after")
    def _consistent(self):
        if self.ring is not None and len(set(self.ring)) != 6:
            raise ValueError(f"chair: ring must list six atom-map numbers (got {self.ring})")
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


class PolymerUnit(BaseModel):
    """A repeat unit: SMILES with two `*`, the first the head (drawn on the left), the second the tail.
    `label`: a block's subscript (block copolymers only). `bracket: false`: a block copolymer's
    segment drawn without brackets, between two blocks (explicit atoms joining them)."""
    model_config = ConfigDict(extra="forbid")
    smiles: str
    label: int | str | None = None
    bracket: bool = True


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
        return self

    def labels(self) -> list[str]:
        """The subscript of each bracket pair, left to right (bracket: false units have none)."""
        if self.kind != "block":
            return [str(self.label) if self.label is not None else "n"]
        blocks = [u for u in self.units if u.bracket]
        default = BLOCK_LABELS[len(BLOCK_LABELS) - len(blocks):]
        return [str(u.label) if u.label is not None else default[k] for k, u in enumerate(blocks)]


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
        return [tuple(int(x) for x in str(p).split("-")) for p in self.bonds]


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
        return [tuple(int(x) for x in str(p).split("-")) for p in getattr(self, key)]


class Species(BaseModel):
    model_config = ConfigDict(extra="forbid")
    smiles: str | None = None
    molfile: str | None = None
    polymer: Polymer | None = None  # in place of smiles / molfile: repeat units in brackets (style-spec.md §17)
    chain_ends: list[int] = Field(default_factory=list)  # atom maps of [*:k] atoms drawn as wavy chain ends
    bond_lengths: dict[str, float] = Field(default_factory=dict)  # "m-n" (atom maps) -> x bond_length (acyclic bonds)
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
    chicken_foot: bool = True  # false: keep CoordGen's layout round tBu / SiMe3 / SO3H-type centers (chem._chicken_feet)
    show_lone_pairs: list[int] = Field(default_factory=list)  # atom-map numbers whose lone pairs are drawn (M3)
    lewis: bool | LewisOptions | None = None  # Lewis structure (M1 only): true = {electrons: shared}
    circled_charges: bool | None = None  # None: the spec's charges.circled
    charge_labels: dict[int, str] = Field(default_factory=dict)  # atom-map number -> drawn charge text (+3, 2−); display only
    chair: bool | ChairOptions | None = None  # draw the six-membered ring as a chair (true = ChairOptions())
    front: list[str] = Field(default_factory=list)  # "m-n" bonds (atom maps) drawn whole where bonds cross (§14.2)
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
        return [tuple(int(x) for x in str(p).split("-")) for p in getattr(self, key)]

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
        for key in ("above", "below", "stages"):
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
    label: str | None = None  # drawn inside the circle, by the arc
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

    @property
    def sources(self) -> list[str]:
        return [self.from_] if isinstance(self.from_, str) else list(self.from_)

    @property
    def targets(self) -> list[str]:
        return [self.to] if isinstance(self.to, str) else list(self.to)


class Cycle(BaseModel):
    """A catalytic cycle (references/scheme-schema.md, style-spec.md §15): species on a circle,
    `start` at 12 o'clock (or `start_at`), the steps in order round it, the last back to the first."""
    model_config = ConfigDict(extra="forbid", allow_inf_nan=False)
    start: str | None = None  # default: the first step's `from` (a species of it, when that is a list)
    start_at: Literal["top", "left", "bottom", "right"] | float = "top"  # or degrees counter-clockwise from 3 o'clock
    direction: Literal["clockwise", "counterclockwise"] = "clockwise"
    stack: Literal["auto", "row", "column"] = "auto"  # list positions: auto = column near 3/9 o'clock, else row
    center: str | None = None  # text in the middle
    steps: list[CycleStep] = Field(min_length=2)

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


class Layout(BaseModel):
    model_config = ConfigDict(extra="forbid", allow_inf_nan=False)
    width: float | None = Field(None, gt=0)  # pt; rows wrap to stay within it (default: preset scheme.wrap_width)
    # pt between the ink boxes of species drawn side by side (a spec without steps or cycle); default: the pitch a
    # '+' would give, 2 x scheme.plus_gap + the '+' width (layout.m1_placed; inbox 2026-12-07)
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

# Deprecated spec keys (references/scheme-schema.md, Compatibility): old dotted path -> new dotted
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
    layout: Layout = Field(default_factory=Layout)
    numbers: dict[str, int | str] | None = None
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
        if self.layout.species_gap is not None and (self.steps is not None or self.cycle is not None):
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
            generic = sum(formulas.count(m, set(self.labels))[2] for m in mols) - (2 * len(mols) if sp.polymer else 0)
            if generic:
                raise ValueError(f"species {name}: formula can't be checked: the structure has {generic} generic "
                                 "atom(s) (*, an R group, or an atom drawn as a labels: text), which a formula "
                                 "doesn't count; leave formula out")
        return self

    @model_validator(mode="after")
    def _scheme(self):
        names = set(self.species)
        for key, n in [("numbers", k) for k in self.numbers or {}] + [
                ("align_to", sp.align_to) for sp in self.species.values() if sp.align_to]:
            if n not in names:
                raise ValueError(f"{key}: unknown species {n!r}")
        blank = [n for n, t in (self.numbers or {}).items() if not str(t).strip()]
        if blank:
            raise ValueError(f"numbers: {blank[0]}'s number is empty; leave {blank[0]} out of numbers")
        lewis = [n for n, sp in self.species.items() if sp.lewis_mode]
        ts_names = [n for n, sp in self.species.items() if sp.transition_state is not None]
        if self.cycle is not None and ts_names:
            raise ValueError(f"transition_state species can't be in a catalytic cycle (its species are intermediates): "
                             f"{', '.join(ts_names)}; draw the transition state in a scheme step")
        if self.cycle is not None:
            return self._check_cycle(names, lewis)
        if self.steps and lewis:
            raise ValueError(f"lewis species are drawn only as single species (a spec without steps), not in schemes: {', '.join(lewis)}")
        if not self.steps:
            if self.numbers:
                raise ValueError("numbers need steps (a scheme)")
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
                    sp = self.species[n]
                    if sp.transition_state is not None:
                        raise ValueError(f"step {i}: transition_state species {n!r} can't be a resonance contributor "
                                         "(its partial bonds carry no electron bookkeeping)")
                    if sp.bracket is not None:
                        raise ValueError(f"step {i}: bracket species {n!r} can't be a resonance contributor: the "
                                         "contributors already sit in the resonance brackets (leave bracket out)")
                    if sp.chair is not None:
                        raise ValueError(f"step {i}: chair species {n!r} can't be a resonance contributor: contributors "
                                         "are aligned to each other, and a chair aligns to nothing (draw the "
                                         "contributors without chair)")
                    if sp.polymer is not None:
                        raise ValueError(f"step {i}: polymer species {n!r} can't be a resonance contributor: contributors "
                                         "are aligned to each other, and a polymer aligns to nothing (this may come "
                                         "in a later version; draw a SMILES species with chain_ends instead)")
                if prev and prev[0] != st.resonance[0]:
                    raise ValueError(f"step {i}: the first contributor {st.resonance[0]!r} must be the previous step's "
                                     f"first product (it has {prev}); the bracket opens with it and the other "
                                     "products follow the bracket")
                written = st.products
                st.resonance = (prev_ids[:1] if prev else [occurrence(st.resonance[0], False)]) + \
                    [occurrence(n, True) for n in st.resonance[1:]]
                prev, prev_ids = written, st.products
                continue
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
            numbered = [n for n in st.omit if n in (self.numbers or {})]
            if numbered:
                raise ValueError(f"step {i}: omit: {', '.join(numbered)} has a compound number, but an omitted "
                                 "product is not drawn; drop it from `numbers:` or keep it drawn")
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

    def _check_cycle(self, names: set[str], lewis: list[str]):
        c = self.cycle
        if self.steps:
            raise ValueError("give either steps (a scheme) or cycle, not both")
        if lewis:
            raise ValueError(f"lewis species are drawn only as single species (a spec without steps), not in schemes: {', '.join(lewis)}")
        if self.overrides.arrows:
            raise ValueError("overrides.arrows need steps with arrows; a cycle has no curved arrows")
        for k, st in enumerate(c.steps, 1):
            for n in st.sources + st.targets:
                if n not in names:
                    raise ValueError(f"cycle step {k}: unknown species {n!r}")
            for t in st.in_ + st.out:
                if t.species is not None and t.species not in names:
                    raise ValueError(f"cycle step {k}: tail species {t.species!r} is not in species")
                if t.species in c.members:
                    raise ValueError(f"cycle step {k}: {t.species!r} is on the circle; a tail's species is drawn "
                                     "outside it (give it its own name, or write it as text)")
        tails = c.tail_species
        dup = sorted({n for n in tails if tails.count(n) > 1})
        if dup:
            raise ValueError(f"cycle: tail species {', '.join(dup)} used twice; each is drawn once")
        unused = sorted(names - set(c.members) - set(tails))
        if unused:
            raise ValueError(f"species not used in the cycle: {', '.join(unused)}")
        return self

    def arrow_override(self, step: int, index: int) -> ArrowOverride:
        for o in self.overrides.arrows:
            if (o.step, o.index) == (step, index):
                return o
        return ArrowOverride(step=step, index=index)

    def order(self) -> list[str]:
        """Species in drawing order, left to right and row by row (a cycle: round the circle from
        its start, then the tails' species)."""
        if self.cycle is not None:
            return self.cycle.members + self.cycle.tail_species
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


def _parsed(sp: Species, base_dir: Path, name: str = ""):
    """(mol, from a molfile). Atoms in the species' triplet: carry chem.TRIPLET_PROP."""
    try:
        if sp.polymer is not None:
            mol, from_file = polymer.assemble(sp.polymer), False
        elif sp.transition_state is not None:
            t = sp.transition_state
            mol, from_file = ts_mod.parse(sp.smiles, t.pairs("partial"), t.pairs("hbond"), sp.kekule), False
        elif sp.smiles is not None:
            mol, from_file = chem.parse_smiles(sp.smiles, sp.kekule, hypervalent=sp.lewis not in (None, False)), False
        else:
            mol, from_file = chem.parse_molfile(resolve_molfile(sp.molfile, base_dir).read_text(), sp.kekule), True
        mol = chem.show_hs(mol, sp.show_h)
        mark_triplets(mol, sp.triplet)
        mark_chain_ends(mol, sp.chain_ends)
    except ValueError as e:
        raise ValueError(f"species {name}: {e}" if name else str(e)) from None
    return mol, from_file


def formula_mols(sp: Species, base_dir: Path, name: str = "") -> list[Chem.Mol]:
    """What a species' formula counts (formula.py): the parsed species, or a polymer's repeat units
    (each with its two unmapped `*`, which the caller discounts)."""
    if sp.polymer is not None:
        try:
            return [chem.parse_smiles(u.smiles) for u in sp.polymer.units]
        except ValueError as e:
            raise ValueError(f"species {name}: {e}") from None
    return [_parsed(sp, base_dir, name)[0]]


def _atom_id(a) -> str:
    """The show_carbons / triplet id: the atom-map number if set, else the 1-based index."""
    return str(a.GetAtomMapNum() or a.GetIdx() + 1)


def mark_triplets(mol: Chem.Mol, ids: list[int | str]) -> None:
    """Set chem.TRIPLET_PROP on the atoms `ids` names; each must have exactly two unpaired electrons."""
    want = {str(x) for x in ids}
    if not want:
        return
    # an atom-map number wins over an unmapped atom's index that happens to equal it
    # (c1ccc(cc1)[C:10]c1ccccc1: the ring atom at index 10 is not atom 10)
    by_id = {_atom_id(a): a for a in sorted(mol.GetAtoms(), key=lambda a: a.GetAtomMapNum() > 0)}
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
    return {n: _parsed(sp, base_dir, n)[0] for n, sp in spec.species.items()}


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
        bare = [_atom_id(a) for a in mol.GetAtoms()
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
ION_RADII = (1.0, 1.25, 1.5, 1.75, 2.0)  # counterion distances tried, in bond lengths (hand-placed, unmeasured)
ION_STEP = 15  # degrees between the directions tried
ION_BOX = (-0.35, -0.65, 1.25, 0.4)  # the X⁻ label and its sign (upper right) around its atom point, in bond lengths (x0, y0, x1, y1; y down)
ION_CLEAR = 0.15  # its least distance from a bond or another label's box, in bond lengths
LABEL_HALF = 0.4  # a label's half-size around its atom for the clearance, in bond lengths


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
    trial = replace(mol, atoms=atoms, bonds=bonds)
    boxes = [(b.x - LABEL_HALF * bl, b.y - LABEL_HALF * bl, b.x + LABEL_HALF * bl, b.y + LABEL_HALF * bl)
             for b in atoms if is_labeled(trial, b.idx)]
    segs = [(atoms[b.a].p, atoms[b.b].p) for b in bonds]

    def free(x: float, y: float) -> bool:
        box = (x + ION_BOX[0] * bl, y + ION_BOX[1] * bl, x + ION_BOX[2] * bl, y + ION_BOX[3] * bl)
        return (all(segment_box_dist(p, q, box) >= ION_CLEAR * bl for p, q in segs)
                and all(_box_gap(box, o) >= ION_CLEAR * bl for o in boxes))
    ids = [int(b.id) for b in mol.atoms if b.id.isdigit()]
    h = replace(h, id=str(max(ids, default=0) + 1))
    atoms[-1] = h
    for r in ION_RADII:
        spots = sorted(range(0, 360, ION_STEP), key=lambda d: abs((math.radians(d) - want + math.pi) % (2 * math.pi)
                                                                   - math.pi))
        for d in spots:
            x, y = a.x + r * bl * math.cos(math.radians(d)), a.y + r * bl * math.sin(math.radians(d))
            if free(x, y):
                ion = chem.Atom(idx=len(atoms), id=str(int(h.id) + 1), element=m[1], x=x, y=y, charge=-1,
                                lone_pairs=4)
                return replace(mol, atoms=atoms + [ion], bonds=bonds)
    return None


def _box_gap(a: tuple, b: tuple) -> float:
    dx = max(a[0] - b[2], b[0] - a[2], 0.0)
    dy = max(a[1] - b[3], b[1] - a[3], 0.0)
    return (dx * dx + dy * dy) ** 0.5


def with_spin(spec: Spec, name: str, mol: chem.Molecule) -> chem.Molecule:
    """The species' triplet: atoms drawn with two unpaired electrons in place of the singlet's
    pair (chem.nonbonding). The ids are checked against the parsed species (mark_triplets)."""
    ids = {str(x) for x in spec.species[name].triplet}
    if not ids or not any(a.singlet and a.id in ids for a in mol.atoms):
        return mol
    return replace(mol, atoms=[replace(a, singlet=False, lone_pairs=a.lone_pairs - 1, radicals=2)
                               if a.singlet and a.id in ids else a for a in mol.atoms])


def relabel(spec: Spec, mol: chem.Molecule) -> chem.Molecule:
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
                    and Chem.GetPeriodicTable().GetAtomicNumber(mol.atoms[a].element) not in chem._D_BLOCK):
                atom_ink[h] = atom_ink[a]
    bond_ink = {drawn[p]: colors.ink(c) for p, c in bonds.items() if p in drawn}
    return replace(mol, atoms=[replace(a, color=atom_ink[a.idx]) if a.idx in atom_ink else a for a in mol.atoms],
                   bonds=[replace(b, color=bond_ink[b.idx]) if b.idx in bond_ink else b for b in mol.bonds])


def _for_display(spec: Spec, name: str, mol: chem.Molecule, lewis: bool = False) -> chem.Molecule:
    """A built species decorated for drawing: show_carbons, labels, charges, triplet, front bonds,
    highlight, bracket (a Lewis structure: labels, charges, triplet, highlight and bracket only)."""
    if lewis:
        return with_bracket(spec, name, with_highlight(spec, name, with_spin(spec, name, with_charges(
            spec, name, relabel(spec, mol)))))
    sp = spec.species[name]
    return with_bracket(spec, name, with_highlight(spec, name, with_ts(spec, name, with_salt(spec, name, with_geometry(spec, name, with_front(
        name, sp, with_spin(spec, name, with_charges(spec, name, relabel(spec, chem.show_carbons(mol, sp.show_carbons))))))))))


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
    preset = load_preset(spec.preset)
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
        if sp.polymer is not None or sp.transition_state is not None or (
                sp.chain_ends and sp.smiles is not None and sp.chair is None):
            mol, _ = _parsed(sp, base_dir, name)  # chain ends marked on the parsed atoms
            try:
                mol = chem.prepare(mol, name, bl, sp.abbreviate, False, "auto" if o.rotate is None else o.rotate,
                                   o.flip_h, o.flip_v, registry=spec.registry, chicken_foot=sp.chicken_foot,
                                   flips=sp.map_pairs("flip_about"), wedge_on=sp.map_pairs("wedge_on"),
                                   stubs=stub_counter(spec, name, preset, bl)).molecule()
            except ValueError as e:
                raise ValueError(f"species {name}: {e}") from None
        elif sp.smiles is not None:
            rot = "auto" if o.rotate is None else o.rotate
            try:
                mol = chem.from_smiles(sp.smiles, name, bl, sp.kekule, rot, o.flip_h, o.flip_v, sp.abbreviate,
                                       chair=chair_spec(sp, preset), registry=spec.registry,
                                       chicken_foot=sp.chicken_foot, flips=sp.map_pairs("flip_about"),
                                       wedge_on=sp.map_pairs("wedge_on"), show_h=sp.show_h,
                                       stubs=stub_counter(spec, name, preset, bl))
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


def reference_for(spec: Spec, name: str) -> str | None:
    """The species `name` takes its orientation from: align_to, else the step source it shares
    the most atoms with (chem.prepare picks among the sources), else none (its own layout)."""
    sp = spec.species[name]
    if sp.align_to:
        return sp.align_to
    if spec.cycle is not None:  # each species round the circle after the start: the one(s) before it
        pos = spec.cycle.positions
        k = next((i for i, p in enumerate(pos) if name in p), 0)
        return "|".join(pos[k - 1]) if spec.align is not False and sp.align and k > 0 else None
    if spec.align is False or not sp.align or not spec.steps:
        return None
    for st in spec.steps:
        if isinstance(st, ResonanceStep):
            if name in st.resonance[1:]:
                return st.resonance[st.resonance.index(name) - 1]
        elif name in st.drawn_products:
            if sp.transition_state is not None:  # a transition state aligns to nothing (ts.py)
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
        mol, from_file = _parsed(sp, base_dir, name)
        ref = reference_for(spec, name) if not from_file or sp.align_to else None  # molfiles keep their layout
        cands = [built[r] for r in (ref.split("|") if ref else []) if r in built]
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
                                wedge_on=sp.map_pairs("wedge_on"), stubs=stub_counter(spec, name, preset, bl))
        try:
            built[name] = build(o.flip_h)
            if (not cands and sp.orientation is None and not from_file and sp.chair is None
                    and sp.transition_state is None and _faces_away(spec, name, built[name], base_dir)):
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
            m, _ = _parsed(spec.species[n], base_dir, n)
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


def chair_spec(sp: Species, preset) -> chem.ChairSpec | None:
    c = sp.chair
    if c is None:
        return None
    return chem.ChairSpec(preset.chair, c.ring, True if c.flip else None, c.axial, c.equatorial, c.start)


def with_front(name: str, sp: Species, mol: chem.Molecule) -> chem.Molecule:
    """The species' `front` bonds (pairs of atom ids: the map number, else the 1-based index, so a
    hand-drawn molfile's bond can be named; inbox 2026-12-05) as Molecule.front bond indices, and
    for a SMILES species its bridged ring atoms (chem.bridged_atoms: validate's molfile hint)."""
    if sp.smiles is not None and sp.polymer is None:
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
