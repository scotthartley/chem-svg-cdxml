"""Typed access to presets/*.yaml (design.md §3, docs/style-spec.md).

Values are used as written; nothing is derived from `scale` here. The `exempt`,
`nonlinear`, `assumed_exempt`, `approx` and `placement` lists document how each value
relates to the x1.0 preset (tests/test_presets.py checks them); the renderer does not read them.
`placement` keys are round defaults (0.5 pt grid) for hand-placed positions. `derived` is empty in
the measured ACS presets; a preset built from a style probe (scripts/new_preset.py) lists there the
values carried over from acs1996 instead of measured (style-spec.md §16). A preset file older than
this release (missing sections or keys) gets them the same way when it loads (derive.fill_missing,
Preset.filled), with a warning. A generated preset records the style probe version it was built from
(`probe_version`); one built before a later probe version measured some of its derived values warns too
(derive.probe_stale).
"""

from __future__ import annotations

import sys
from functools import lru_cache
from pathlib import Path
from typing import Literal

import yaml
from pydantic import BaseModel, ConfigDict

PRESET_DIR = Path(__file__).resolve().parents[2] / "presets"


class _Section(BaseModel):
    model_config = ConfigDict(extra="forbid", frozen=True)


class Lengths(_Section):
    bond_length: float
    line_width: float
    bond_spacing: float
    ring_inner_inset: float
    bold_width: float
    wedge_wide_end: float
    hash_line_width: float
    hash_spacing: float
    margin_width: float
    label_outline_offset_x: float
    label_outline_offset_y: float
    label_h_line_pitch: float  # an NH's H above or below N: baseline to baseline (nh_x*, §2)
    label_tail_above_pitch: float  # a two-bond label's tail above its element (ring NTs, abbrev_2_x*, §3.5); below: label_h_line_pitch


class Ratios(_Section):
    bond_spacing_fraction: float
    ring_inner_inset_tan: float
    wedge_end_per_bold: float
    label_clearance_per_margin: float
    label_band_per_size: float
    label_baseline_per_size: float
    subscript_scale: float
    subscript_drop_per_size: float
    superscript_scale: float
    superscript_raise_per_size: float
    arrow_back_control_per_half_width: float
    equilibrium_long_per_short: float
    crossing_clearance_per_margin: float  # rear-bond cut beyond the front bond's half-extent (style-spec.md §14.2)
    hash_mark_run_per_height: float  # a no-reaction hash bar's run along the axis / its height (style-spec.md §3.8)
    hash_mark_spacing_per_size: float  # the hash's bars apart along the axis / mark_size (§3.8)


class Angles(_Section):
    chain_angle: float


class Text(_Section):
    label_size: float
    caption_size: float
    number_weight: str
    line_pitch_extra: float
    line_pitch_sub_upper: float
    line_pitch_sub_lower: float


class Charge(_Section):
    bar_length: float
    bar_thickness: float
    unlabeled_distance: float
    labeled_offset_x: float
    labeled_offset_y: float
    above_label: float
    circle_radius: float  # circled signs (unmeasured)
    digit_scale: float  # 2+, +3: digit size / label_size (unmeasured)
    digit_gap: float  # digit ink to the sign bars (unmeasured)


class Head(_Section):
    head_length: float
    head_half_width: float
    head_inset: float
    shaft_end_from_tip: float


class Heads(_Section):
    standard: Head  # ChemDraw's default (HeadSize 1000)
    large: Head  # HeadSize 1500 (arrows_large_x1.0)


class Arrow(_Section):
    shaft_width: float
    head_outline: float
    default_head: Literal["standard", "large"]
    heads: Heads


class Equilibrium(_Section):
    shaft_spacing: float
    stagger: float
    back_control_shift: float


class RetroHead(_Section):
    shaft_spacing: float  # shaft center to center
    arm_reach: float  # each chevron arm (45°): its end this far behind the tip and off the axis


class RetroHeads(_Section):
    standard: RetroHead  # ChemDraw's HeadSize 600 (its retrosynthetic tool's own)
    large: RetroHead  # HeadSize 1200


class Retro(_Section):
    """Retrosynthetic arrow (style-spec.md §3.8; arrows_retro_x1.0): two shafts of arrow.shaft_width
    and a stroked chevron."""
    chevron_width: float
    heads: RetroHeads


class NoReactionMark(_Section):
    mark_size: float  # the cross's center lines span this along and across the axis; the hash's bars are this tall


class NoReactionMarks(_Section):
    standard: NoReactionMark  # with arrow.heads.standard (HeadSize 1000)
    large: NoReactionMark  # HeadSize 1500


class NoReaction(_Section):
    """No-reaction arrow (style-spec.md §3.8; arrows_retro_x1.0): a reaction arrow with a cross or
    hash of filled bars on the middle of tail -> tip."""
    cross_width: float
    hash_width: float
    marks: NoReactionMarks


class CurvedArrow(_Section):
    stroke_width: float
    head_length: float
    head_half_width: float
    head_inset: float
    fishhook_barb: float
    fishhook_offset: float
    tail_gap: float
    bond_tail_gap: float
    head_gap: float
    curvature: float
    loop_curvature: float


class LonePair(_Section):
    dot_radius: float
    dot_spacing: float
    gap: float


class Radical(_Section):
    distance: float


class Lewis(_Section):
    bond_length: float


class Bracket(_Section):
    stroke_width: float
    lip_length: float
    gap_x: float
    gap_above: float
    gap_below: float


class Polymer(_Section):
    """Polymer brackets, slashed bonds, wavy chain ends and coefficients (style-spec.md §17; polymer_x1.0).
    Pt unless noted; the brackets' stroke is bracket.stroke_width, the slash's and the wave's lengths.line_width."""
    lip_per_height: float  # a bracket's lip = this x its bar's height (ChemDraw's LipSize 60)
    min_gap_x: float  # content ink -> bracket at an unstretched crossing bond's midpoint; below it the bond is stretched
    gap_x: float  # content ink -> bracket beside a stretched crossing bond
    gap_above: float
    gap_below: float
    crossing_stretch: float  # x bond_length: a stretched crossing bond and a random copolymer's slashed bond
    block_gap: float  # ']' to '[' on a block junction bond
    label_size: float  # the subscript (n, m, 10, n-1)
    label_dx: float  # ']' -> subscript origin
    label_drop: float  # ']' bottom -> subscript baseline
    ratio_drop: float  # brackets' bottom -> ratio caption baseline (random copolymers)
    slash_length: float
    slash_angle: float  # degrees, clockwise from the slashed bond
    coefficient_gap: float  # a step reactant's coefficient ink -> its species ink
    wave_length: float  # wavy chain end: the squiggle across the bond end
    wave_half_period: float
    wave_amplitude: float
    round_radius_per_chord: float  # a round bracket (parentheses): an arc of this x its chord's radius (ChemDraw's)
    round_reach: float  # a round bracket past the enclosed ink and crossing points at each end


class Ts(_Section):
    """Transition states (style-spec.md §19; ts_x1.0). δ labels take charge.digit_scale, the ‡ the polymer
    subscript's size and offsets, the brackets bracket.gap_* and polymer.lip_per_height."""
    dash_length: float  # a dashed line is the odd number of equal dashes and gaps whose length is nearest this
    partial_length: float  # x bond_length: an acyclic partial single or hydrogen bond
    hbond_width: float  # the hydrogen bond's dotted stroke
    hbond_dash: float  # ... its stroke-dasharray (dash = gap)


class Haptic(_Section):
    """Haptic complexes and aromatic circles (style-spec.md §21; haptic_x1.0, aromatic_x1.0). Dimensionless:
    the same in every preset."""
    circle_per_inradius: float  # an aromatic circle's radius / its ring's inradius
    foreshortening: float  # a perspective ring's depth (page y) / its flat size
    ellipse_a_5: float  # a perspective five-membered ring's ellipse: semi-axes / the flat ring's inradius
    ellipse_b_5: float
    ellipse_a_6: float  # ... six-membered
    ellipse_b_6: float
    ring_distance: float  # η⁵ / η⁶: ring center -> metal / bond length
    eta2_distance: float  # η²: the C=C's axis -> metal / bond length
    arc_radius: float  # η³: the arc's radius / bond length
    arc_sweep: float  # ... its sweep, degrees
    arc_apex: float  # ... its apex beyond the central atom / bond length; the metal a bond length beyond the apex
    gap_per_margin: float  # an η² / η³ line's start beyond the C=C's line or the arc / margin_width


class LongBonds(_Section):
    """Longer bonds in crowded structures (stretch.py; style-spec.md §25). Dimensionless: the same in every preset."""
    step: float  # a stretched bond is 1 + k x step bond lengths, k = 1, 2, ...
    max: float  # the longest stretch, x the bond's length
    below: float  # crowded: a bond's visible line between its two labels under this x its length
    label_gap: float = 0.07  # crowded: two labels on one atom's neighbours closer than this x the bond length


class BicyclicTemplate(_Section):
    """One bridged bicyclic drawing (style-spec.md §23): vertices per bond length from bridgehead A,
    y down, in the order A, B, then each bridge's atoms from A to B, longest bridge first."""
    vertices: list[tuple[float, float]]
    front: list[tuple[int, int]]  # vertex pairs: the bond drawn in front where two cross
    wedges: list[tuple[int, int]]  # vertex pairs: wedges, narrow at the first


class Bicyclic(_Section):
    """Bridged bicyclic templates (style-spec.md §23; bicyclic_x1.0). Dimensionless: the same in every preset."""
    geminal_deg: float  # two substituents on one cage atom: the angle between their bonds
    b221: BicyclicTemplate  # norbornane
    b222: BicyclicTemplate  # bicyclo[2.2.2]octane
    b321: BicyclicTemplate  # bicyclo[3.2.1]octane
    b331: BicyclicTemplate  # bicyclo[3.3.1]nonane
    b221_flat: BicyclicTemplate  # the flat views: the two longest bridges a hexagon
    b222_flat: BicyclicTemplate

    def template(self, bridges: tuple[int, int, int], view: str) -> BicyclicTemplate | None:
        """The template for a cage with these bridge lengths (longest first), or None."""
        return getattr(self, "b" + "".join(map(str, bridges)) + ("_flat" if view == "flat" else ""), None)


class Salt(_Section):
    """A species' salt after the structure (spec salt: HCl; style-spec.md §3.7). Unmeasured: no ChemDraw reference."""
    gap: float  # structure ink -> the "·" ink


class Resonance(_Section):
    arrow_length: float
    arrow_gap: float


class Scheme(_Section):
    arrow_min_length: float
    conditions_pad: float
    multistep_indent: float
    conditions_above_baseline: float
    conditions_below_baseline: float
    center_above_axis: float
    arrow_gap: float
    plus_gap: float
    meeting_plus_gap: float  # a '+' that fishhooks meet at (layout._meeting_pairs)
    number_gap: float
    row_gap: float
    wrap_width: float


class Cycle(_Section):
    """Catalytic-cycle placement (style-spec.md §15.2): unmeasured defaults, pt unless noted."""
    clear: float
    tail_room: float
    tail_join_clear: float  # min distance along the arc between two joins on one step
    tail_join_in: float  # fraction of the arc
    tail_join_out: float
    tail_radius: float
    tail_turn: float  # degrees
    tail_text_gap: float
    label_gap: float
    label_clear: float
    label_pair_clear: float
    mesh_gap: float  # between two meshed circles (`cycles:` links), at their facing arcs


class Loop(_Section):
    """The propagation loop beside a species (style-spec.md §15.6): unmeasured defaults, pt unless noted."""
    radius: float  # its circle's
    sweep: float  # degrees the arc turns (the rest is its opening, facing the species)
    gap: float  # the species' ink hull -> the circle's ink
    text_gap: float  # the circle's ink -> its text's ink box


class Chair(_Section):
    """ChemDraw's chair template (style-spec.md §14.1). The flipped chair is its exact mirror: its
    vertex k mirrors vertex (4 - k) mod 6 of `vertices` (0-based). ChemDraw's own flipped template
    is not quite a mirror and is not used."""
    vertices: list[tuple[float, float]]  # pt from vertex 1, y down
    axial_up: list[bool]
    equatorial_deg: list[float]  # counterclockwise from +x, y up
    heteroatom_vertex: int  # 1-based, flipped template (β-D-glucopyranose's ring O)


class Cdxml(_Section):
    charge_box_dx: float  # charge <graphic> BoundingBox second point, center x minus this (style-spec.md §13)
    circled_box_dx: float  # the same for CirclePlus / CircleMinus (charges_lewis_x*; ChemDraw sizes the ring from it)
    electron_box_dx: float  # radical <graphic> (Electron) BoundingBox second point, dot x minus this (§13.2)
    lone_pair_box_reach: float  # fragment BoundingBox beyond a lone-pair dot center (§13.2)
    electron_box_reach: float  # fragment BoundingBox beyond a radical dot center (§13.2)
    arrow_heads: dict[str, tuple[int, int, int]]  # head variant -> HeadSize, ArrowheadCenterSize, ArrowheadWidth (§13.1)
    retro_heads: dict[str, tuple[int, int, int, int]]  # head variant -> HeadSize, ArrowheadCenterSize, ArrowheadWidth, ArrowShaftSpacing (§3.8)
    mark_box_pad: float  # retro / no-reaction <arrow> BoundingBox beyond the tail, a no-reaction tip and the drawn reach across (§3.8)
    retro_box_tip: float  # retro <arrow> BoundingBox beyond Head3D (§3.8)
    arrow_box_pad: float  # <arrow> BoundingBox: extra on the sides ChemDraw pads (style-spec.md §13.1)
    resonance_box_pad: float  # ↔ <arrow> BoundingBox: extra on both sides (§13.3)
    bracket_lip_size: int  # bracket <graphic> LipSize (§13.3)
    h_above_rise: float  # how far an H-above label's <t> p.y is above the usual first-line y (nh_x*, §2)
    tail_above_rise: float  # the same for a composed label's tail above its element (ring NTs, abbrev_2_x*, §3.5)


class Preset(_Section):
    name: str
    scale: float
    font_family: str
    exempt: list[str]
    nonlinear: list[str]
    assumed_exempt: list[str]
    approx: list[str]
    placement: list[str]
    derived: list[str] = []  # generated presets: values derived from acs1996, not measured
    probe_version: int | None = None  # generated presets: the style probe version built from (derive.PROBE_VERSIONS)
    filled: list[str] = []  # set by load_preset: values the file lacked, derived from acs1996 (an older preset)
    lengths: Lengths
    ratios: Ratios
    angles: Angles
    text: Text
    charge: Charge
    arrow: Arrow
    equilibrium: Equilibrium
    retro: Retro
    no_reaction: NoReaction
    curved_arrow: CurvedArrow
    lone_pair: LonePair
    radical: Radical
    lewis: Lewis
    bracket: Bracket
    resonance: Resonance
    polymer: Polymer
    ts: Ts
    haptic: Haptic
    long_bonds: LongBonds
    bicyclic: Bicyclic
    salt: Salt
    scheme: Scheme
    cycle: Cycle
    loop: Loop
    chair: Chair
    cdxml: Cdxml

    def head(self, variant: str | None = None) -> Head:
        """Reaction, equilibrium and ↔ arrowhead: `variant` ("standard" | "large"), or the
        preset's arrow.default_head."""
        v = variant or self.arrow.default_head
        if v not in Heads.model_fields:
            raise ValueError(f"unknown arrow head {v!r}; use one of: {', '.join(Heads.model_fields)}")
        return getattr(self.arrow.heads, v)

    def retro_head(self, variant: str | None = None) -> RetroHead:
        """The retrosynthetic arrow's shafts and chevron for a head variant (as head())."""
        self.head(variant)
        return getattr(self.retro.heads, variant or self.arrow.default_head)

    def no_reaction_mark(self, variant: str | None = None) -> NoReactionMark:
        """The no-reaction mark's size for a head variant (as head())."""
        self.head(variant)
        return getattr(self.no_reaction.marks, variant or self.arrow.default_head)


def available() -> list[str]:
    return sorted(p.stem for p in PRESET_DIR.glob("*.yaml"))


def is_path(name: str) -> bool:
    """A preset given as a file (a user's own style, references/extending.md), not a presets/ name."""
    return str(name).endswith((".yaml", ".yml"))


def resolve(name: str) -> tuple[Path, Path]:
    """(the preset's YAML, the folder of its CDXML header and nicknames). A name is presets/<name>.yaml
    with presets/cdxml/; a path's header and nicknames are <its folder>/cdxml/<stem>.xml and
    <stem>.nicknames.xml. The files need not exist (callers say which one is missing)."""
    if is_path(name):
        path = Path(name).expanduser()
        return path, path.parent / "cdxml"
    return PRESET_DIR / f"{name}.yaml", PRESET_DIR / "cdxml"


@lru_cache(maxsize=None)
def load_preset(name: str = "acs1996") -> Preset:
    """Load presets/<name>.yaml, or a path to a preset file."""
    path, _ = resolve(name)
    if not path.exists():
        if is_path(name):
            raise FileNotFoundError(f"preset file {str(name)!r} not found")
        raise FileNotFoundError(f"Unknown preset {name!r}; available: {', '.join(available())}")
    from .derive import fill_missing  # derive -> draw_mol -> preset

    raw, filled = fill_missing(yaml.safe_load(path.read_text()))
    preset = Preset.model_validate({**raw, "filled": filled} if filled else raw)
    msg = stale_warning(preset, str(name))
    if msg:
        print(msg, file=sys.stderr)
    return preset


def stale_warning(preset: Preset, name: str) -> str | None:
    """The warning for a preset that predates this release's sections (load_preset filled them), or that was
    built from an older style probe than this release's, or None. validate.py prints it as its `warning:`
    line; load_preset prints it on stderr, once per process."""
    from . import derive

    current = derive.PROBE_VERSIONS[-1].version

    parts = []
    if preset.filled:
        sections = {}
        for key in preset.filled:
            sections[key.split(".")[0]] = sections.get(key.split(".")[0], 0) + 1
        listed = ", ".join(f"{s} ({n})" for s, n in sections.items())
        parts.append(f"It lacks {len(preset.filled)} values ({listed}), filled in from acs1996 and not measured for this "
                     f"style. Drawings that use them (new features) may not match the style.")
    generated = preset.probe_version is not None or (set(preset.derived) - set(preset.filled))
    if generated and (preset.probe_version or 0) > current:
        return (f"WARNING: preset {name!r} was built from style probe version {preset.probe_version}, newer than this "
                f"version of chem-svg-cdxml knows ({current}): update chem-svg-cdxml.")
    if generated:
        later, keys = derive.probe_stale(preset.probe_version, [k for k in preset.derived if k not in preset.filled])
        if keys:
            built = preset.probe_version or f"{derive.RELEASED_PROBE} (chem-svg-cdxml 1.0)"
            versions = ", ".join(f"{v.version} ({v.date})" for v in later)
            versions = f"versions {versions} measure" if len(later) > 1 else f"version {versions} measures"
            parts.append(f"It was built from style probe version {built}; {versions} "
                         f"{len(keys)} of its values that it carried over from acs1996: {', '.join(keys)}. Drawings "
                         f"that use them may not match the style.")
    if not parts:
        return None
    return (f"WARNING: preset {name!r} is older than this version of chem-svg-cdxml. {' '.join(parts)} Rebuild the preset "
            f"from a new style probe (README, \"Adding a style\").")
