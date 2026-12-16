"""A preset's values that nothing measured, derived from acs1996 (style-spec.md §16).

new_preset.py builds a style's preset from one ChemDraw file, the style probe: settings and specimens
are measured, and everything else is derived here from acs1996 by rules (dimensionless ratios copied,
placement defaults scaled by the bond length ratio, text pitches by the label size, arrow marks by the
line width, the Lewis bond length from the label font). The rules live in the package, not in
scripts/, because loading a preset uses them too: a preset written before a release added a section
(1.0: `retro`, `no_reaction`, `ts`) is completed by the same rules (fill_missing) and loads with a
warning, so a user's own style keeps working (README "Adding a style"). A preset built from an older
style probe, before a probe version added a specimen for one of its derived values, loads with a warning
naming those values (PROBE_VERSIONS, probe_stale).
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from fnmatch import fnmatchcase
from pathlib import Path

import yaml

from .draw_mol import element_x
from .fontmetrics import load_face

PRESET_DIR = Path(__file__).resolve().parents[2] / "presets"
BASE_PRESET = "acs1996"
BASE_BOND_LENGTH = 14.4  # acs1996's lengths.bond_length: scale = bond length / this

# A sign's box dx per LabelSize: ChemDraw's tool draws one at the first, applying a style rewrites it to the second x LabelSize^2.
# They agree at 10 pt and part quickly away from it, and the sign's bars and ring follow the box (style-spec.md §16).
FRESH_SIGN_BOX, RESTYLED_SIGN_BOX = 0.75, 0.075

# dimensionless placement defaults: not scaled
UNSCALED_PLACEMENT = ("curved_arrow.curvature", "curved_arrow.loop_curvature", "cycle.tail_join_in", "cycle.tail_join_out",
                      "cycle.tail_turn", "polymer.slash_angle", "loop.sweep")

# carried over unchanged, unmeasured: dimensionless, or constant in pt at every ACS scale
COPIED_PREFIXES = ("ratios.", "haptic.", "coordination.", "bicyclic.")
COPIED = ("lengths.label_outline_offset_x", "lengths.label_outline_offset_y", "charge.digit_scale", "text.line_pitch_extra",
          "cdxml.arrow_box_pad", "cdxml.resonance_box_pad", "chair.axial_up", "chair.equatorial_deg", "chair.heteroatom_vertex",
          "polymer.lip_per_height", "polymer.crossing_stretch", "polymer.round_radius_per_chord", "cdxml.retro_heads.standard", "cdxml.retro_heads.large",
          "ts.partial_length")
# acs1996 x k, 3 decimals. ChemDraw draws a bracket's lip at 0.0726 x its bar's height, whatever the style (resonance_x*,
# gate re-saves): a probe's lip would report the probe's bracket, so the default keeps acs1996's proportion to the bond.
SCALED = ("bracket.lip_length", "polymer.wave_length", "polymer.wave_half_period", "polymer.wave_amplitude")
# acs1996 x LabelSize / its LabelSize: a text pitch follows the text, not the bonds
SCALED_BY_LABEL = ("text.line_pitch_sub_upper", "text.line_pitch_sub_lower", "polymer.label_size")
# acs1996 x LineWidth / its LineWidth: arrows_retro_x1.0's retro and no-reaction sizes are HeadSize x LineWidth / 100
# x 1.003, its strokes 0.75 / 1.06 x LineWidth (style-spec.md §3.8). The probes (2026-12-03) hold the sizes at LineWidth
# 0.6 and 2.16 and keep HeadSize; their strokes come out a few hundredths off (Open), so they set nothing.
SCALED_BY_LINE_WIDTH = ("retro.chevron_width", "no_reaction.cross_width", "no_reaction.hash_width", "cdxml.mark_box_pad",
                        "cdxml.retro_box_tip")
SCALED_BY_LINE_WIDTH_PREFIXES = ("retro.heads.", "no_reaction.marks.")
# A preset's lists: documentation of each value's relation to x1.0, not values
LISTS = ("exempt", "nonlinear", "assumed_exempt", "approx", "placement", "derived")


@dataclass(frozen=True)
class ProbeVersion:
    """One version of the style probe (presets/probe/style_probe.yaml and dash_sweep.yaml, style-spec.md §16)."""
    version: int
    date: str
    specimens: str  # what it added
    # Preset keys (fnmatch patterns) its new specimens measure: new keys, or keys derived before (a change of rule).
    # A preset built from an earlier version carries these over from acs1996 instead; loading it warns.
    keys: tuple[str, ...] = ()


# Every probe version, oldest first. A change to the probe's specimens adds a version here, with the keys they measure
# (none when they only check derivation rules), and measure_specimens must then require the new specimens, so that
# new_preset.py build refuses a probe saved before them.
PROBE_VERSIONS = (
    ProbeVersion(1, "2026-11-06", "bonds, labels and charge signs, NH and tails, reaction, equilibrium and ↔ arrows, "
                 "brackets, curved arrows, lone pairs and a radical (before 1.0, unreleased)"),
    ProbeVersion(2, "2026-12-02", "⇒ and no-reaction arrows, transition states and the dashed-bond sweep (1.0.0): they check "
                 "derivation rules (retro.*, no_reaction.*, ts.*) and measure no key"),
)
PROBE_VERSION = PROBE_VERSIONS[-1].version
# The probe 1.0.0 shipped: a generated preset written before probe_version was recorded (1.0.x) was built from it
RELEASED_PROBE = 2


def probe_stale(probe_version: int | None, derived: list[str]) -> tuple[list[ProbeVersion], list[str]]:
    """(the probe versions after `probe_version`, the `derived` keys their specimens measure). A preset
    built from probe version n carried those keys over from acs1996; a newer probe measures them."""
    later = [v for v in PROBE_VERSIONS if v.version > (probe_version or RELEASED_PROBE)]
    keys = sorted(k for k in derived if any(fnmatchcase(k, pat) for v in later for pat in v.keys))
    return later, keys


@dataclass(frozen=True)
class Value:
    value: object
    source: str  # settings | probe | derived | option
    note: str


def flat(d: dict, prefix: str = "") -> dict:
    """A nested preset dict as {"section.key": value}."""
    out = {}
    for k, v in d.items():
        if isinstance(v, dict):
            out.update(flat(v, f"{prefix}{k}."))
        else:
            out[f"{prefix}{k}"] = v
    return out


def base_values() -> tuple[dict, dict]:
    """The base preset as loaded: its nested dict, and flat without the lists."""
    raw = yaml.safe_load((PRESET_DIR / f"{BASE_PRESET}.yaml").read_text())
    return raw, flat({k: v for k, v in raw.items() if k not in LISTS})


def lewis_bond_length(label_size: float, dot_spacing: float, dot_radius: float, gap: float) -> float:
    """lewis.bond_length (the base preset's comment, tests/test_lewis.py): the smallest 0.5 pt value where
    three shared-pair columns fit between two Cl or Br labels with 2 x lone_pair.gap to each box."""
    face = load_face("Regular")
    need = 0.0
    for el in ("Cl", "Br"):
        b = face.text_ink_bounds(el, label_size)
        ex = element_x(face, el, label_size, "right")
        need = max(need, (ex + b[2]) - (ex + b[0]) + 2 * dot_spacing + 2 * dot_radius + 4 * gap)
    return math.ceil(2 * need) / 2


def ring_radius_of_box(dx: float, line_width: float) -> float:
    """ChemDraw's circled-sign ring from its box dx and the line width: 7.5 -> 3.59, 6 -> 2.89, 4.8 -> 2.39,
    4.5 -> 2.24 at LineWidth 0.6 (charges_lewis_x*, style_probe_x0.8), 13.5 -> 6.864 at 2.16 (the presentation
    probe), all within 0.03 pt."""
    return round(0.4 * line_width + 4 / 9 * dx, 3)


def bar_length_of_box(dx: float, line_width: float) -> float:
    """ChemDraw's sign bars from the box dx and the line width: exact on 7.5, 6, 4.8, 4.5 and 2.7 at LineWidth 0.6
    (charges_lewis_x*) and on 13.5 at 2.16 (the presentation probe)."""
    return round(line_width + 4 / 9 * dx, 3)


def scale_of(bond_length: float) -> float:
    return round(bond_length / BASE_BOND_LENGTH, 3)


def rounded_placement(v0: float, k: float) -> float:
    return math.floor(2 * k * v0 + 0.5) / 2


def derive(base: dict[str, object], placement: list[str], known: dict[str, Value],
           strict: bool = True) -> dict[str, Value]:
    """The values `known` (settings, specimens, options) doesn't hold, from the flat base preset and
    the bond length ratio. A value with no rule raises when `strict` (new_preset.py: measure it, or give
    it a rule); otherwise (fill_missing, an older preset) a number or list of numbers is scaled by the
    bond length ratio and anything else copied, noted "no rule"."""
    k = known["lengths.bond_length"].value / BASE_BOND_LENGTH
    k_label = known["text.label_size"].value / base["text.label_size"]
    k_lw = known["lengths.line_width"].value / base["lengths.line_width"]
    out: dict[str, Value] = {}
    dr, sp = known["lone_pair.dot_radius"].value, known["lone_pair.dot_spacing"].value
    circled = round(FRESH_SIGN_BOX * known["text.label_size"].value, 3)
    hs = known["lengths.hash_spacing"].value

    def d(v, why: str) -> Value:
        return Value(v, "derived", f"derived from {BASE_PRESET} {why}, unmeasured")
    rules = {"cdxml.lone_pair_box_reach": d(round(dr + 0.137, 2), "lone_pair.dot_radius + 0.137 (three ACS scales)"),
             "cdxml.electron_box_reach": d(round(dr + 0.067, 2), "lone_pair.dot_radius + 0.067 (three ACS scales)"),
             "cdxml.circled_box_dx": d(circled, "rule: a circled sign drawn fresh, 0.75 x LabelSize (three ACS scales)"),
             "charge.circle_radius": d(ring_radius_of_box(circled, known["lengths.line_width"].value),
                                       "rule: 0.4 x LineWidth + 4/9 x cdxml.circled_box_dx (charges_lewis_x*, the probes)"),
             # the style probes' sweep (style-spec.md §19): a dash count from 1.3 x HashSpacing, the hydrogen bond's
             # dash 0.5 x HashSpacing, its stroke 1.2 x LineWidth on ChemDraw's 0.05 pt SVG grid (0.70 at 0.60, 2.6 at 2.16)
             "ts.dash_length": d(round(1.3 * hs, 3), "rule: 1.3 x HashSpacing (the style probes, four styles)"),
             "ts.hbond_dash": d(round(0.5 * hs, 3), "rule: 0.5 x HashSpacing (the style probes, four styles)"),
             "ts.hbond_width": d(round(round(1.2 * known["lengths.line_width"].value / 0.05) * 0.05, 2),
                                 "rule: 1.2 x LineWidth on the 0.05 pt grid (the style probes: 0.70 at 0.60, 2.6 at 2.16)")}
    for key, v0 in base.items():
        if key in known or key in ("name", "scale"):
            continue
        if rules.get(key):
            out[key] = rules[key]
        elif key == "lewis.bond_length":
            continue  # after lone_pair.gap
        elif key == "chair.vertices":
            out[key] = d([[round(k * x, 2), round(k * y, 2)] for x, y in v0], f"x {k:.3f} (a template, exact in the bond length)")
        elif key in UNSCALED_PLACEMENT:
            out[key] = d(v0, "(dimensionless placement default)")
        elif key in placement:
            out[key] = d(rounded_placement(v0, k), f"x {k:.3f}, on the 0.5 pt grid (placement default)")
        elif key.startswith(COPIED_PREFIXES) or key in COPIED:
            out[key] = d(v0, "(not scaled at any ACS scale)")
        elif key in SCALED:
            out[key] = d(round(k * v0, 3), f"x {k:.3f}")
        elif key in SCALED_BY_LINE_WIDTH or key.startswith(SCALED_BY_LINE_WIDTH_PREFIXES):
            out[key] = d(round(k_lw * v0, 3), f"x {k_lw:.3f} (LineWidth)")
        elif key in SCALED_BY_LABEL:
            out[key] = d(round(k_label * v0, 3), f"x {k_label:.3f} (LabelSize)")
        elif strict:
            raise ValueError(f"no source for preset value {key!r}: measure it, or give it a rule")
        else:
            out[key] = d(_scaled(v0, k), f"x {k:.3f} (no rule: scaled by the bond length)")
    if "lewis.bond_length" not in known:
        gap = (out.get("lone_pair.gap") or known["lone_pair.gap"]).value
        out["lewis.bond_length"] = d(lewis_bond_length(known["text.label_size"].value, sp, dr, gap),
                                     "rule: three shared-pair columns between Cl or Br labels (tests/test_lewis.py)")
    return out


def _scaled(v, k: float):
    if isinstance(v, bool) or not isinstance(v, (int, float, list)):
        return v
    if isinstance(v, list):
        return [_scaled(x, k) for x in v]
    return round(k * v, 3)


def fill_missing(raw: dict) -> tuple[dict, list[str]]:
    """(`raw` with every value acs1996 has and it lacks, derived by the rules above; those keys). An
    older preset, built before a release added sections, loads this way; the caller warns. The filled
    keys join the preset's `derived` list."""
    base_raw, base = base_values()
    have = flat({k: v for k, v in raw.items() if k not in LISTS})
    missing = [k for k in base if k not in have]
    if not missing:
        return raw, []
    known = {k: Value(v, "preset", "the preset file") for k, v in have.items()}
    derived = derive(base, raw.get("placement", base_raw["placement"]), known, strict=False)
    out = {k: (dict(v) if isinstance(v, dict) else v) for k, v in raw.items()}
    for key in missing:
        *path, leaf = key.split(".")
        node = out
        for part in path:
            node[part] = dict(node.get(part) or {})
            node = node[part]
        node[leaf] = derived[key].value
    out["derived"] = sorted(set(raw.get("derived", [])) | set(missing))
    return out, missing
