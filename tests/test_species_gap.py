"""Species drawn side by side (a spec without steps; inbox 2026-12-07, side-by-side Lewis structures):
the default gap is the pitch a '+' between them would give (2 x plus_gap + the '+' width), so neighbouring
structures don't read as one; `layout.species_gap` sets it. Each species is centered on its atom positions,
so charge labels above one structure don't move it off its neighbours' atom rows."""

import pytest
from pydantic import ValidationError

from chem_svg_cdxml.placed import m1_placed
from chem_svg_cdxml.row import face_plus_width
from chem_svg_cdxml.preset import load_preset
from chem_svg_cdxml.spec import load_spec

ETHYLAMMONIUM = "[C:1]([H:4])([H:5])([H:6])[C:2]([H:7])([H:8])[N+:3]([H:9])([H:10])[H:11]"
SPEC = f"""preset: acs1996
species:
  formal: {{smiles: "{ETHYLAMMONIUM}", lewis: {{electrons: formal_charge}}}}
  oxidation:
    smiles: "{ETHYLAMMONIUM}"
    lewis: {{electrons: oxidation_state}}
    charge_labels: {{3: "3-", 4: "1+", 5: "1+", 6: "1+", 7: "1+", 8: "1+", 9: "1+", 10: "1+", 11: "1+"}}
"""


def _placed(tmp_path, text):
    path = tmp_path / "spec.yaml"
    path.write_text(text)
    return m1_placed(load_spec(path), tmp_path)


def _gaps(placed):
    boxes = [p.group.bbox() for p in placed]
    return [b[0] - a[2] for a, b in zip(boxes, boxes[1:])]


def test_default_gap_is_the_plus_pitch(tmp_path):
    preset = load_preset("acs1996")
    (gap,) = _gaps(_placed(tmp_path, SPEC))
    assert gap == pytest.approx(2 * preset.scheme.plus_gap + face_plus_width(preset))


def test_species_gap_sets_it(tmp_path):
    (gap,) = _gaps(_placed(tmp_path, SPEC + "layout: {species_gap: 30}\n"))
    assert gap == pytest.approx(30)


def test_atom_rows_line_up(tmp_path):
    """The charge labels above the oxidation-state structure's top H's don't push it down."""
    formal, oxidation = _placed(tmp_path, SPEC)
    rows = []
    for p in (formal, oxidation):
        rows.append(sorted({round(a.y + p.offset[1], 3) for a in p.mol.atoms}))
    assert rows[0] == rows[1]


def test_species_gap_needs_a_species_set(tmp_path):
    text = SPEC + "layout: {species_gap: 30}\nsteps:\n  - {from: formal, to: oxidation}\n"
    path = tmp_path / "spec.yaml"
    path.write_text(text)
    with pytest.raises(ValidationError, match="species_gap"):
        load_spec(path)
