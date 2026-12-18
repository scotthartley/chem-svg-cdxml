"""Regression gallery: approved renders in tests/gallery/ (CLAUDE.md, design.md §10).

Cases:
- <reference>.png: our drawing of each ChemDraw reference's templates, on ChemDraw's page
  (scheme references also with our arrows and captions at ChemDraw's positions).
- m1_smiles_x<k>.png: examples/m1/m1_smiles_x<k>.yaml (RDKit layouts).
- m1_lewis_x<k>.png, m1_lewis_lines_x<k>.png, m1_lewis_assigned_x1.0.png, m1_lewis_geometry_x<k>.png,
  m1_lewis_geometry_lines_x<k>.png: examples/m1/m1_lewis_*.yaml
  (Lewis structures: shared pairs as dots, as bond lines, and assigned electrons).
- m1_abbrev_x1.0.png: examples/m1/m1_abbrev_x1.0.yaml (abbreviations in both forms, from SMILES).
- m1_carbenes_x1.0.png: examples/m1/m1_carbenes_x1.0.yaml (singlet carbene / nitrene pairs, a triplet).
- m1_free_anions_x1.0.png: examples/m1/m1_free_anions_x1.0.yaml (TfO⁻, AcO⁻, TsO⁻, MsO⁻ as one label each).
- m1_salts_x1.0.png: examples/m1/m1_salts_x1.0.yaml (salts after the structure and in labels, style-spec.md §3.7).
- m2_*.png: examples/m2/m2_*.yaml schemes with our own layout (m2_sequence_x<k>: the M2 acceptance;
  m2_wrap_conditions_x1.0: conditions wrapped to the row width, style-spec.md Open 13).
- mech_basic_x<k>.png: the mechanism references' templates with our curved arrows on ChemDraw's
  CurvePoints and our dots at its centers.
- m3_*.png: examples/m3/m3_*.yaml mechanisms with our own layout (the M3 acceptance).
- resonance_x<k>.png: the resonance references' templates with our ↔ arrows and brackets on
  ChemDraw's.
- equilibrium_x<k>.png, arrows_large_x1.0.png: our equilibrium, forward and ↔ arrows on
  ChemDraw's, with the captions (no structures: the references' "B" is a stand-in atom).
- m4_*.png: examples/m4/m4_*.yaml with our own layout (m4_nitration_x<k>: the M4 acceptance;
  m4_perkin_x1.0: omit / over; m4_snar_x<k>: a short lone-pair hook as an excursion;
  m4_cyclopropanation_x1.0: α-elimination and a singlet carbene's lp(n) tail).
- m6_*.png: examples/m6/m6_*_cycle_x1.0.yaml catalytic cycles (style-spec.md §15: arc arrows, arc
  equilibria, tails entering and leaving, square-planar Pd; m6_fueled_cycle: two steps;
  m6_anhydride_cycle: start at 9 o'clock, two species with "+" at one position;
  m6_*_cycles_x1.0: interacting cycles, meshed, style-spec.md §15.4).

- m1_kekule_x1.0, m2_rows_x1.0, m3_silver_sn1_x1.0, m3_bf3_x1.0, m4_carbene_x1.0,
  m4_resonance_display_x1.0, m6_dmap_cycle_x1.0, m6_atrp_cycle_x1.0, m6_sensitizer_cycle_x1.0: species
  features in each context of references/feature-matrix.md (release-1.0.md B1).
- Phase C (release-1.0.md): m1_lewis_interhalogens_x1.0 (hypervalent halogens), m1_highlight_x1.0,
  m1_highlight_labels_x1.0, m3_highlight_x1.0 (colour), m2_retro_x1.0 / x0.6 and arrows_retro_x1.0 (⇒ and
  no-reaction arrows), m2_ts_sn2_x1.0, m2_ts_e2_x1.0 (transition states), m1_hbond_x1.0 (a hydrogen bond).
- m1_bracket_charge_x1.0, m1_bracket_lewis_x1.0, m2_bracket_x1.0: bracketed ions with their overall
  charge (style-spec.md §20; approved 2026-12-03).
- m1_show_h_x1.0, m3_sn2_inversion_x1.0: `show_h` (an atom's H's drawn, a stereocenter's with its mark;
  in a chair, highlighted, and inverted by an SN2 step).
- m7_*.png: examples/m7/m7_*.yaml polymers (style-spec.md §17: brackets, a random and a block
  copolymer, subscripts, a wavy chain end, n styrene, radical propagation; m7_polymers_2, §17.2: a nested
  repeat, a graft and crosslinked chains with round inner brackets).
- cdxml/<stem>.cdxml: render.py's CDXML output for the specs in CDXML_SPECS (cdxml_writer),
  compared as text after lxml C14N.

All PNGs are rendered at 4 px/pt with a transparent background. tests/test_gallery.py re-renders
every case and compares pixels (the CDXML cases, canonical text). Rewriting the gallery needs the user's approval of the new
images (CLAUDE.md), so --update is only for after that approval.

Usage: uv run python scripts/gallery.py [--review DIR] [--update]
"""

from __future__ import annotations

import argparse
import io
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import measure_refs as mr  # noqa: E402
from compare import render_reference  # noqa: E402

from chem_svg_cdxml.figure import render_spec, spec_cdxml  # noqa: E402
from chem_svg_cdxml.preview import rasterize  # noqa: E402
from chem_svg_cdxml.svg_writer import to_svg  # noqa: E402

GALLERY = mr.REPO / "tests" / "gallery"
PX_PER_PT = 4.0
REFERENCES = ["m1_set_x1.0", "m1_set_x0.8", "m1_set_x0.6", "double_bonds_x1.0", "labels_x1.0",
              "scheme_basic_x1.0", "scheme_basic_x0.8", "scheme_basic_x0.6",
              "scheme_multi_x1.0", "scheme_multi_x0.8", "scheme_multi_x0.6",
              "mech_basic_x1.0", "mech_basic_x0.8", "mech_basic_x0.6",
              "resonance_x1.0", "resonance_x0.8", "resonance_x0.6",
              "abbrev_x1.0", "abbrev_x0.8", "abbrev_x0.6",
              "equilibrium_x1.0", "equilibrium_x0.8", "equilibrium_x0.6", "arrows_large_x1.0",
              "chair_x1.0", "chair_x0.8", "chair_x0.6", "arrows_retro_x1.0", "chair_2_x1.0",
              "bicyclic_x1.0"]
SPECS = ["examples/m1/m1_smiles_x1.0.yaml", "examples/m1/m1_smiles_x0.8.yaml", "examples/m1/m1_smiles_x0.6.yaml",
         "examples/m1/m1_lewis_x1.0.yaml", "examples/m1/m1_lewis_x0.8.yaml", "examples/m1/m1_lewis_x0.6.yaml",
         "examples/m1/m1_lewis_lines_x1.0.yaml", "examples/m1/m1_lewis_lines_x0.8.yaml", "examples/m1/m1_lewis_lines_x0.6.yaml",
         "examples/m1/m1_lewis_assigned_x1.0.yaml",
         "examples/m1/m1_lewis_geometry_x1.0.yaml", "examples/m1/m1_lewis_geometry_x0.8.yaml",
         "examples/m1/m1_lewis_geometry_x0.6.yaml", "examples/m1/m1_lewis_geometry_lines_x1.0.yaml",
         "examples/m1/m1_lewis_geometry_lines_x0.8.yaml", "examples/m1/m1_lewis_geometry_lines_x0.6.yaml",
         "examples/m1/m1_charges_x1.0.yaml", "examples/m1/m1_charges_x0.8.yaml", "examples/m1/m1_charges_x0.6.yaml",
         "examples/m1/m1_abbrev_x1.0.yaml", "examples/m1/m1_carbenes_x1.0.yaml", "examples/m1/m1_free_anions_x1.0.yaml",
         "examples/m1/m1_salts_x1.0.yaml", "examples/m2/m2_salt_x1.0.yaml",
         "examples/m1/m1_chair_x1.0.yaml", "examples/m1/m1_chair_x0.8.yaml", "examples/m1/m1_chair_x0.6.yaml",
         "examples/m2/m2_sequence_x1.0.yaml", "examples/m2/m2_sequence_x0.8.yaml", "examples/m2/m2_sequence_x0.6.yaml",
         "examples/m2/m2_scheme_basic_x1.0.yaml", "examples/m2/m2_scheme_basic_x0.8.yaml", "examples/m2/m2_scheme_basic_x0.6.yaml",
         "examples/m2/m2_scheme_multi_x1.0.yaml", "examples/m2/m2_scheme_multi_x0.8.yaml", "examples/m2/m2_scheme_multi_x0.6.yaml",
         "examples/m2/m2_suzuki_x1.0.yaml", "examples/m2/m2_stages_x1.0.yaml", "examples/m2/m2_stages3_x1.0.yaml",
         "examples/m2/m2_wrap_conditions_x1.0.yaml",
         "examples/m2/m2_equilibrium_x1.0.yaml", "examples/m2/m2_equilibrium_x0.8.yaml", "examples/m2/m2_equilibrium_x0.6.yaml",
         "examples/m3/m3_sn2_x1.0.yaml", "examples/m3/m3_sn2_x0.8.yaml", "examples/m3/m3_sn2_x0.6.yaml",
         "examples/m3/m3_e2_x1.0.yaml", "examples/m3/m3_e2_chair_x1.0.yaml", "examples/m3/m3_carbonyl_addition_x1.0.yaml",
         "examples/m3/m3_radical_initiation_x1.0.yaml", "examples/m3/m3_radical_propagation_x1.0.yaml",
         "examples/m3/m3_radical_propagation_2_x1.0.yaml", "examples/m3/m3_proton_transfer_x1.0.yaml",
         "examples/m4/m4_nitration_x1.0.yaml", "examples/m4/m4_nitration_x0.8.yaml", "examples/m4/m4_nitration_x0.6.yaml",
         "examples/m4/m4_resonance_x1.0.yaml", "examples/m4/m4_resonance_x0.8.yaml", "examples/m4/m4_resonance_x0.6.yaml",
         "examples/m4/m4_wrap_x1.0.yaml", "examples/m4/m4_wrap_x0.8.yaml", "examples/m4/m4_wrap_x0.6.yaml",
         "examples/m4/m4_perkin_x1.0.yaml", "examples/m4/m4_snar_x1.0.yaml", "examples/m4/m4_snar_x0.8.yaml",
         "examples/m4/m4_cyclopropanation_x1.0.yaml",
         "examples/m6/m6_suzuki_cycle_x1.0.yaml", "examples/m6/m6_enamine_cycle_x1.0.yaml",
         "examples/m6/m6_fueled_cycle_x1.0.yaml", "examples/m6/m6_anhydride_cycle_x1.0.yaml",
         "examples/m7/m7_polymers_x1.0.yaml", "examples/m7/m7_chain_end_x1.0.yaml", "examples/m7/m7_scheme_x1.0.yaml",
         "examples/m7/m7_propagation_x1.0.yaml", "examples/m7/m7_raft_x1.0.yaml",
         "examples/benchmarks/nitration_accepted.yaml",
         # feature-matrix.md combinations (docs/release-1.0.md B1)
         "examples/m1/m1_kekule_x1.0.yaml", "examples/m2/m2_rows_x1.0.yaml", "examples/m3/m3_silver_sn1_x1.0.yaml",
         "examples/m3/m3_bf3_x1.0.yaml", "examples/m4/m4_carbene_x1.0.yaml", "examples/m4/m4_resonance_display_x1.0.yaml",
         "examples/m6/m6_dmap_cycle_x1.0.yaml", "examples/m6/m6_atrp_cycle_x1.0.yaml",
         "examples/m6/m6_sensitizer_cycle_x1.0.yaml",
         # Phase C (docs/release-1.0.md): interhalogens, highlighting, ⇒ and no-reaction arrows, transition states
         "examples/m1/m1_lewis_interhalogens_x1.0.yaml", "examples/m1/m1_highlight_x1.0.yaml",
         "examples/m1/m1_highlight_labels_x1.0.yaml", "examples/m3/m3_highlight_x1.0.yaml",
         "examples/m2/m2_retro_x1.0.yaml", "examples/m2/m2_retro_x0.6.yaml",
         "examples/m2/m2_ts_sn2_x1.0.yaml", "examples/m2/m2_ts_e2_x1.0.yaml", "examples/m1/m1_hbond_x1.0.yaml",
         # bracketed ions (style-spec.md §20)
         "examples/m1/m1_bracket_charge_x1.0.yaml", "examples/m1/m1_bracket_lewis_x1.0.yaml",
         "examples/m2/m2_bracket_x1.0.yaml",
         # show_h: an atom's H's drawn (feature-matrix.md)
         "examples/m1/m1_show_h_x1.0.yaml", "examples/m3/m3_sn2_inversion_x1.0.yaml",
         # haptic complexes and aromatic circles (style-spec.md §21; docs/release-1.1.md F1)
         "examples/m1/m1_haptic_x1.0.yaml", "examples/m1/m1_aromatic_x1.0.yaml", "examples/m6/m6_tsuji_trost_cycle_x1.0.yaml",
         # coordination geometry (style-spec.md §22; docs/release-1.1.md F6)
         "examples/m1/m1_coordination_x1.0.yaml",
         # interacting catalytic cycles (style-spec.md §15.4; docs/release-1.1.md F2)
         "examples/m6/m6_sonogashira_cycles_x1.0.yaml", "examples/m6/m6_photoredox_cycles_x1.0.yaml",
         # fused and spiro chairs, the boat (style-spec.md §14.3; docs/release-1.1.md F8)
         "examples/m1/m1_chair_2_x1.0.yaml",
         # bridged bicyclic cages (style-spec.md §23; docs/release-1.1.md F3)
         "examples/m1/m1_bicyclic_x1.0.yaml",
         # atropisomers (style-spec.md §24; docs/release-1.1.md F5)
         "examples/m1/m1_atrop_x1.0.yaml",
         # polymers with several segments: nested, graft, crosslink (style-spec.md §17.2; docs/release-1.1.md F4)
         "examples/m7/m7_polymers_2_x1.0.yaml", "examples/m7/m7_crosslink_block_x1.0.yaml",
         # off-cycle branches and the propagation loop (style-spec.md §15.5, §15.6; docs/release-1.1.md F9, F10)
         "examples/m6/m6_heck_precat_cycle_x1.0.yaml", "examples/m7/m7_raft_main_x1.0.yaml",
         # long bonds in crowded structures (style-spec.md §25; backlog C14)
         "examples/m1/m1_long_bonds_x1.0.yaml",
         # numbers and captions under species (docs/release-1.1.md stage 7, backlog C18)
         "examples/m1/m1_captions_x1.0.yaml",
         # row labels (docs/release-1.1.md stage 8, backlog C19)
         "examples/m3/m3_radical_chain_x1.0.yaml"]

# New cases awaiting the user's approval of their renders: tests/test_gallery.py skips one while
# it has no approved PNG. After approval (--update), take it off this list.
PENDING: set[str] = set()


CDXML_SPECS = ["examples/m1/m1_smiles_x1.0.yaml", "examples/m1/m1_charges_x1.0.yaml", "examples/m2/m2_scheme_basic_x1.0.yaml",
               "examples/m2/m2_equilibrium_x1.0.yaml", "examples/m3/m3_sn2_x1.0.yaml", "examples/m3/m3_radical_propagation_x1.0.yaml",
               "examples/m3/m3_carbonyl_addition_x1.0.yaml", "examples/m3/m3_proton_transfer_x1.0.yaml",
               "examples/m1/m1_abbrev_x1.0.yaml", "examples/m4/m4_resonance_x1.0.yaml", "examples/m4/m4_wrap_x1.0.yaml",
               "examples/m4/m4_nitration_x1.0.yaml", "examples/m1/m1_lewis_x1.0.yaml", "examples/m1/m1_lewis_lines_x1.0.yaml",
               "examples/m1/m1_lewis_assigned_x1.0.yaml", "examples/m1/m1_lewis_geometry_x1.0.yaml",
               "examples/m1/m1_lewis_geometry_lines_x1.0.yaml", "examples/m1/m1_chair_x1.0.yaml",
               "examples/m1/m1_carbenes_x1.0.yaml", "examples/m6/m6_suzuki_cycle_x1.0.yaml",
               "examples/m6/m6_enamine_cycle_x1.0.yaml", "examples/m6/m6_fueled_cycle_x1.0.yaml",
               "examples/m6/m6_anhydride_cycle_x1.0.yaml", "examples/m7/m7_polymers_x1.0.yaml",
               "examples/m7/m7_scheme_x1.0.yaml", "examples/m7/m7_raft_x1.0.yaml",
               "examples/m1/m1_free_anions_x1.0.yaml", "examples/m1/m1_salts_x1.0.yaml",
               "examples/m2/m2_salt_x1.0.yaml", "examples/m2/m2_wrap_conditions_x1.0.yaml",
               "examples/m1/m1_lewis_interhalogens_x1.0.yaml", "examples/m1/m1_highlight_labels_x1.0.yaml",
               "examples/m3/m3_highlight_x1.0.yaml", "examples/m2/m2_retro_x1.0.yaml",
               "examples/m2/m2_ts_sn2_x1.0.yaml", "examples/m2/m2_ts_e2_x1.0.yaml", "examples/m1/m1_hbond_x1.0.yaml",
               "examples/m1/m1_bracket_charge_x1.0.yaml", "examples/m1/m1_bracket_lewis_x1.0.yaml",
               "examples/m2/m2_bracket_x1.0.yaml",
               "examples/m1/m1_show_h_x1.0.yaml", "examples/m3/m3_sn2_inversion_x1.0.yaml",
               "examples/m1/m1_haptic_x1.0.yaml", "examples/m1/m1_aromatic_x1.0.yaml", "examples/m6/m6_tsuji_trost_cycle_x1.0.yaml",
               "examples/m1/m1_coordination_x1.0.yaml",
               "examples/m6/m6_sonogashira_cycles_x1.0.yaml", "examples/m6/m6_photoredox_cycles_x1.0.yaml",
               "examples/m1/m1_chair_2_x1.0.yaml", "examples/m1/m1_bicyclic_x1.0.yaml",
               "examples/m1/m1_atrop_x1.0.yaml", "examples/m7/m7_polymers_2_x1.0.yaml",
               "examples/m7/m7_crosslink_block_x1.0.yaml",
               "examples/m6/m6_heck_precat_cycle_x1.0.yaml", "examples/m7/m7_raft_main_x1.0.yaml",
               "examples/m1/m1_long_bonds_x1.0.yaml", "examples/m1/m1_captions_x1.0.yaml",
               "examples/m3/m3_radical_chain_x1.0.yaml"]


_SPEC_BY_NAME = {Path(s).stem: s for s in SPECS}
_CDXML_SPEC_BY_NAME = {Path(s).stem: s for s in CDXML_SPECS}


def spec_svg(path: Path) -> str:
    """The same layout function as scripts/render.py."""
    return to_svg(render_spec(path))[0]


def case_names() -> list[str]:
    """Every gallery case's name, without rendering. The ChemDraw-reference cases need
    reference_renders/ (local only, not in the public repo); without it they are left out."""
    return ([ref for ref in REFERENCES if (mr.REF_DIR / f"{ref}.svg").exists()]
            + [Path(s).stem for s in SPECS])


def case_svg(name: str) -> str:
    """The SVG text of one gallery case."""
    if name in REFERENCES:
        return render_reference(name).svg
    return spec_svg(mr.REPO / _SPEC_BY_NAME[name])


def cases() -> dict[str, str]:
    """name -> SVG text for every gallery case."""
    return {name: case_svg(name) for name in case_names()}


def cdxml_case_names() -> list[str]:
    return [Path(s).stem for s in CDXML_SPECS]


def cdxml_case(name: str) -> str:
    """The CDXML text (render.py writes it by default) of one CDXML case."""
    return spec_cdxml(mr.REPO / _CDXML_SPEC_BY_NAME[name], warn=lambda m: None)


def cdxml_cases() -> dict[str, str]:
    """name -> CDXML text for every CDXML case."""
    return {name: cdxml_case(name) for name in cdxml_case_names()}


def canonical(text: str) -> bytes:
    """C14N of a CDXML text, insignificant whitespace dropped (the DOCTYPE isn't part of it), and
    without CreationProgram, which carries the package version."""
    from lxml import etree
    root = etree.fromstring(text.encode(), etree.XMLParser(load_dtd=False, no_network=True, remove_blank_text=True))
    root.attrib.pop("CreationProgram", None)
    return etree.tostring(root, method="c14n")


def png(svg: str) -> bytes:
    return rasterize(svg, PX_PER_PT)


def alpha(png_bytes: bytes):
    import numpy as np
    from PIL import Image
    return np.asarray(Image.open(io.BytesIO(png_bytes)).convert("RGBA"))[:, :, 3].astype(float) / 255


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--update", action="store_true", help="overwrite tests/gallery (needs user approval)")
    ap.add_argument("--review", type=Path, help="write new or changed renders here, for the user to review")
    args = ap.parse_args(argv)
    GALLERY.mkdir(parents=True, exist_ok=True)
    for name, svg in cases().items():
        path = GALLERY / f"{name}.png"
        data = png(svg)
        if args.update:
            path.write_bytes(data)
            print(f"wrote {path.relative_to(mr.REPO)}")
        else:
            same = path.exists() and path.read_bytes() == data
            print(f"{name:22} {'identical' if same else 'DIFFERS or missing'}")
            if not same and args.review:
                args.review.mkdir(parents=True, exist_ok=True)
                (args.review / f"{name}.png").write_bytes(data)
    (GALLERY / "cdxml").mkdir(exist_ok=True)
    for name, text in cdxml_cases().items():
        path = GALLERY / "cdxml" / f"{name}.cdxml"
        if args.update:
            path.write_text(text)
            print(f"wrote {path.relative_to(mr.REPO)}")
        else:
            same = path.exists() and canonical(path.read_text()) == canonical(text)
            print(f"{'cdxml/' + name:22} {'identical' if same else 'DIFFERS or missing'}")
            if not same and args.review:
                (args.review / "cdxml").mkdir(parents=True, exist_ok=True)
                (args.review / "cdxml" / f"{name}.cdxml").write_text(text)
    return 0


if __name__ == "__main__":
    sys.exit(main())
