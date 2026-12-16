# Feature combinations

Which species features work in which contexts. A feature that isn't allowed raises a schema
error that names it: it never draws something wrong without telling you. Keys and details:
`references/scheme-schema.md`.

**✓** = covered by an example or gallery case (named: `examples/mN/<name>_x1.0.yaml`, or a
`tests/specs/` spec). **✗** = refused with an error. Every cell is one or the other (closed
2026-12-01, docs/release-1.0.md B1).

| Feature | Single species | Scheme step | Mechanism (curved arrows) | Resonance | Cycle |
|---|---|---|---|---|---|
| `abbreviate` | ✓ m1_abbrev, m1_abbrev2 | ✓ m2_sequence | ✓ m4_carbene (Ph) | ✓ m4_resonance (NO₂) | ✓ m6_suzuki_cycle (PMe₃) |
| `labels` (X, R, L, dppf) | ✓ m1_abbrev2 | ✓ m2_rows (R, X) | ✓ tests/specs/phenol_x_abstraction | ✓ m3_bf3 (R, R′) | ✓ tests/specs/sonogashira_cycle, m6_atrp_cycle (L) |
| `charges.circled` | ✓ m1_charges | ✓ m2_rows | ✓ m3_silver_sn1 | ✓ m3_bf3, m4_resonance_display | ✓ m6_dmap_cycle |
| `charge_labels` | ✓ m1_charges | ✓ m2_rows (Mn) | ✓ m3_silver_sn1 (Ag; display only: the bookkeeping uses the SMILES charge) | ✓ m4_resonance_display (Ag) | ✓ m6_atrp_cycle (Cu) |
| `lewis` | ✓ m1_lewis, m1_lewis_lines, m1_lewis_geometry, m1_lewis_geometry_lines, m1_lewis_interhalogens | ✗ | ✗ | ✗ | ✗ |
| `chair` | ✓ m1_chair, m1_chair_2 (fused, spiro, boat) | ✓ m2_rows | ✓ m3_e2_chair | ✗ (a chair aligns to nothing) | ✓ m6_dmap_cycle (tails) |
| `bicyclic` (bridged cages, automatic) | ✓ m1_bicyclic (perspective, flat) | ✓ tests/specs/bicyclic_step | ✓ tests/specs/bicyclic_mech | ✓ tests/specs/bicyclic_resonance | ✓ tests/specs/bicyclic_cycle |
| `axial` (atropisomers) | ✓ m1_atrop (BINOL, BINAP, a phosphoric acid, two axes) | ✓ tests/specs/atrop_step | ✓ tests/specs/atrop_mech | ✓ tests/specs/atrop_resonance | ✓ tests/specs/atrop_cycle |
| `polymer` | ✓ m7_polymers, m7_raft | ✓ m7_scheme; m2_rows (`new_row`) | ✗ (`chain_ends` on a SMILES species instead: ✓ m7_propagation) | ✗ (a polymer aligns to nothing) | ✓ m6_atrp_cycle |
| `polymer` `repeats` (nested, graft), `crosslink` | ✓ m7_polymers_2 (nested PEG, graft, crosslinked chains) | ✓ tests/specs/polymer_2_step | ✗ (as `polymer`) | ✗ (as `polymer`) | ✓ tests/specs/polymer_2_cycle (graft) |
| `kekule` | ✓ m1_kekule | ✓ m2_rows | ✓ tests/specs/phenol_x_abstraction | ✓ m4_carbene | ✓ m6_dmap_cycle |
| `molfile` | ✓ m1_set (gallery: the templates) | ✓ m2_scheme_basic, m4_wrap | ✓ m3_bf3 | ✓ m3_bf3 | ✓ m6_sensitizer_cycle |
| `triplet` / carbenes | ✓ m1_carbenes | ✓ m4_carbene | ✓ m4_carbene | ✓ m4_carbene | ✓ m6_sensitizer_cycle (tail) |
| `salt` (after the structure, or `{atom}` in a label) | ✓ m1_salts | ✓ m2_salt | ✓ m3_bf3 (BF₃·OEt₂) | ✓ m4_resonance_display | ✓ m6_dmap_cycle (Et₃N·HOAc) |
| `formula` (checked, never drawn) | ✓ m1_salts | ✓ m2_salt | ✓ m3_silver_sn1 | ✓ m4_resonance | ✓ m6_dmap_cycle |
| `highlight` (and a curved arrow's `color`) | ✓ m1_highlight, m1_highlight_labels | ✓ tests/test_highlight (test_scheme_step) | ✓ m3_highlight | ✓ tests/test_highlight (m4_resonance + highlight) | ✓ tests/test_highlight (m6_fueled_cycle, mapped) |
| `transition_state` (partial / H-bonds, δ, [ ]‡) | ✓ tests/test_ts.py (δ+ on a carbon) | ✓ m2_ts_sn2, m2_ts_e2, m1_hbond | ✗ (no electron bookkeeping through partial bonds: draw it between plain steps) | ✗ (not a molecule) | ✗ (a cycle's species are intermediates) |
| `bracket` ([ ]ⁿ± ions) | ✓ m1_bracket_charge, m1_bracket_lewis | ✓ m2_bracket | ✓ tests/test_bracket_charge (m3_sn2, HO⁻ and Br⁻ bracketed) | ✗ (contributors already sit in the resonance brackets) | ✓ tests/test_bracket_charge (m6_enamine_cycle's iminium) |
| `show_h` (an atom's H's drawn) | ✓ m1_show_h (chair, highlight) | ✓ tests/test_layout_edits (scheme) | ✓ m3_sn2_inversion | ✓ tests/test_layout_edits (σ complex) | ✓ tests/test_layout_edits (proline) |
| `haptic` (η², η³, η⁵, η⁶) | ✓ m1_haptic | ✓ tests/specs/haptic_step | ✗ (no electron bookkeeping through η bonds: draw it in a plain step) | ✗ (not a resonance contributor) | ✓ m6_tsuji_trost_cycle |
| `aromatic_circles` | ✓ m1_aromatic | ✓ tests/specs/haptic_step | ✗ (curved arrows move the double bonds a circle hides) | ✗ (contributors need their double bonds) | ✓ tests/test_haptic (m6_suzuki_cycle with circles) |
| `coordination` (linear to octahedral, chelates) | ✓ m1_coordination | ✓ tests/specs/coordination_step | ✓ tests/specs/coordination_mech | ✗ (contributors are drawn in each other's frame; a complex has its own layout) | ✓ tests/specs/coordination_cycle |
| `flip_about` | ✓ tests/test_layout_edits | ✓ tests/test_layout_edits (aligned product) | ✓ tests/test_layout_edits (in context) | ✓ tests/test_layout_edits (in context) | ✓ tests/test_layout_edits (in context) |
| `wedge_on` | ✓ tests/test_layout_edits (penicillin) | ✓ tests/test_layout_edits (the mechanism's step) | ✓ tests/test_layout_edits (in context) | ✓ tests/test_layout_edits (in context) | ✓ tests/test_layout_edits (in context) |
| `arrow_type: equilibrium` | n/a | ✓ m2_equilibrium | ✓ m3_proton_transfer, m4_perkin | ✗ (↔ only) | ✓ m6_enamine_cycle |
| `arrow_type: retro` / `no_reaction` / `no_reaction_hash` | n/a | ✓ m2_retro | ✗ (no curved arrows on ⇒ or a failed step) | ✗ (↔ only) | ✗ (no arc form) |
| `loop` (propagation loop) | ✓ tests/specs/loop_species (right, counterclockwise) | ✓ m7_raft_main | ✗ (the loop stands for steps curved arrows would draw) | ✗ (a contributor is no species of its own) | ✓ tests/specs/loop_cycle (a tail species) |
| cycle `branches` (off-cycle chains) | n/a | n/a | ✗ (no curved arrows on a branch step) | n/a | ✓ m6_heck_precat_cycle (entry chain, equilibrium exit at an `angle`), tests/specs/cycles_branch (`cycles:`) |

Interacting cycles (`cycles:`) are the Cycle column: each cycle is laid out as a single one, so a
feature works there as it does in a `cycle:` (covered: m6_sonogashira_cycles: `labels`, `@SP`
square-planar Pd, tail species with text; m6_photoredox_cycles: `abbreviate`, text `labels` with a
`^` charge, a species on tails of both cycles).

`highlight` works on every species kind, so it has no exclusions: an abbreviation (by its own atom's
map; a map inside one is an error), `lewis` (m1_highlight_labels), `chair` and `polymer`
(tests/test_highlight).

## Exclusions on one species

- `lewis`: SMILES only; not with `kekule`, `abbreviate`, `show_carbons` or `show_lone_pairs`
  (the last two are implied); `orientation.rotate` a multiple of 90.
- `chair`: SMILES only; not with `lewis`, `molfile` or `orientation`. One ring, or a fused or spiro pair (six with six, or a spiro five); no hydrindane, bridged rings or three fused rings. `boat` not with `flip`, `axial`, `equatorial` or `rings`.
- `bicyclic` (automatic on a [2.2.1], [2.2.2], [3.2.1] or [3.3.1] cage): SMILES only (a molfile keeps its layout); not with `orientation.rotate` or `flip_v`; `flat` only for [2.2.1] and [2.2.2], and not with substituents on the bridge inside the hexagon.
- `polymer`: not with `kekule`, `orientation`, `lewis`, `chair` or `align_to`; it aligns to nothing.
- `salt`: not with `lewis`, `chair` or `polymer`; `{atom}` needs an uncharged labeled atom whose label
  runs horizontally (not a centered label or a ring NH with its H above / below).
- `kekule`: the pairs must give every aromatic ring its double bonds (an unmapped phenyl beside a
  mapped ring: write it `C1=CC=CC=C1`).
- `formula`: not on a species with generic atoms (`*`, R groups, a `labels:` atom), nor on a random
  or block copolymer (a homopolymer's is its repeat unit's).
- `transition_state`: SMILES only; not with `molfile`, `polymer`, `lewis`, `chair`, `chain_ends`, `salt`,
  `align_to` or `triplet`; aligns to nothing (a product after it aligns to the species before it); a
  δ label and `charge_labels` or a formal charge not on the same atom.
- `bracket`: not with `transition_state`, `polymer` or `salt`; not on a resonance contributor.
- `flip_about`: not with `lewis`, `chair` or `polymer`.
- `wedge_on`: not with `lewis`.
- `show_h`: not with `lewis` (it draws every H already), `polymer` (write the H in the unit's SMILES) or
  `molfile` (draw the H atom in the molfile). A highlighted atom colours its shown H's.
- `haptic`: SMILES only; not with `lewis`, `chair`, `polymer`, `transition_state` or `align_to`; each ligand its
  own SMILES fragment, one group per ligand, at most two rings per metal; `orientation.rotate` not with a ring.
- `aromatic_circles`: SMILES only; not with `lewis`, `chair`, `polymer` or `transition_state`.
- `coordination`: SMILES only; not with `lewis`, `chair`, `polymer`, `transition_state`, `haptic` or `align_to`; every metal bond listed in slot order; chelates on cis slots only, at most two donors per ligand, no bridging ligands.
- `axial`: SMILES only; not with `lewis`, `chair`, `polymer`, `transition_state`, `haptic`, `aromatic_circles` or `coordination`; each axis a single bond between two aryl ring atoms whose two ortho atoms differ, each axis atom in one axis only.
- `cycle`: at least 2 steps (two: an activation / deactivation pair, species at 12 and 6 o'clock).
- `cycles`: at least 2 cycles, each a `cycle:` without `start_at`; every species on one circle only; the
  `links` meshes join every cycle in a chain or tree, one mesh per step.

## Adding a feature

Fill in its row: try it in each context, then either cover the combination with an example or
gallery case (✓) or refuse it with a schema error (✗). No cell stays untried.
