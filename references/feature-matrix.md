# Feature combinations

Which species features work in which contexts. A feature that isn't allowed raises a schema
error that names it: it never draws something wrong without telling you. Keys, details and the
keys each feature can't be combined with: `references/schema/`.

**✓** = works; a name after it is a shipped example spec (`examples/mN/<name>_x1.0.yaml`).
**✗** = refused with an error.

| Feature | Single species | Scheme step | Mechanism (curved arrows) | Resonance | Cycle |
|---|---|---|---|---|---|
| `abbreviate` | ✓ m1_abbrev, m1_abbrev2 | ✓ m2_sequence | ✓ m4_carbene (Ph) | ✓ m4_resonance (NO₂) | ✓ m6_suzuki_cycle (PMe₃) |
| `labels` (X, R, L, dppf) | ✓ m1_abbrev2 | ✓ m2_rows (R, X) | ✓ | ✓ m3_bf3 (R, R′) | ✓ m6_atrp_cycle (L) |
| `charges.circled` | ✓ m1_charges | ✓ m2_rows | ✓ m3_silver_sn1 | ✓ m3_bf3, m4_resonance_display | ✓ m6_dmap_cycle |
| `charge_labels` | ✓ m1_charges | ✓ m2_rows (Mn) | ✓ m3_silver_sn1 (Ag) | ✓ m4_resonance_display (Ag) | ✓ m6_atrp_cycle (Cu) |
| `lewis` | ✓ m1_lewis, m1_lewis_lines, m1_lewis_geometry, m1_lewis_interhalogens | ✗ | ✗ | ✗ | ✗ |
| `chair` | ✓ m1_chair, m1_chair_2 (fused, spiro, boat) | ✓ m2_rows | ✓ m3_e2_chair | ✗ (a chair aligns to nothing) | ✓ m6_dmap_cycle (tails) |
| `bicyclic` (bridged cages, automatic) | ✓ m1_bicyclic (perspective, flat) | ✓ | ✓ | ✓ | ✓ |
| `axial` (atropisomers) | ✓ m1_atrop (BINOL, BINAP, a phosphoric acid, two axes) | ✓ | ✓ | ✓ | ✓ |
| `polymer` | ✓ m7_polymers, m7_raft | ✓ m7_scheme; m2_rows (`new_row`) | ✗ (`chain_ends` on a SMILES species instead: ✓ m7_propagation) | ✗ (a polymer aligns to nothing) | ✓ m6_atrp_cycle |
| `polymer` `repeats` (nested, graft), `crosslink` | ✓ m7_polymers_2 (nested PEG, graft, crosslinked chains), m7_graft_end, m7_crosslink_block (block chains) | ✓ | ✗ (as `polymer`) | ✗ (as `polymer`) | ✓ |
| `kekule` | ✓ m1_kekule | ✓ m2_rows | ✓ | ✓ m4_carbene | ✓ m6_dmap_cycle |
| `molfile` | ✓ | ✓ | ✓ m3_bf3 | ✓ m3_bf3 | ✓ m6_sensitizer_cycle |
| `triplet` / carbenes | ✓ m1_carbenes | ✓ m4_carbene | ✓ m4_carbene | ✓ m4_carbene | ✓ m6_sensitizer_cycle (tail) |
| `salt` (after the structure, or `{atom}` in a label) | ✓ m1_salts | ✓ m2_salt | ✓ m3_bf3 (BF₃·OEt₂) | ✓ m4_resonance_display | ✓ m6_dmap_cycle (Et₃N·HOAc) |
| `formula` (checked, never drawn) | ✓ m1_salts | ✓ m2_salt | ✓ m3_silver_sn1 | ✓ m4_resonance | ✓ m6_dmap_cycle |
| `highlight` (and a curved arrow's `color`) | ✓ m1_highlight, m1_highlight_labels | ✓ | ✓ m3_highlight | ✓ | ✓ |
| `transition_state` (partial / H-bonds, δ, [ ]‡) | ✓ | ✓ m2_ts_sn2, m2_ts_e2, m1_hbond | ✗ (no electron bookkeeping through partial bonds: draw it between plain steps) | ✗ (not a molecule) | ✗ (a cycle's species are intermediates) |
| `bracket` ([ ]ⁿ± ions) | ✓ m1_bracket_charge, m1_bracket_lewis | ✓ m2_bracket | ✓ | ✗ (contributors already sit in the resonance brackets) | ✓ |
| `show_h` (an atom's H's drawn) | ✓ m1_show_h (chair, highlight) | ✓ | ✓ m3_sn2_inversion | ✓ | ✓ |
| `haptic` (η², η³, η⁵, η⁶) | ✓ m1_haptic | ✓ | ✗ (no electron bookkeeping through η bonds: draw it in a plain step) | ✗ (not a resonance contributor) | ✓ m6_tsuji_trost_cycle |
| `aromatic_circles` | ✓ m1_aromatic | ✓ | ✗ (curved arrows move the double bonds a circle hides) | ✗ (contributors need their double bonds) | ✓ |
| `coordination` (linear to octahedral, chelates) | ✓ m1_coordination | ✓ | ✓ | ✗ (a complex has its own layout) | ✓ |
| `coordination` with `haptic` (an η² / η³ group on a slot) | ✓ m1_coordination (Zeise's anion, Fe(CO)₄(C₂H₄)) | ✓ | ✗ (as `haptic`) | ✗ (as both) | ✓ |
| `long_bonds` (automatic) | ✓ m1_long_bonds, m1_coordination, m1_haptic | ✓ | ✓ | ✓ | ✓ m6_heck_precat_cycle |
| `flip_about` | ✓ | ✓ | ✓ | ✓ | ✓ |
| `wedge_on` | ✓ | ✓ | ✓ | ✓ | ✓ |
| `arrow_type: equilibrium` | n/a | ✓ m2_equilibrium | ✓ m3_proton_transfer, m4_perkin | ✗ (↔ only) | ✓ m6_enamine_cycle |
| `arrow_type: retro` / `no_reaction` / `no_reaction_hash` | n/a | ✓ m2_retro | ✗ (no curved arrows on ⇒ or a failed step) | ✗ (↔ only) | ✗ (no arc form) |
| `loop` (propagation loop) | ✓ | ✓ m7_raft_main | ✗ (the loop stands for steps curved arrows would draw) | ✗ (a contributor is no species of its own) | ✓ |
| cycle `branches` (off-cycle chains) | n/a | n/a | ✗ (no curved arrows on a branch step) | n/a | ✓ m6_heck_precat_cycle |
| `captions` (and `numbers` without steps) | ✓ m1_captions | ✓ | ✓ | ✓ | ✓ (tail and branch species too); `cycles:` ✓ |
| scheme row `label` (Initiation, Propagation) | n/a | ✓ (one line or a list; a wrapped row has none) | ✓ m3_radical_chain | ✗ (a resonance step can't start a labeled row) | n/a (a cycle step's `label` is its own) |
| cycle step `label` on several lines (a list) | n/a | n/a (a scheme step's `above` / `below` take lists) | n/a (no curved arrows in a cycle) | n/a | ✓ m6_heck_precat_cycle; `cycles:` ✓ |

Interacting cycles (`cycles:`) are the Cycle column: each cycle is laid out as a single one, so a
feature works there as it does in a `cycle:` (m6_sonogashira_cycles: `labels`, `@SP` square-planar
Pd, tail species with text; m6_photoredox_cycles: `abbreviate`, text `labels` with a `^` charge, a
species on tails of both cycles).

`highlight` works on every species kind, so it has no exclusions: an abbreviation (by its own atom's
map; a map inside one is an error), `lewis` (m1_highlight_labels), `chair` and `polymer`.

## Exclusions on one species

Which keys a feature can't share a species with (`lewis` with `kekule`, `chair` with `orientation`, …)
is stated in the feature's own file; `validate.py` names any refused pair.

- `lewis`: `schema/lewis.md`
- `chair`: `schema/chair.md`
- `bicyclic` (automatic on the four cages): `schema/bicyclic.md`
- `polymer`: `schema/polymer.md`
- `salt`: `schema/salt.md`
- `kekule`: `schema/species.md`
- `formula`: `schema/formula.md`
- `transition_state`: `schema/transition-state.md`
- `bracket`: `schema/bracket.md`
- `long_bonds`: `schema/long-bonds.md`
- `flip_about`: `schema/species.md`
- `wedge_on`: `schema/species.md`
- `show_h`: `schema/species.md`
- `haptic`: `schema/haptic.md`
- `aromatic_circles`: `schema/haptic.md`
- `coordination`: `schema/coordination.md`
- `axial`: `schema/atropisomers.md`
- `cycle`: `schema/cycles.md`
- `cycles`: `schema/cycles.md`
