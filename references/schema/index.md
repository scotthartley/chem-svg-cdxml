# Spec schema

A spec is one YAML file. `scripts/validate.py` checks it; unknown keys are errors. Each file
here covers one feature and stands alone: read only the ones the drawing needs.

| File | Covers |
|---|---|
| `schemes.md` | Species in a row, plus signs, reaction arrows (→, ⇌, ⇒, no reaction), conditions text, numbers, abbreviations, generic atoms (`labels:`), alignment, omitted products |
| `mechanisms.md` | Curved arrows, map numbers, electron bookkeeping, `--suggest` / `--maps`, arrow overrides |
| `rows.md` | Resonance, repeated species, `new_row`, row labels, row wrapping, wrapped conditions |
| `cycles.md` | Catalytic cycles, off-cycle branches, interacting cycles (`cycles:` + `links:`) |
| `captions.md` | Compound numbers and captions under species (`numbers`, `captions`), in every kind of spec |
| `species.md` | Every per-species key; species side by side; metal complexes (dative bonds, `@SP`); layout fixes; drawn conventions |
| `salt.md` | Salts and solvates (amine·HCl) |
| `bracket.md` | Bracketed ions ([NH4]⁺, [SO4]²⁻) |
| `formula.md` | The molecular formula check; the R/S and E/Z readback |
| `highlight.md` | Coloured atoms, bonds and curved arrows |
| `transition-state.md` | [ ]‡ with partial bonds, hydrogen bonds, δ± |
| `haptic.md` | η² … η⁶ complexes, aromatic circles |
| `coordination.md` | Square planar … octahedral, cis / trans, Δ / Λ, chelates |
| `long-bonds.md` | Crowded bonds between labels drawn 1.25× or 1.5× long (`long_bonds`) |
| `polymer.md` | Repeat units, copolymers, end groups, chain ends, nested repeats, grafts, crosslinks |
| `chair.md` | Chairs, fused and spiro pairs, the boat |
| `bicyclic.md` | Bridged bicyclic cages; other bridged systems as molfiles |
| `atropisomers.md` | Biaryl axial chirality (`axial`) |
| `lewis.md` | Lewis structures |

Which features combine, with a shipped example of each: `references/feature-matrix.md`.

## Compatibility

This is schema 1, read by every chem-svg-cdxml 1.x. A spec that validates on 1.0 validates on
every 1.x and draws the same, except for style values corrected against a ChemDraw measurement
(noted in the changelog). 1.x may add keys and add errors for combinations that drew wrongly; it
won't rename or remove a key.

| Key | Type | Meaning |
|---|---|---|
| `schema` | whole number ≥ 1 (default 1) | The schema the spec is written for, at the top level of any spec. A higher number than this version reads is an error that says to upgrade. |

A deprecated key (none in schema 1 so far) still works: `validate.py` prints
`deprecated: <old> → use <new>`. Giving both the old and the new key is an error. Update the spec
when you see one.

## SVG groups

Every drawn item is a named `<g>` (an editor layer):

- **Species:** `species-<name>`, with `-bonds`, `-labels`, `-charges`, `-lone-pairs`, `-radicals`;
  Lewis structures add `-bonding-pairs` (shared) or `-bond-electrons` (assigned) and have no `-bonds`.
- **Schemes:** `plus-<i>`, `arrow-step-<n>`, `conditions-step-<n>` (with `-above`, `-below`),
  `numbers` (with `number-<name>`), `captions` (with `caption-<name>`).
- **Mechanisms:** `curved-arrows-step-<n>` with `curved-arrow-step-<n>-<index>` (a stroked path and a head).
- **Rows and resonance:** `row-<r>` (several rows only), `bracket-step-<n>` (`-left`, `-right`),
  `resonance-arrow-step-<n>-<k>`, `numbers-row-<r>` and `captions-row-<r>` (several rows; else `numbers`, `captions`), `row-label-<r>`.
- **Cycles:** `cycle-arc-<n>`, `cycle-in-<n>-<i>`, `cycle-out-<n>-<i>`, `cycle-label-<n>`,
  `cycle-center`, `cycle-plus-<i>`, `cycle-branch-<b>-<i>` (branch b's step i). With `cycles:`,
  each cycle is `cycle-<name>`, holding its species and its own groups prefixed `cycle-<name>-`
  (`cycle-pd-arc-<n>`).
