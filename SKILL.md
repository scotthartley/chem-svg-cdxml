---
name: chem-svg-cdxml
description: Draw chemical structures, Lewis structures, reaction schemes, and arrow-pushing mechanisms in the ChemDraw ACS Document 1996 style as editable SVG or CDXML, with a PNG preview Claude inspects before delivering. Use when the user asks to draw a molecule, a Lewis structure, a reaction scheme, a mechanism with curved arrows, resonance structures, polymers (repeat-unit brackets, copolymers), or a catalytic cycle.
---

# chem-svg-cdxml

`<skill>` is `${CLAUDE_PLUGIN_ROOT}`, this plugin's folder (if that is not an absolute path, the folder
holding this SKILL.md). Never write inside it: specs and renders go in the user's project.
Run every command as `UV_PROJECT_ENVIRONMENT=${CLAUDE_PLUGIN_DATA}/venv uv run --frozen --no-dev --project <skill> python <skill>/scripts/<script> ...`.
The first command after an install or update takes a minute or two while uv installs the packages (RDKit).
If `uv` is missing, stop and ask the user to install it (https://docs.astral.sh/uv/); do not draw the
structure another way. If the Read tool refuses `<skill>` files, read them with `cat` / `sed`.

## Workflow

1. **Write a spec** (YAML). The core is below; for each feature the request needs, read its file
   in `references/schema/` first (table under "Features"). Steps, arrows, conditions: `schema/schemes.md`.
   ```yaml
   preset: acs1996          # or acs1996_x0.8, acs1996_x0.6, or any in presets/
   species:
     ester:   {smiles: "COC(=O)c1ccc(O)cc1", abbreviate: [OMe], orientation: {rotate: 120}}
     ether:   {smiles: "COC(=O)c1ccc(OCc2ccccc2)cc1", abbreviate: [OMe, OBn]}
     alcohol: {smiles: "OCc1ccc(OCc2ccccc2)cc1", abbreviate: [OBn]}
   steps:
     - {from: ester, to: ether, above: "BnBr, K2CO3", below: "acetone, reflux"}
     - {to: alcohol, above: LiAlH4, below: "THF, 0 °C"}
   numbers: {ester: 1, ether: 2, alcohol: 3}
   ```
   - Use only the conditions the user gave. A reagent named in the request (BnBr) goes over
     the arrow unless the user wants it drawn and numbered.
   - Conditions text: digits after a letter or `)` become subscripts (K2CO3, Pd(PPh3)4);
     a trailing `+`/`−` is a superscript (H3O+; `−` is U+2212, `Br-` is an error); `*n*-BuLi` is italic (hν always is), `**3**` bold; `\` escapes.
     Several lines: `above: [line1, line2]`; numbered stages: `stages: ["*n*-BuLi, THF, −78 °C", "H3O+"]`.
   - Products are aligned to the species they come from. Orient only the first species of each
     sequence (and separate reactants) with `orientation: {rotate: …, flip_h: …}` (degrees counter-clockwise
     on screen); to orient a product as well, give it `align: false` with its `orientation`.
   - Without `steps`, the species are drawn side by side (`schema/species.md`).
2. **Validate:** `scripts/validate.py spec.yaml`. Fix the spec until it prints OK (schema,
   RDKit chemistry, abbreviations, electron bookkeeping, overlaps, curved arrows crossing
   bonds or labels, dots on bonds, conditions wider than their arrow). Compare each printed
   `formula: <name>: …` with the compound named; to pin it, add `formula: C9H8O4` to the species.
   Check `stereo: <name>: C2 R, …` against the name's descriptors (`?`: not set in the SMILES).
   A `warning: preset … is older` line: tell the user their style needs rebuilding (README).
3. **Render:** `scripts/render.py spec.yaml --out DIR [--crops] [--maps]` writes `spec.svg`,
   `spec.png` (4 px/pt; `--px-per-pt 10` for close inspection) and `spec.cdxml`; `--crops` adds
   close-ups of arrows, charged labels and bracket corners.
4. **Inspect** the PNG (and crops): orientation of the first species, label sides, double-bond
   sides, wedges, charges, conditions centered on their arrows, numbers on one line; for
   mechanisms, that each arrow leaves its lone pair or bond and points at its target.
5. **Adjust** the spec only (orientation, abbreviations, line breaks, `align`, `overrides`,
   `flip_about` for a group turned over, `wedge_on` for the wedged bond, `show_h` for a
   stereocenter's H), never the SVG. At most
   3 tries per curved arrow and 5 render rounds overall; then deliver and report what is left.
6. **Deliver** `.svg` (editable text, named groups; `--affinity` writes for Affinity: separate
   arrowhead shapes, bold/italic face names), `.yaml`, `.png`, and `.cdxml` for ChemDraw (every spec
   kind; `--no-cdxml` skips it). Report stderr warnings (fallback font; `warning: no CDXML:` means
   that spec has no `.cdxml`).

## Features

Read the feature's file in `references/schema/` before using it (each stands alone, with a
shipped example spec, a good starting point). Which features combine, and which raise an error:
`references/feature-matrix.md`.

| Need | Key (minimal form) | File |
|---|---|---|
| Abbreviated groups (OTf, Boc, *t*-Bu, TBS, …) | `abbreviate: [OTf, t-Bu]`; own groups under `abbreviations:` | `schema/schemes.md` |
| Generic atoms, ligand text (X, R, L, Lₙ, dppf) | stand-in atom `[Cl:9]` / `[*:1]` + top-level `labels: {9: X}` | `schema/schemes.md` |
| Reversible step; retrosynthesis ⇒; no reaction (→ with × or //) | `arrow_type: equilibrium` (`_products` / `_reactants`) \| `retro` \| `no_reaction` \| `no_reaction_hash` | `schema/schemes.md` |
| CH₃ labels (H₂C=CH₂), Kekulé form, molfile input | `show_carbons: terminal`, `kekule:`, `molfile:` | `schema/species.md` |
| Charges (circled, custom text, oxidation states) | `charges: {circled: true}`, `charge_labels: {1: "2+"}` | `schema/species.md` |
| Which bond carries a wedge; a stereocenter's H drawn | `wedge_on: ["1-2"]`, `show_h: [1]` | `schema/species.md` |
| Metal complexes (dative bonds, cis / trans with `@SP`) | `P(C)(C)C->[Pd]`, `[Pt@SP2]` | `schema/species.md` |
| Salt, solvate (amine·HCl, NH2·HCl) | free-base SMILES + `salt: HCl` \| `{atom: 1, text: HCl}` | `schema/salt.md` |
| Bracketed ion [NH4]⁺, [SO4]²⁻ (net charge at ']') | `bracket: true` \| `{charge: "3+", atom_charges: true}` | `schema/bracket.md` |
| Formula and stereo check | `formula: C9H8O4` | `schema/formula.md` |
| Coloured atoms, bonds, curved arrows | `highlight: {atoms: [1], bonds: ["1-2"], color: blue}`; arrow `color:` | `schema/highlight.md` |
| Lewis structure (every atom labeled, VSEPR shapes) | `lewis: true` \| `{bonds: lines}` \| `{electrons: formal_charge}` \| `{shapes: {1: bent}}` | `schema/lewis.md` |
| Chair conformer (fused, spiro pair; boat) | `chair: true` \| `{flip: true}` \| `{axial: [maps]}` \| `{boat: true}` | `schema/chair.md` |
| Bridged bicyclic cage in perspective (camphor, tropane, quinuclidine); other bridged rings | automatic; `bicyclic: flat` \| `false`; a molfile with `front:` | `schema/bicyclic.md` |
| Atropisomer (BINOL, BINAP, biaryls: Ra / Sa) | `axial: [{axis: "1-2", config: Ra}]` (axis atoms' maps; `ortho: anti`) | `schema/atropisomers.md` |
| Polymer, copolymer; nested repeat, graft, crosslink; chain end; propagation loop | `polymer: {units: ["*CC(*)c1ccccc1"], start, end, kind, ratio, crosslink}`; `chain_ends:`; `loop:`; `coefficients: {styrene: n}` | `schema/polymer.md` |
| η², η³, η⁵, η⁶ complexes (ferrocene, allyl Pd); aromatic circles | `haptic: [{metal: 11, atoms: [1, 2]}]` \| `[{metal: 11, ring: 1}]`; `aromatic_circles: true` | `schema/haptic.md` |
| Coordination geometry (square planar, tetrahedral, octahedral; cis / trans, Δ / Λ; an η² alkene on a slot) | `coordination: [{metal: 1, shape: octahedral, ligands: [2, 3, 4, 5, 6, 7]}]` (slot order) | `schema/coordination.md` |
| Crowded bonds between labels (Cu–NH₃, Pd–Cl) drawn longer | automatic; `long_bonds: off` \| `1.25` \| `1.5` | `schema/long-bonds.md` |
| Transition state [ ]‡ (partial, H-bonds, δ±) | `transition_state: {partial: ["1-2"], hbond: [...], partial_charges: {1: "-"}}` | `schema/transition-state.md` |
| Captions under species ("(*R*a)", a yield, "from **3**"), numbers without steps | `captions: {name: "(*R*_a)"}` \| `[line 1, line 2]` | `schema/captions.md` |
| Curved arrows; lone pairs shown; carbenes | `arrows:` on a step; `show_lone_pairs: [1]`; `triplet: [1]` | `schema/mechanisms.md` |
| Resonance, repeated species, more rows; row labels ("Initiation") | `resonance:`, `new_row: true`; `label:` on a row's first step | `schema/rows.md` |
| Catalytic cycle; step labels on several lines; off-cycle branch; interacting cycles | `cycle:` in place of `steps:`; `label: [line 1, line 2]`; `cycle.branches:`; `cycles:` + `links:` | `schema/cycles.md` |

## Mechanisms (curved arrows)

Minimal spec (SN2), endpoints, bookkeeping and overrides: `references/schema/mechanisms.md`.
A worked example from a request, and common mistakes: `references/workflow.md`.
1. Write the steps in words (who attacks what, what leaves).
2. Assign map numbers once, in a table, to every atom an arrow touches (`[O-:1]`); keep them
   for the whole scheme. Map each H that moves as an atom (`[H:4][CH2:3]…`). Writing one of a
   carbon's H's as an atom draws all of them as bonds, so write only the H that moves.
3. Write the reactants and each step's arrows (drawn on the step's reactants): from `lp(n)`,
   `bond(a-b)` / `bond(a=b)`, `electron(n)`; to `atom(n)` or `between(a,b)`; `type: fishhook` for one electron.
4. Write rough products, run `validate.py --suggest`, and paste the `suggested:` lines. Every
   step's arrows must turn its reactants into its products exactly (charges, radicals, bond
   orders, H moved); the validator's message names the arrow and the atom.
5. **Account for every product:** a later step's added reactants sit over its arrow by themselves;
   on the first or a `new_row` step, an acid/base that only moves a proton goes `over:` (its
   conjugate and the one regenerated last are `omit:`ted, without text); omit other products the
   next step doesn't use, noting a loss that matters on the arrow (`above: "−H2O"`; never a
   loss below ⇌). Why: `references/workflow.md` ("A product that disappears").
6. Render with `--maps` (map numbers beside the atoms, preview only): it shows which end of
   each species faces its partner.
7. Orient, render, inspect. `render.py` prints each arrow's default `bow`; if an arrow crosses
   something, try `overrides: {arrows: [{step: 1, index: 0, bow: right}]}` (then `tail_side`,
   `approach`, `bulge`), or turn a species or swap the reactants (`from: [b, a]`).

Resonance (`- resonance: [a, b, c]` as a step, one arrow list per contributor) and a species
named again (drawn again as a copy): `references/schema/rows.md`.

## Known limits (raise errors rather than guess)

- Each feature's file lists what it won't combine with; which work in schemes, mechanisms,
  resonance and cycles: `references/feature-matrix.md`. `validate.py` names any refused combination.
- Explicit CH₂/CH labels on internal carbons; condensed labels that aren't abbreviations (CH₃Cl as text).
- Bridged systems other than [2.2.1], [2.2.2], [3.2.1], [3.3.1] cages (morphine) come out scrambled: use a molfile (`references/schema/bicyclic.md`).

## Rules

- Never edit `<skill>` files; everything a drawing needs goes in the spec.
- Keep the user's preset (default acs1996), even when rows wrap; raise `layout.width` only on request.
- If the drawing needed a workaround or something is left undone, say so in a sentence in the reply.
- Validation proves internal consistency, not mechanistic correctness. Say so for
  research-level mechanisms.
