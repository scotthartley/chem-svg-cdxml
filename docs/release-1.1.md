# 1.1 release plan

Started 2026-12-09, from 1.0.3. Items marked **[decide]** need the user's call before work starts.
1.1 keeps the 1.0 promises (docs/release-1.0.md, "What 1.0 promises"): new keys only, nothing
renamed or removed, and a new feature fills its feature-matrix row with no `?` cells.

Each feature follows the 1.0 path: reference → `measure_refs.py` method → style-spec section →
preset keys → schema section → feature-matrix row → gallery case (approved) → CDXML gate passed
(ChemDraw re-save) → SKILL.md Features row → CHANGELOG line.

## Features (user, 2026-12-09)

| # | Feature | Reference needed | Notes |
|---|---|---|---|
| F1 | **Hapticity (η², η³, η⁵, η⁶ complexes)** | η²-alkene, η³-allyl, η⁵-Cp (ferrocene, CpM half-sandwich), η⁶-arene (Cr(CO)₃) drawn in ChemDraw: its multicenter attachment node and the bond to it | Inbox 2026-12-07 (Tsuji–Trost: no η³-allyl or η²-alkene Pd). Spec sketch: `haptic: [{metal: 7, atoms: [1, 2, 3]}]`. Needs a layout rule for the metal relative to the π face, and bookkeeping (valence of the bound carbons). Use case below ("F1 notes") |
| F2 | **Interacting catalytic cycles** (Sonogashira Pd + Cu, dual photoredox: photocatalyst + Ni or organocatalyst) | Probably none (arcs measured, §15.1); positions hand-placed | Two circles side by side or stacked, linked by a shared species or an exchange arrow (transmetalation, SET). `tests/specs/sonogashira_cycle` is the single-cycle version |
| F3 | **Bridged bicyclic templates** | ChemDraw drawings of norbornane, bicyclo[2.2.2]octane, [3.2.1], [3.3.1], tropane, camphor, quinuclidine, in perspective | release-1.0.md "After 1.0": CoordGen scrambles most cages; validate now points to a molfile. Templates as for chairs (`templates/`, front bonds), matched by substructure |
| F4 | **Polymers with several polymeric segments** (crosslinked chains, graft and nested brackets, a polymer repeat unit inside a larger one) | polymer_x1.0 covers one bracket; nested and crosslinked brackets need a new reference | Bracket bookkeeping for brackets inside brackets and for a bond shared by two chains |

### F1 notes: the use case (inbox 2026-12-07, moved here 2026-12-09)

A Tsuji–Trost cycle (`output/tsuji_trost_cycle/spec.yaml` in struct_svg_gen) needed:

- the η³-allyl Pd(II) cation, the cycle's key intermediate;
- the η²-alkene Pd(0) complexes before oxidative addition and after the nucleophile attacks.

Neither can be drawn in 1.0: there is no haptic bond and no drawing of a delocalized allyl. Dashed
partial bonds, which could stand in for the allyl, are refused in a `cycle:` (C3). The session drew
the σ-allyl (η¹) form, wrote "(η³-allyl)" in the step label and left the η² complexes out. Its
spec for the cation:

    cation: {smiles: "[*:1]/C=C/C[Pd+](<-PPh3...)<-PPh3...", abbreviate: [PPh3], align: false, orientation: {rotate: 30}}

Done when the Tsuji–Trost cycle can be drawn with its η³ and η² species (a gallery case, approved).
That needs C3 too, or an η³ drawing that isn't a transition state. The stub P–Pd bond the same
cation showed at `rotate: 0` was a layout bug, fixed 2026-12-09 (references/lessons.md).

## Candidates **[decide]**

### From use sessions (inbox and "After 1.0")

- **C1. Coordination geometry.** Inbox 2026-12-07: the amine donor's valence error (fixed
  2026-12-09: a composed donor label keeps its dative bond) and the stub bonds on three-coordinate
  Pd (fixed 2026-12-09, auto rotation) are done. Left: three-coordinate Pd is drawn trigonal
  (120°), where the session wanted a T (90°, by hand-written molfile). Geometry templates (T-shaped,
  square planar, tetrahedral, trigonal bipyramidal, octahedral) would go with F1 and F2.
- **C2. Lewis structures beside each other or in a scheme** (✗ in 1.0). Inbox 2026-12-07: side by
  side, the gap reads smaller than the H spacing inside them, and the atom rows don't line up.
- **C3. Transition states in a cycle or mechanism** (✗ in 1.0). The Tsuji–Trost session (F1 notes) wanted
  partial bonds in a cycle.
- **C4. Cycle step labels on more than one line** (list form, as `above` / `below`).
- **C5. Probe version in generated presets**, with a warning when a preset predates a specimen
  (the open half of the 1.0 "users' own styles" item).

Not features, for the next inbox triage: cycle alignment turns a shared proline unit over
(inbox 2026-12-07).

### Standing refusals that could be lifted

- **C6. Fused and spiro chairs** (decalins, steroids) and **boats**. Needs a chair_x* follow-up reference.
- **C7. Internal CH₂ / CH labels and condensed text labels** (CH₃Cl). Style-spec Open 8: needs a reference.
- **C8. Aromatic circles.** Small; needs a reference for the circle's inset.

### New depictions

- **C9. Newman, Fischer and Haworth projections.** Common in teaching (conformations, sugars,
  amino acids). Each is a template family, like chairs.
- **C10. Atom annotations:** R/S descriptors, atom numbering, NMR shift labels, as small text at
  an atom (the charge digits' ranked spots).
- **C11. Foldamer templates** (design.md §10 "Later").

### Infrastructure

- **C12. Presets for other journals** (RSC, Wiley, Elsevier) from the style probe: only re-saves,
  no new code.
- **C13. M5 round r5** on the 1.1 RC: r4's prompts plus new ones for each 1.1 feature.

Probably not for 1.1: reaction-coordinate energy diagrams and MO diagrams (not structures; a
plotting tool does them better), CDXML import into a spec (large).
