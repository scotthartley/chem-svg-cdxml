# Backlog

Work considered and not scheduled for a release. A release plan takes an item from here
(docs/release-1.1.md is the current one); new ideas from use sessions and triage go here until then.
Each item keeps its 1.1 candidate number (C*n*) for reference.

## Deferred from the 1.1 plan (user, 2026-12-11)

### From use sessions

- **C2. Lewis structures beside each other or in a scheme** (✗ in 1.0). Inbox 2026-12-07: side by
  side, the gap reads smaller than the H spacing inside them, and the atom rows don't line up.
- **C3. Transition states in a cycle or mechanism** (✗ in 1.0). The Tsuji–Trost session
  (release-1.1.md, F1 notes) wanted partial bonds in a cycle.

- **From M5 r7** (docs/lessons.md 2026-12-18):
  - Isotope mass numbers ([18O] drawn as ¹⁸O): needs a ChemDraw reference for the superscript's place.
  - A perspective cage with a fused ring (Diels–Alder adducts get the flat view now); needs a reference.
  - Bent metallocenes (Cp₂TiCl₂: Cp labels are the fallback); `lewis` species in resonance (azide);
    square-planar XeF₄ as a flat cross; a carbon flattening in a TS with one partial bond (SN1).
  - A mapped polymer head `*` (`[*:1]` is not counted as a head), so `bond_lengths` can stretch it.
  - Layout: S-shaped or cramped default curved arrows (bromonium's Br⁻ → C, the Diels–Alder third arrow,
    SN1's proton transfer, Fischer's step 3); `long_bonds: auto` leaving Rh–PPh₃ stubs; PPh₃ / Ph₃P on
    vertical slots read differently between octahedral and TBP; an η² alkene on a hash slot overlaps the metal
    label; the PS-*b*-PMMA junction bond comes out long and slanted.

### Standing refusals that could be lifted

- **C20. Several crosslinks** (inbox 2026-12-18, MA-*b*-EA with 2 MBAm): `crosslink` joins two chains by
  one bond. Two or more bonds between the same chains, or a third chain, need a layout rule for where the
  links go along the chains and for the brackets between them.

- **C7. Internal CH₂ / CH labels and condensed text labels** (CH₃Cl). Style-spec Open 8: needs a reference.

### New depictions

- **C9. Newman, Fischer and Haworth projections.** Common in teaching (conformations, sugars,
  amino acids). Each is a template family, like chairs.
- **C10. Atom annotations:** R/S descriptors, atom numbering, NMR shift labels, as small text at
  an atom (the charge digits' ranked spots). Would also carry atropisomers' Ra/Sa or P/M labels
  (release-1.1.md F5).
- **C11. Foldamer templates** (design.md §10 "Later").
- **C15. More coordination shapes** (user, 2026-12-14): square pyramidal, seesaw, and higher
  coordination numbers. F6 (release-1.1.md) covers linear, T, square planar, tetrahedral, trigonal
  bipyramidal and octahedral and refuses the rest; each needs a ChemDraw reference first.
- **C16. Connector arrows between interacting cycles** (user, 2026-12-14). F2 (release-1.1.md) links
  cycles by meshes only; a species made in one cycle and used in another is drawn twice, as a tail
  of each. A connector (one arrow from a step of one cycle to a step of another, carrying text or a
  species) was built and dropped: a cubic Bézier with the reaction head on its chord, written as a
  CDXML `<curve>` with the head's sizes (git history: commit 2b106f2, cycles.py `_connector`). Needs
  a real use case and a gallery case; the `<curve>` with a reaction head has not been through the gate.

### Infrastructure

- **C12. Presets for other journals** (RSC, Wiley, Elsevier) from the style probe: only re-saves,
  no new code.
- **C13. M5 benchmark round r5** on a release candidate: r4's prompts plus new ones for each new
  feature.

## Carried over from release-1.0.md "After 1.0"

- **A short vertical bond into an "I" label** (D3, chat heck_cycle): Pd–I drawn vertically, the
  clipped bond and the letter I read as two strokes. ChemDraw's clip gives the same; a workaround
  would be a layout choice (prefer I horizontal), not a geometry fix.

(The other "After 1.0" items are in the 1.1 plan: users' own styles → F7, bridged rings → F3.)

## Probably never

Reaction-coordinate energy diagrams and MO diagrams (not structures; a plotting tool does them
better); CDXML import into a spec (large).
