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
- **C4. Cycle step labels on more than one line** (list form, as `above` / `below`). D3, chat
  heck_cycle: "alkene coordination, migratory insertion" runs as one long line across the circle.
  It reads fine and collides with nothing.

### Standing refusals that could be lifted

- **C7. Internal CH₂ / CH labels and condensed text labels** (CH₃Cl). Style-spec Open 8: needs a reference.
- **C8. Aromatic circles.** Moved to 1.1 with F1 (user, 2026-12-11).

### New depictions

- **C9. Newman, Fischer and Haworth projections.** Common in teaching (conformations, sugars,
  amino acids). Each is a template family, like chairs.
- **C10. Atom annotations:** R/S descriptors, atom numbering, NMR shift labels, as small text at
  an atom (the charge digits' ranked spots). Would also carry atropisomers' Ra/Sa or P/M labels
  (release-1.1.md F5).
- **C11. Foldamer templates** (design.md §10 "Later").
- **C14. Longer bonds for crowded structures, of any kind** (user, 2026-12-14). At the ACS settings,
  bonds between atoms with two-letter labels (Pd, PPh₃, CO, Cr) leave little line between the labels.
  F1 lengthens only a haptic metal's other bonds (`haptic.leg_length` 1.25, user's choice 2026-12-12).
  The user's view: this has little to do with metal complexes. It could be a general option, per
  species or automatic, that lengthens a bond whose visible stretch between labels is short (validate.py
  already flags stubs). Open: per bond or the whole species; how it affects the CDXML's BondLength;
  whether `haptic.leg_length` then folds into it. F6's `coordination.stereo_length` (1.25) is a third case.
  M5 r5 (2026-12-16): cymantrene's hashed Mn–CO leg shows two dashes between the labels. That is ChemDraw's
  measured count for the visible length (style-spec.md §1, the hash count step), so the fix is the length, not a
  minimum dash count (user: investigate; left to C14).
- **C15. More coordination shapes** (user, 2026-12-14): square pyramidal, seesaw, and higher
  coordination numbers. F6 (release-1.1.md) covers linear, T, square planar, tetrahedral, trigonal
  bipyramidal and octahedral and refuses the rest; each needs a ChemDraw reference first.
- **C16. Connector arrows between interacting cycles** (user, 2026-12-14). F2 (release-1.1.md) links
  cycles by meshes only; a species made in one cycle and used in another is drawn twice, as a tail
  of each. A connector (one arrow from a step of one cycle to a step of another, carrying text or a
  species) was built and dropped: a cubic Bézier with the reaction head on its chord, written as a
  CDXML `<curve>` with the head's sizes (git history: commit 2b106f2, cycles.py `_connector`). Needs
  a real use case and a gallery case; the `<curve>` with a reaction head has not been through the gate.
- **C18. Captions under side-by-side species** (M5 r5 atrop, 2026-12-16; user: implement, not started).
  "(Ra)" / "(Sa)" under two atropisomers, or any short text under a species in a single-species figure:
  a `caption` key placed as a scheme's compound number is.
- **C19. Row labels in a multi-row scheme** (M5 r5 radical bromination, 2026-12-16; user: implement, not
  started). "Initiation", "Propagation" at the start of each row: needs a left margin and a rows rule
  (`new_row` steps carry the label).
- **C17. `coordination` with `haptic`** (M5 r5, 2026-12-16; user: backlog). Zeise's anion
  [PtCl₃(η²-C₂H₄)]⁻ is square planar (Cl left, right and trans to the alkene), but a haptic metal's
  other ligands are drawn as legs under it (two at 225° / 315°, three as a piano stool) and
  `coordination` is refused with `haptic`. Needs the η line as one slot of a named shape.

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
