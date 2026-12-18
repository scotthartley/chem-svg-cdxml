# Haptic complexes and aromatic circles (`haptic`, `aromatic_circles`)

η² alkene and η³ allyl complexes, η⁵ / η⁶ rings in perspective (ferrocene, a half-sandwich), and
aromatic rings drawn with a circle.

```yaml
labels: {41: CO, 42: CO, 43: CO}
species:
  propene_pd:                               # η²: a line from the C=C
    smiles: "[CH2:1]=[CH:2]C.[Pd:11]"       # the ligand its own fragment ("."), no bond to the metal
    haptic: [{metal: 11, atoms: [1, 2]}]
  allyl_pd:                                 # η³: an arc over the allyl, a line to the metal
    smiles: "[CH2:1]=[CH:2][CH2:3].[Pd+:11]"
    haptic: [{metal: 11, atoms: [1, 2, 3]}] # in chain order; the bound atoms' radical / charge not drawn
  ferrocene:                                # η⁵ / η⁶: rings in perspective with an ellipse
    smiles: "[CH:1]1C=CC=C1.[Fe:11].[CH:2]1C=CC=C1"
    haptic: [{metal: 11, ring: 1}, {metal: 11, ring: 2}]   # ring: any one ring atom's map
  arene_cr:                                 # a half-sandwich: the other ligands as legs under the metal
    smiles: "c1cc[cH:1]cc1.[*:41][Cr:11]([*:42])[*:43]"
    haptic: [{metal: 11, ring: 1}]
  naphthalene: {smiles: "c1ccc2ccccc2c1", aromatic_circles: true}   # a circle in each aromatic ring
```

Examples: `examples/m1/m1_haptic_x1.0.yaml`, `examples/m1/m1_aromatic_x1.0.yaml`,
`examples/m6/m6_tsuji_trost_cycle_x1.0.yaml`.

- `haptic`: one entry per η group: its `metal` (a map) and either `atoms` (2 or 3 maps, a bonded
  chain: η² alkene, η³ allyl) or `ring` (one atom of a 5- or 6-membered ring: η⁵, η⁶). Each ligand
  its own SMILES fragment, one group per ligand, at most two rings per metal (a sandwich); an atom
  in one group only.
- **Layout (automatic):** the first ring (else the first group) straight up from its metal. A metal
  with one η group has its other ligands under it: three legs as a piano stool (one wedge, one
  hash), two legs at 225° / 315°. Legs are a bond length, longer where their labels crowd them
  (`long-bonds.md`). `orientation.rotate` turns an η² / η³ complex, not one with a
  ring; `flip_h` / `flip_v` work.
- **A named shape** (square planar, trigonal bipyramidal, …): give the metal a `coordination` entry and
  name the η² / η³ group's slot by any of its atoms (`coordination.md`; Zeise's anion). Not for η⁵ / η⁶ rings.
- **Bent metallocenes** (Cp₂TiCl₂, Cp₂ZrMe₂): a sandwich metal carries no other ligands, so these
  are refused. Draw the rings as `Cp` labels on a tetrahedral `coordination` entry, turned 30° so
  the two Cp bonds sit symmetrically on the left (the formula check then leaves the Cp's out):
  `smiles: "[*:31][Ti:21]([*:32])([Cl:22])[Cl:23]"`, `labels: {31: Cp, 32: Cp}`,
  `coordination: [{metal: 21, shape: tetrahedral, ligands: [31, 32, 22, 23]}]`, `orientation: {rotate: 30}`.
- The metal's charge is drawn as written (`[Pd+:11]`); the bound atoms' charges and radicals are
  not drawn (write the ligand as its neutral or ionic form, as you like: the formula check counts it
  as written).
- `aromatic_circles: true`: every all-aromatic ring drawn with single bonds and a circle. A haptic
  ring has its ellipse instead.
- Neither in a step with curved arrows (they move the bonds an η line or circle hides: draw the
  complex in a plain step) nor as a resonance contributor. `haptic` not with `molfile`, `polymer`,
  `lewis`, `chair`, `transition_state` or `align_to`; `aromatic_circles` SMILES only, not with `lewis`,
  `chair`, `polymer` or `transition_state`.
