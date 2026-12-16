# Chairs (`chair`)

A six-membered ring drawn as a chair with axial and equatorial bonds; fused and spiro pairs; the
boat.

```yaml
species:
  menthol: {smiles: "CC(C)[C@@H]1CC[C@@H](C)C[C@H]1O", chair: true}
  axial_methyl: {smiles: "[CH3:1]C1CCCCC1", chair: {flip: true}}
  e2_substrate: {smiles: "[H:4][CH:3]1CCCC[CH:2]1[Br:5]", chair: {axial: [5, 4]}}   # start: 2 would crowd its E2 arrows
  trans_decalin: {smiles: "C1CC[C@H]2CCCC[C@@H]2C1", chair: true}
  a_b_steroid: {smiles: "C[C@]12CC[C@H](O)C[C@@H]1CCCC2", chair: true}
  boat: {smiles: "C[C@H]1CC[C@H](C)CC1", chair: {boat: true}}
```

Examples: `examples/m1/m1_chair_x1.0.yaml`, `examples/m1/m1_chair_2_x1.0.yaml`,
`examples/m3/m3_e2_chair_x1.0.yaml`.

`chair`: `true` or `{ring, rings, flip, axial, equatorial, start, boat}`; atoms are atom-map numbers.

- **Ring:** one six-membered ring of sp³ atoms (ring O, N, S allowed). Cyclohexene, cyclohexanone's
  sp² carbon and benzene are refused (drawn flat). With more than one six-membered ring and no
  fusion, `ring: [six maps]` names it.
- **Fused and spiro pairs:** `chair: true` draws two six-membered rings sharing a bond (decalin) as
  two chairs, and a spiro pair (a six-membered ring with a five- or six-membered one on one atom) as
  a chair with a pentagon or a second chair. The fusion follows the SMILES stereo (the cis ring
  joins on an axial bond; a trans fusion is never diaxial). Steroid rings A/B are drawn as the
  decalins (5α trans, 5β cis). `rings: [[maps], [maps]]` names the pair when the species has more.
  Refused: a six-membered ring fused to a five (hydrindane), bridged rings (`bicyclic.md`), three or
  more fused rings. The two rings of a spiro pair flip independently (each by its A-values).
- **Boat:** `chair: {boat: true}` draws the ring as a boat, the front bow bond in front; the
  flagpoles lean in. Not with `flip`, `axial`, `equatorial` or `rings`.
- **Axial / equatorial** come from the SMILES stereo. Of the two ring flips, the one with the
  smaller sum of A-values over its axial groups is drawn (*t*-Bu locks the ring; F goes axial before
  CH₃). `flip: true` draws the other one; `axial: [maps]` / `equatorial: [maps]` (substituent atoms)
  pick the flip that has them so, and also place substituents without stereo (an H written as
  `[H:4]` on a CH₂). A substituent without stereo goes equatorial.
- **Drawing:** axial bonds vertical, equatorial bonds on ChemDraw's chair templates. `start: <map>` puts
  that ring atom on the right tip; otherwise the layout with the least crowding is used (a ring O at
  the back right, as in sugars). Ring stereo shows in the geometry, so the ring gets no wedges. Where
  an axial bond crosses a ring bond, the farther bond gets a gap.
- **Check:** `render.py` prints each chair's `axial: …; equatorial: …` substituents. Compare them
  with the name (cis-4-*tert*-butylcyclohexanol: O axial); a cis/trans slip in the SMILES validates.
- SMILES only; not with `lewis`, `molfile` or `orientation`. Nothing aligns to a chair, and a chair
  aligns to nothing: in a scheme it keeps its own layout, so it can't be a resonance contributor
  (draw the contributors flat). Works in schemes, mechanisms and cycles.
