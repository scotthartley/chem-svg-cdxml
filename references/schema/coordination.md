# Coordination geometry (`coordination`)

A metal's ligands placed in a named shape, slot by slot: square planar, tetrahedral, octahedral,
…; cis / trans and Δ / Λ chosen by the order. Without it, four- and two-coordinate metals still
get a cross or a line (`species.md`, Metal complexes).

```yaml
labels: {32: CO, 33: CO, 34: CO, 35: CO, 36: CO, 37: CO}
species:
  cis_pt:                                   # square planar: cisplatin
    smiles: "[Cl:2][Pt:1]([Cl:3])(<-[NH3:4])<-[NH3:5]"
    coordination: [{metal: 1, shape: square_planar, ligands: [2, 5, 4, 3]}]   # left, up, right, down
  mo_co_6:                                  # octahedral: CO as labels on stand-ins
    smiles: "[*:32][Mo:31]([*:33])([*:34])([*:35])([*:36])[*:37]"
    coordination: [{metal: 31, shape: octahedral, ligands: [32, 33, 34, 35, 36, 37]}]
  dppe_pd:                                  # a chelate on two cis slots
    smiles: "c1ccc(cc1)[P:2]2(c3ccccc3)CC[P:3](c3ccccc3)(c3ccccc3)->[Pd:1]([Cl:4])([Cl:5])<-2"
    abbreviate: [Ph]
    orientation: {rotate: -45}
    coordination: [{metal: 1, shape: square_planar, ligands: [2, 3, 5, 4]}]
  ru_bpy3_delta:                            # Δ and Λ: which slots each bpy joins
    smiles: "[Ru+2:1]135(<-[n:2]2ccccc2-c2cccc[n:3]->12)(<-[n:4]2ccccc2-c2cccc[n:5]->32)<-[n:6]2ccccc2-c2cccc[n:7]->52"
    coordination: [{metal: 1, shape: octahedral, ligands: [4, 6, 3, 7, 5, 2]}]
    bracket: true                           # a charged complex: the sign at the bracket, clear of the bonds
```

Example: `examples/m1/m1_coordination_x1.0.yaml`.

`coordination`: one entry per metal: its `metal` (a map), its `shape` and its `ligands`, the donor
atoms' maps in the shape's slot order (directions on the page):

| `shape` | `ligands`, in order |
|---|---|
| `linear` | left, right |
| `T` | left, right (the trans pair), up |
| `square_planar` | left, up, right, down (1 and 3 trans, 2 and 4 trans) |
| `tetrahedral` | up, left, front (wedge), back (hash) |
| `trigonal_bipyramidal` | up, down (axial), left, front (wedge), back (hash) |
| `octahedral` | up, down (axial), front left, front right (wedges), back right, back left (hashes): trans pairs 1 and 2, 3 and 5, 4 and 6 |

- An η² / η³ ligand (`haptic.md`) takes one slot, named by any of its bound atoms: Zeise's anion is
  `smiles: "[CH2:6]=[CH2:7].[Cl:2][Pt-:1]([Cl:3])[Cl:5]"`, `haptic: [{metal: 1, atoms: [6, 7]}]`,
  `coordination: [{metal: 1, shape: square_planar, ligands: [2, 3, 6, 5]}]` (the C=C on the right). Its η line
  runs along the slot, the C=C square to it, as long as haptic draws it (longer by the same factor when the
  metal's bonds are drawn long); on a wedge or hash slot the line is plain. Every haptic metal of
  the species needs a coordination entry; η⁵ / η⁶ rings take no slot (leave `coordination` out: haptic draws a
  piano stool or a sandwich).
- Every atom bonded to the metal must be listed. Square pyramidal and seesaw are not drawn yet.
- Ligand bonds are a bond length; crowded ones (most wedged shapes' labels) are drawn longer, every
  bond off the metal alike (`long-bonds.md`). Wedges and hashes are narrow at the metal. Bind a neutral donor with a dative bond
  (`<-[NH3:4]`, `->[Pd]`).
- A chelate (a ligand with two donors) takes two cis slots: rigid ones (bpy, phen) keep their
  ring's shape, flexible ones (en, dppe, acac) are fitted between the slots, their donors as far from the metal
  as its other ligands, so every bond off the metal is alike. In a square-planar complex
  with one chelate, the other two ligands sit 60° apart and the chelate's donors 100° apart. Not
  drawn: a chelate on trans slots, a ligand with three or more donors (terpy), a ligand bridging two
  metals.
- The drawing is not turned by default (the slots are the drawing): `orientation.rotate` turns it,
  `flip_h` / `flip_v` mirror it (a single mirror swaps wedges and hashes, so the molecule stays the
  same).
- Works in schemes, mechanisms (curved arrows) and cycles. Not with `molfile`, `polymer`, `lewis`,
  `chair`, `transition_state` or `align_to`, and not as a resonance contributor. With `haptic`, not in a step
  with curved arrows (as `haptic`).
