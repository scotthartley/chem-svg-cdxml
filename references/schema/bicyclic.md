# Bridged bicyclic cages (`bicyclic`) and other bridged systems

Bicyclo[2.2.1], [2.2.2], [3.2.1] and [3.3.1] cages (camphor, norbornanes, tropanes, cocaine,
quinuclidine, DABCO) are drawn in perspective on ChemDraw's templates, automatically. Other
bridged systems need a molfile (below).

```yaml
species:
  camphor: {smiles: "CC1(C)[C@@H]2CC[C@@]1(C)C(=O)C2"}       # automatic: on the norbornane template
  cocaine: {smiles: "CN1[C@H]2CC[C@@H]1[C@H]([C@H](C2)OC(=O)c1ccccc1)C(=O)OC"}
  exo_norborneol: {smiles: "O[C@H]1C[C@@H]2CC[C@H]1C2"}
  norbornane_flat: {smiles: "C1CC2CCC1C2", bicyclic: flat}   # hexagon, the bridge as two wedges
  flat_rdkit: {smiles: "C1CC2CCC1C2", bicyclic: false}       # RDKit's layout
```

Example: `examples/m1/m1_bicyclic_x1.0.yaml`.

`bicyclic`: `perspective` (default) | `flat` | `false` (RDKit's layout). SMILES only.

- **Automatic:** a SMILES species whose one bridged ring system is one of the four cages, whatever
  its atoms (7-aza, 2-oxa, a bridgehead N), is drawn in the chairs' perspective, the bond in front
  at the crossing whole and the other cut. Other cages ([3.1.1], [2.1.1], other tricycles) keep RDKit's
  layout.
- **A ring fused on the cage** (a Diels–Alder adduct of a cyclic dienophile: furan + maleic anhydride,
  cyclopentadiene + a cyclic alkene) is drawn on the flat view (unless `bicyclic: false`): the
  hexagon, the bridge inside it as two wedges (toward the viewer), the fused ring a regular polygon
  on a hexagon edge. Exo and endo read from the fused ring's bonds: wedges (exo, on the bridge's
  side) or hashes (endo). `render.py` prints `..., flat view`.
- **Stereo:** the drawing shows the SMILES configuration, so ring stereo gets no wedges: of the
  template and its mirror image, the one that matches the molecule; exo and endo groups point where
  they are (endo down, away from the one-atom bridge in norbornane). Without stereo in the SMILES
  either mirror image is drawn. To write exo or endo, start from a SMILES with the stereo of a
  known compound (`exo_norborneol` above: OH exo), change the substituent, and check the drawing: an exo
  group points toward the one-atom bridge. validate's `stereo:` line gives the R / S (`formula.md`). `render.py` prints `bicyclo[a.b.c] cage, <view> view`.
- **Substituents:** a bridgehead's along the bridgehead axis (camphor's methyl), the others away
  from the cage, on the 30° grid; a gem pair 90° apart. On a chair ring of the cage ([3.2.1],
  [3.3.1]: cocaine) axial or equatorial as on a chair. A bridgehead N's lone pair points along the
  axis too. A label hides the bond behind it (quinuclidine's N).
- **Flat view** (`bicyclic: flat`): [2.2.1] and [2.2.2] only; refused when the bridge inside the
  hexagon carries substituents (camphor's gem-dimethyl).
- `orientation.rotate` and `flip_v` are refused (the template is the drawing); `flip_h` draws its
  mirror image. In a scheme a product keeps its reactant's placement (same atoms on the same
  vertices) unless that crowds it. Works in schemes, mechanisms, resonance and cycles.

## Other bridged systems: draw a molfile

Other bridged systems (morphine, α-pinene, a lactone bridging a cyclohexane) mostly come out
scrambled from the automatic layout, and no `orientation` fixes them; `validate.py` says so.
Draw such a species as a molfile (`molfile: morphine.mol`, relative to the spec): the main ring as
a regular polygon, the bridge in perspective across it (a short bond from each bridgehead, the
bridge bond passing over the ring), and name the bridge bond in `front: ["m-n"]` (the molfile's own
atom numbers work), so it is drawn whole and the ring bond under it is cut. Adamantane comes out
fine from SMILES.
