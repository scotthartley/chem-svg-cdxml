# Atropisomers (`axial`)

A biaryl's axial chirality (BINOL, BINAP, hindered biphenyls), drawn with each half as a ring in
perspective. SMILES has no axial stereo, so this key is how the configuration is given.

```yaml
species:
  r_binol:                                  # (R)-BINOL
    smiles: "O[c:3]1ccc2ccccc2[c:1]1-[c:2]1[c:4](O)ccc2ccccc12"
    axial: [{axis: "1-2", config: Ra}]      # the two axis atoms' maps, the first drawn on top
  biphenyl:
    smiles: "Cc1cccc[c:1]1-[c:2]1ccccc1C"
    axial: [{axis: "1-2", config: M, ortho: anti}]
    orientation: {rotate: 90}
```

Example: `examples/m1/m1_atrop_x1.0.yaml`.

- `config`: `Ra` / `Sa`, or `P` / `M` (Ra = M, Sa = P): the CIP label of the drawing.
- **Drawing (automatic):** each half's ring edge parallel to the axis is bold with a wedge on each
  side (narrow away from it), the two halves marked on opposite sides. The sides are worked out from
  `config` on the final drawing, so `flip_h`, `flip_v`, `rotate`, `flip_about` and alignment in a
  scheme keep the configuration. A bold edge is a double bond where the aromatic rings allow it.
  ChemDraw reads the CDXML as its axial stereo (AS P / M).
- **Layout:** the halves mirror images, the axis vertical, each half's larger ortho group to the
  right (BINOL's OH's stacked); `ortho: anti` puts the lower half's to the left. An axis in a ring (a
  BINOL phosphoric acid) keeps the ring's layout, turned upright. With several axes (a terphenyl) a
  ring two axes share is marked once.
- **Refused:** an axis atom that is not an aryl ring atom with two ring neighbours, a half whose two
  ortho atoms are equivalent (2,6-dimethylphenyl: no axis), an axis with no six-membered ring edge
  to mark, an axis atom in two axes; with `molfile` (draw the wedges there), `lewis`, `chair`,
  `polymer`, `transition_state`, `haptic`, `aromatic_circles` or `coordination`.
- Works in schemes, mechanisms, resonance and cycles.
