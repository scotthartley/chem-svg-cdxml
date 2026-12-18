# Transition states (`transition_state`)

A transition state in [ ]‡: partial bonds dashed, hydrogen bonds dotted, δ± labels.

```yaml
species:
  ts_sn2:                                   # [HO···CH3···Br]‡
    smiles: "[OH:1][C:2]([H:4])([H:5])([H:6])[Br:3]"
    transition_state:
      partial: ["1-2", "2-3"]               # dashed; a double bond in the SMILES: solid + dashed
      partial_charges: {1: "-", 3: "-"}     # δ− on O and Br ("+" for δ+)
      wedge: ["2-5"]                        # c-n: narrow end on c
      hash: ["2-6"]
  ts_e2:
    smiles: "[H][O:1][H:2][CH2:3]=[CH2:4][Br:5]"
    transition_state:
      partial: ["1-2", "2-3", "3-4", "4-5"] # 3-4 is "=" in the SMILES: the forming C=C
      # hbond: ["m-n"]                      # a dotted hydrogen bond instead (one end an H atom)
      partial_charges: {1: "-", 5: "-"}
      # brackets: false                     # no [ ]‡
steps:
  - {from: [hydroxide, mebr], to: ts_sn2}   # reactants -> [TS]‡ -> products, plain steps
  - {to: [methanol, bromide]}
```

Examples: `examples/m2/m2_ts_sn2_x1.0.yaml`, `examples/m2/m2_ts_e2_x1.0.yaml`,
`examples/m1/m1_hbond_x1.0.yaml`.

- Write every bond the TS draws in the SMILES, partial ones as ordinary bonds, and list them by atom
  maps. For the chemistry check a partial bond counts half its order and a hydrogen bond nothing
  (the SN2 carbon: 3 + 0.5 + 0.5 = 4); an atom over its valence that way is an error naming it.
- Only a single or double bond can be partial; a hydrogen bond is single, with an H at one end.
- **Layout:** an atom with two partial single or hydrogen bonds (the SN2 carbon, a transferred H)
  has them in a straight line, its other bonds at 90° (one), ±90° (two) or 90° / −60° / −120°
  (three; the wedge and hash take the lower two); partial single and hydrogen bonds are 1.5 × the
  bond length. Without `orientation`, the first center with other bonds (the SN2 carbon) has its
  line horizontal, the first partial neighbour on the left; a transferred H (no other bonds) keeps
  the layout's direction: turn the species with `orientation.rotate` if it should be horizontal. A TS aligns to nothing; the product after it aligns to the species
  before it.
- δ labels sit where a charge would (top right first). Not on an atom with a formal charge or a
  `charge_labels` text.
- Not in a step with curved arrows (no electron bookkeeping through partial bonds: draw it between
  plain steps), nor as a resonance contributor or in a cycle. Not with `molfile`, `polymer`,
  `lewis`, `chair`, `chain_ends`, `salt`, `bracket`, `align_to` or `triplet`.
