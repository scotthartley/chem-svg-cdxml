# Formula check (`formula`)

`validate.py` prints every species' formula as an info line (`formula: aspirin: C9H8O4`), with or
without the key: compare it with the compound the user named. `formula:` on a species pins it: a
structure that doesn't match is a problem naming the species, the formula given, the structure's,
and each element that differs. Never drawn.

```yaml
species:
  aspirin: {smiles: "CC(=O)Oc1ccccc1C(=O)O", formula: C9H8O4}
  acetate: {smiles: "CC(=O)[O-]", formula: C2H3O2-}     # charge compared because it is stated
  mehcl:   {smiles: "C[NH3+].[Cl-]", formula: CH5N·HCl} # components are summed
  ps:      {polymer: {units: ["*CC(*)c1ccccc1"]}, formula: C8H8}   # the repeat unit
```

Example: `examples/m1/m1_salts_x1.0.yaml`.

- **Counted:** every atom of the structure as drawn from its SMILES or molfile, with its H's
  (isotopes as their element: `[2H]` is H). Display-only text is not: `salt:` (write the formula of
  the free base; validate notes the salt as not counted), `charge_labels`, `labels:` text. A
  transition state's SMILES is neutral (its δ labels are display): write its `formula:` without a
  charge.
- **Syntax:** element symbols with counts and parentheses (`Pd(C6H5)2`); components separated by
  `·` or `.`, each with an optional leading count (`CuSO4·5H2O`), are summed. A charge goes at the
  end: `+`, `-` or `−`, with its count after the sign (`C2O4-2`) or before it after `^` or a space
  (`C2O4^2-`, `C2O4 2-`). The charge is compared only when the formula states one.
- A multi-fragment SMILES counts every fragment; validate also prints each fragment's formula.
- **Polymers:** the formula is the repeat unit's, without the two `*` and the end groups (`homo`
  only; validate prints each unit's for a copolymer). `formula:` is an error on a `random` or
  `block` copolymer and on one with `repeats` or a `crosslink`.
- **Generic atoms** (`*`, `[*:1]`, an atom drawn as a `labels:` text such as X or L) can't be
  counted: validate prints the formula of the rest plus the number of generic atoms, and `formula:`
  on such a species is an error.

## Stereo readback

A species with stereocentres or stereo double bonds also gets a `stereo:` info line: RDKit's CIP
labels by atom id (the map number, else the 1-based atom index), e.g.
`stereo: endo_norborneol: C2 R, C4 R, C7 S`, `stereo: but2ene: C2=C3 E`. Compare them with the
descriptors of the compound named ((1*R*,2*S*,5*R*)-menthol); exo and endo show up as R / S of the
substituted carbon. To read the line by the name's locants, map those atoms (`[C@H:2]`): a map number is the id. `?` marks a centre or double bond the SMILES leaves unspecified (write `@` /
`@@`, `/` / `\`); a cage's bridgeheads fixed by the rings (norbornane) aren't listed. Lowercase
`r` / `s` are pseudoasymmetric centres. Polymers get no line.
