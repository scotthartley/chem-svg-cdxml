# Longer bonds in crowded structures (`long_bonds`)

A bond between two labels can be clipped to a short dash (Cu–NH₃, Pd–Cl, Mn–CO). Such a bond is
drawn longer, in steps of 25%: 1.25 or 1.5 bond lengths. This is automatic, and it applies to any
species, not only to metal complexes.

```yaml
species:
  cu:    {smiles: "N->[Cu](<-N)(<-N)<-N", bracket: {charge: "2+"}}                   # auto: all four 1.25x
  plain: {smiles: "N->[Cu](<-N)(<-N)<-N", bracket: {charge: "2+"}, long_bonds: off}  # every bond 1.0x
  pd:    {smiles: "Cl[Pd](Cl)(<-P(C)(C)C)<-P(C)(C)C", long_bonds: 1.5}               # forced step
```

Example: `examples/m1/m1_long_bonds_x1.0.yaml`.

| Value | Effect |
|---|---|
| `auto` (default; `true`) | First the layout's own grid turns are tried. If none clears the crowding, the smallest step that clears it is used, at most 1.5. |
| `off` (`false`) | Every bond stays a bond length. A bond left as a stub is reported by validate. |
| `1.25`, `1.5` | That step on every bond between two labels, crowded or not (the hub rule below applies). |

- A bond is crowded when both its ends are labeled and less than 0.18 of its length shows between
  the labels. Ordinary bonds such as nitro N–O, O–H and B–F stay above this and are never stretched.
- Two labels on the same atom's neighbours that come within about 1 pt of each other also count as
  crowded (the NH₂ labels of cis-[CoCl₂(en)₂]⁺): their bonds to that atom are stretched.
- A crowded bond's hub is the end with more bonds. Every bond off the hub grows by the same step,
  so a metal's ligands stay even: Cu(NH₃)₄'s four bonds, not just the crowded one. An η² / η³ ligand on a
  `coordination` slot counts as one of them: its η line grows by the same step.
- A ring through the hub (a chelate such as dppe or bpy on the metal) is scaled whole, so it keeps
  its shape. Groups hung off the ring keep their own bond lengths.
- Chairs, bridged bicyclic cages, η rings and atropisomer rings are never scaled. Their acyclic
  bonds still stretch.
- A bond given in `bond_lengths` keeps that length.
- A species aligned to an earlier one in a scheme keeps its alignment and is stretched instead of
  turned.
- A Lewis structure, polymer or transition state is left alone under `auto`. A forced number on
  one is an error; use `bond_lengths` for a single bond instead.
