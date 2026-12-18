# Bracketed ions (`bracket`)

The species in square brackets with its overall charge at the ']' top right: [NH₄]⁺, [SO₄]²⁻, a
charged complex. Display only.

```yaml
species:
  sulfate:  {smiles: "[O-]S(=O)(=O)[O-]", bracket: true}                 # [SO4]2−: the net charge
  ammonium: {smiles: "[NH4+]", lewis: true, bracket: true}               # [NH4]+, the N drawn plain
  copper:   {smiles: "N->[Cu](<-N)(<-N)<-N", bracket: {charge: "2+"}}    # override (the SMILES is neutral)
  nitrate:  {smiles: "[O-][N+](=O)[O-]", bracket: {atom_charges: true}}  # keep the atoms' charges too
```

Examples: `examples/m1/m1_bracket_charge_x1.0.yaml`, `examples/m1/m1_bracket_lewis_x1.0.yaml`,
`examples/m2/m2_bracket_x1.0.yaml`.

- `charge`: default the net formal charge of the SMILES; a neutral species gets brackets and no
  charge. A text (`"+"`, `"-"`, `"2-"`, `"+3"`; quote it) or a number (`-2`) overrides it. The
  bookkeeping and `formula` see the SMILES.
- `atom_charges`: default `false`, the atoms' own charges are hidden inside the bracket;
  `charge_labels` texts are still drawn.
- The charge is drawn as an atom's would be (bar signs, "2−", ⊕ when the species circles its
  charges and the charge is ±1).
- Counter-ions are separate species beside it. For a count (K₃[Fe(CN)₆] as 3 K⁺) use a text
  label on a lone `*`: `abbreviations: {K3: {text: "3 K^+"}}`, `labels: {90: K3}` and a species
  `{smiles: "[*:90]"}` (`[K+]` with the text "3 K" would draw the + over the K).
- Works with `lewis`, `chair`, `highlight`, `haptic`, `coordination` and abbreviations, and in schemes, mechanisms and cycles.
- Not with `transition_state`, `polymer` or `salt`, nor on a resonance contributor (it already sits
  in the resonance brackets).
