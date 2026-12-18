# Salts and solvates (`salt`)

A salt or solvate drawn after a middle dot: structure·HCl, NH₂·HCl, ·2HCl, ·H₂O. Display only:
the SMILES is the free base, and the bookkeeping ignores the salt.

```yaml
species:
  pen:  {smiles: "CC(C)(S)[C@H](N)C(=O)O", salt: HCl}               # structure ·HCl
  bnam: {smiles: "[NH2:1]Cc1ccccc1", salt: {atom: 1, text: HCl}}     # NH2·HCl
  gly:  {smiles: "[NH2:1]CC(=O)OC", salt: {atom: 1, text: HCl}}      # HCl·H2N (its bond leaves right)
  dia:  {smiles: "NCCN", salt: 2HCl}                                  # ·2HCl (the 2 full size)
  hyd:  {smiles: "OC(=O)c1ccccc1N", salt: "HCl·H2O"}                  # two adducts
```

Examples: `examples/m1/m1_salts_x1.0.yaml`, `examples/m2/m2_salt_x1.0.yaml`.

- Write the free base, not `.Cl` or `[NH3+]…[Cl-]`: a second fragment is placed wherever the layout
  puts it (validate prints a `note:` for a small one).
- `text`: label markup (H2O subscripts, `*p*-TsOH` italic), without the leading dot: the `·`
  (U+00B7) is drawn, with no space.
- Without `atom`: `·` + text right of the whole structure, centered on it vertically. Pluses,
  arrows and the compound number clear it.
- `atom`: a map number on one uncharged, labeled atom (an amine N, or an abbreviation such as NMe₂)
  whose label runs horizontally: the salt goes on the label's free end (NH₂·HCl; HCl·H₂N when the
  bond leaves to the right). A label with no free end (centered between two bonds, a ring NH with
  its H above / below, or a tertiary amine N in a chain) can't take "·HCl":
  - A hydrohalide (`HCl`, `HBr`, `HI`, `HF`) on a tertiary amine N is drawn as its ion pair: N⁺
    with an explicit N–H bond into its widest gap and a free X⁻ beside it (Et₃N⁺–H Br⁻). The
    formula and bookkeeping are unchanged; ChemDraw reads the CDXML as the salt.
  - Any other salt goes beside the whole structure, on that atom's side and on its baseline
    ("HCl·" at the left when the N is on the left), so it still marks the protonated site.
- A drug salt drawn as a target or product (procaine·HCl) is usually the plain `salt: HCl` after
  the structure; use `atom` when the protonated site matters.
- Not with `lewis`, `chair` or `polymer`. The formula check doesn't count the salt (`formula.md`).
