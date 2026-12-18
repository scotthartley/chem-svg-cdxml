# Species

Every key a species takes, how species are drawn side by side, metal complexes, fixing a layout,
and the drawing conventions applied automatically. A feature with its own file is listed here in
one line.

```yaml
preset: acs1996
species:
  aspirin:                 # name -> SVG group ids species-aspirin, -bonds, -labels, -charges
    smiles: "CC(=O)Oc1ccccc1C(=O)O"
  benzene:
    smiles: "[cH:1]1[cH:2][cH:3][cH:4][cH:5][cH:6]1"
    kekule: ["1=2", "3=4", "5=6"]          # which aromatic bonds are double (atom-map numbers)
  alanine:
    molfile: alanine.mol                   # relative to the spec
    orientation: {rotate: 30, flip_h: false, flip_v: false}
```

Examples: `examples/m1/m1_smiles_x1.0.yaml`, `examples/m1/m1_kekule_x1.0.yaml`,
`examples/m1/m1_charges_x1.0.yaml`.

Give exactly one of `smiles`, `molfile` or `polymer`.

| Key | Type | Meaning |
|---|---|---|
| `preset` | string | Preset name (`acs1996`, `acs1996_x0.8`, `acs1996_x0.6`, `presentation_x1.0`), or a path to a project's own `.yaml` preset (relative to the spec, its CDXML header in `cdxml/` beside it). All lengths and sizes come from it. |
| `species.<name>.smiles` | string | SMILES. Kekulé bonds are kept as written. Aromatic input is kekulized by RDKit unless `kekule` is given. Explicit `[H]` atoms are kept and drawn. Stereo becomes wedges. |
| `species.<name>.molfile` | path | V2000/V3000 molfile, relative to the spec file. Its layout is kept and scaled so the median bond is the preset bond length. Its wedges are kept. An atom alias naming an abbreviation (OMe on an O) draws that label. |
| `species.<name>.kekule` | list of `"m=n"` | Atom-map pairs that are double bonds. Every other aromatic bond becomes single. An aromatic ring the pairs leave without its double bonds (another, unmapped phenyl) is an error: list its pairs too, or write it in Kekulé form (`C1=CC=CC=C1`). |
| `species.<name>.orientation.rotate` | number \| `auto` | Degrees, counter-clockwise on screen, applied to RDKit's raw layout (a number replaces `auto`; it doesn't add to it). SMILES default `auto` (bonds at ±30°, rings with vertical sides, linear molecules horizontal). Molfile default 0. |
| `species.<name>.orientation.flip_h` / `flip_v` | bool | Mirror, after the rotation, so `{flip_h: true}` alone mirrors the automatic layout. Wedges are re-derived so the stereo stays correct. |
| `species.<name>.show_carbons` | `none` (default), `terminal`, or a list of atom ids | Explicit labels on terminal carbons (CH₃, H₃C, =CH₂). Internal CH₂ / CH labels are an error (not supported). Atom ids are atom-map numbers if set, else 1-based atom indices. A molfile atom alias on a terminal carbon (CH3, H3C) also shows its label. Terminal carbons bonded only to a metal (Ru=CH₂, Pd–CH₃) are always labeled. |
| `charges.circled` | bool (default false) | Draw every ±1 sign in a ring (⊕ / ⊖). |
| `species.<name>.circled_charges` | bool | Overrides `charges.circled` for this species. |
| `species.<name>.charge_labels` | map: atom-map number → text | Draw this charge text instead of the formal charge: one sign before or after optional digits (`+3`, `2+`, `-`; `-` draws the minus bar). Display only: electron bookkeeping keeps the SMILES charge; a neutral atom draws it too (an oxidation state). Never circled. |
| `species.<name>.show_h` | list of atom ids | Draw these atoms' implicit H's as H atoms (`[C@H:1]` with `show_h: [1]`): a stereocenter's H then carries its wedge or hash, with the stereo as written. Don't hand-edit the SMILES for this (`[C@@H:2]1` → `[C@@:2]1([H])` can invert the center). The H's are unmapped; for a mechanism arrow or `wedge_on` on an H, write it as a mapped atom (`[C@@:2]([H:9])`) and check the wedges in the PNG. Not with `lewis`, `polymer` or `molfile` (draw the H atom in the molfile). |
| `species.<name>.wedge_on` | list of `"c-n"` (atom maps) | Draw stereocenter c's wedge or hash on its bond to n, narrow end at c. Default: on its acyclic bond to a heteroatom or label when it has one (C–OH, C–NH₂), else on RDKit's choice. The kind comes from the stereo; c's other marks go. Errors: c not a stereocenter, no such bond, a bond already carrying another center's mark (name that center too), c in a chair ring. Not with `lewis`. |
| `species.<name>.flip_about` | list of `"m-n"` (atom maps) | Mirror the side of acyclic bond m–n with fewer atoms (n's on a tie) across the line through m and n: a terminal ring or side chain turned over (`["5-6"]`). Applied in list order, after alignment; a product aligned to this species takes the flipped positions; the stereo stays right. Not with `lewis`, `chair` or `polymer`. |
| `species.<name>.bond_lengths` | map `"m-n"` → factor | Make that acyclic bond factor × the bond length (0.5–5), along its own direction; the side with fewer atoms moves. A ring bond is an error. |
| `species.<name>.long_bonds` | `auto` (default) \| `off` \| `1.25` \| `1.5` | Crowded bonds between two labels drawn longer, every bond off their hub alike (`long-bonds.md`). |
| `species.<name>.front` | list of `"m-n"` (atom ids of a bond: map number, else 1-based index, so a molfile's own atom numbers work) | Where two bonds cross, draw these whole and cut the other (default: the later bond). Naming one also tells `validate.py` the crossing is meant (a bridge drawn in perspective: `bicyclic.md`). |
| `species.<name>.chicken_foot` | bool (default true) | `false` keeps the automatic layout round acyclic centers with three terminal heavy atoms (below). |
| `species.<name>.formula` | string | The molecular formula to check (`formula.md`). Never drawn. |
| `species.<name>.salt` | string \| `{text, atom}` | A salt or solvate after a middle dot (`salt.md`). |
| `species.<name>.bracket` | `true` \| `{charge, atom_charges}` | The species in square brackets with its net charge (`bracket.md`). |
| `species.<name>.highlight`, `highlight` | `{atoms, bonds, color}` or a list | Colour atoms and bonds (`highlight.md`). |
| `species.<name>.lewis` | `true` \| `{…}` | A Lewis structure (`lewis.md`). |
| `species.<name>.chair` | `true` \| `{…}` | A chair, fused or spiro chairs, a boat (`chair.md`). |
| `species.<name>.bicyclic` | `perspective` (default) \| `flat` \| `false` | A bridged bicyclic cage (`bicyclic.md`). |
| `species.<name>.axial` | list of `{axis, config, ortho}` | Atropisomer configuration (`atropisomers.md`). |
| `species.<name>.transition_state` | `{partial, hbond, partial_charges, wedge, hash, brackets}` | A transition state (`transition-state.md`). |
| `species.<name>.haptic`, `aromatic_circles` | list / bool | η complexes, aromatic circles (`haptic.md`). |
| `species.<name>.coordination` | list of `{metal, shape, ligands}` | Coordination geometry (`coordination.md`). |
| `species.<name>.polymer`, `chain_ends`, `loop` | — | Polymers, wavy chain ends, propagation loops (`polymer.md`). |
| `species.<name>.show_lone_pairs`, `triplet` | — | Lone pairs and carbenes (`mechanisms.md`). |
| `species.<name>.abbreviate`, `align`, `align_to` | — | `schemes.md`. |

## Species side by side

Without `steps`, the species are placed left to right, each centered vertically on its atom
positions (so charges and dots don't move it, and like skeletons share atom rows), with the gap a
'+' would take: `layout: {species_gap: 30}` sets it in pt (not with `steps` or `cycle`).
Numbers and captions go under each species, on one baseline (`captions.md`).

## Metal complexes

- **Dative bonds:** bind a neutral ligand by a dative bond (`P(C)(C)C->[Pd]`, or
  `[Pd]<-P(C)(C)C`), drawn as a single bond with the donor's pair counted as the bond's (a
  bracketed `[P](C)(C)C` would draw a radical dot on P). The electron check compares a dative bond
  as the P⁺–Pd⁻ single bond that `lp(P)` → `between(P, Pd)` makes.
- **Four-coordinate:** a d-block metal with four separate ligands is drawn as a cross on the axes;
  `@SP1`, `@SP2` or `@SP3` in the SMILES chooses which ligands are trans. Count the metal's four
  neighbours in the order the SMILES writes them (the atom before the metal first): `@SP1` puts the 1st
  trans to the 3rd, `@SP2` the 1st to the 2nd, `@SP3` the 1st to the 4th
  (`[NH3]->[Pt@SP2](<-[NH3])(Cl)Cl` is transplatin, `[NH3]->[Pt@SP1](<-[NH3])(Cl)Cl` cisplatin); without one
  the order is arbitrary, so write the `@SP` when it matters. Wedges and full control of every slot: `coordination.md`.
- **Charged complexes:** put the complex's net charge on the metal and bond anionic ligands to it
  as ordinary atoms: [CoCl₂(en)₂]⁺ (Co(III), two Cl⁻) is `Cl[Co+]12(Cl)(<-NCCN->1)<-NCCN->2`, the en bound
  by dative bonds; place a six-coordinate metal's ligands with `coordination` (`coordination.md`). `bracket: true`
  then draws [ … ]⁺ (`bracket.md`); `bracket: {charge: "3+"}` sets the sign by hand.
- **Two-coordinate:** a d-block metal with two separate ligands (`Pd(PMe3)2`, L–Au–Cl) is drawn
  straight, on an axis.
- A species aligned to another keeps the cross or line and its `@SP` order. Chelates (two donors on
  one ligand) keep the automatic layout unless `coordination` places them.
- A two-letter symbol (Pd, Si) is centered on its atom when two of its bonds are opposite each other
  (a cross, a linear P–Pd–P, a tilted SiMe₃); otherwise its first letter is.

## Chicken foot

An acyclic center with three terminal heavy atoms and no drawn H (*t*-Bu, SiMe₃, CF₃, CCl₃, a
drawn-out SO₃H) is drawn with the bond in at 0° and the other three at 120°, 180° and 240°.
`chicken_foot: false` turns it off (a drawn-out H₂SO₄ with its H on one O shown like bisulfate,
the four O's on a cross).

## A layout that overlaps

`validate.py` reports a layout that lays one group over another (atoms on one spot, bonds crossing
in a flat species): try `orientation`, `align: false`, `flip_about` or a molfile. Bridged ring
systems: `bicyclic.md`.

## Drawn conventions (automatic)

- **Labels:** heteroatoms and explicit H atoms are labeled; carbons are not, except isolated ones
  and those chosen with `show_carbons` or a molfile alias. The H count goes on the side away from
  the bonds (H₂N– vs –NH₂). A small hydrocarbon with no labels (ethene, ethane) is a bare line: give
  it `show_carbons: terminal` (H₂C=CH₂). A shown CH₃ that would run into another label or bond is set the other
  way (H₃C), and `validate` reports a label that still overlaps.
- **Charges:** ±1 is drawn as a bar sign, in a ring with `charges.circled`; ±2 or more as digits
  then the sign ("2+", "2−"). On a labeled atom the sign sits upper right, or above if the H is on
  the right; on an unlabeled atom it goes in the largest gap between bonds. A sign beside drawn lone
  pairs moves outward until it clears them.
- **Not supported:** explicit CH₂ / CH labels on internal carbons; condensed labels that are not
  abbreviations or compositions of them (CH₃Cl as text: define it under `abbreviations:`,
  `schemes.md`).
