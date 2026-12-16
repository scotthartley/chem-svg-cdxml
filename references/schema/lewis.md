# Lewis structures (`lewis`)

Every atom labeled, every lone pair drawn, VSEPR shapes; bonds as shared-pair dots or lines, or
the electrons assigned for formal charges or oxidation states.

```yaml
species:
  ccl4:     {smiles: "ClC(Cl)(Cl)Cl", lewis: true}
  co2:      {smiles: "O=C=O", lewis: {electrons: formal_charge}}
  methanol: {smiles: "CO", lewis: {electrons: oxidation_state}}
  hcn:      {smiles: "C#N", lewis: {bonds: lines}}
  sf4:      {smiles: "FS(F)(F)F", lewis: true}                     # seesaw (tbp, pair equatorial)
  water:    {smiles: "[OH2:1]", lewis: {shapes: {1: bent}}}         # 120°; the default is straight
  nitrate:  {smiles: "[O-][N+](=O)[O-]", lewis: {geometry: lattice}}  # the old square lattice: a T
```

Examples: `examples/m1/m1_lewis_x1.0.yaml`, `examples/m1/m1_lewis_lines_x1.0.yaml`,
`examples/m1/m1_lewis_geometry_x1.0.yaml`, `examples/m1/m1_lewis_interhalogens_x1.0.yaml`.

`lewis`: `true` (= `{electrons: shared, bonds: dots, geometry: vsepr}`) or
`{electrons: shared | formal_charge | oxidation_state, bonds: dots | lines, geometry: vsepr | lattice, shapes: {<map>: <shape>}}`.
`bonds: lines` needs `shared`. SMILES only, specs without `steps` only; not with `kekule`,
`abbreviate`, `show_carbons` or `show_lone_pairs` (the last two are implied). `orientation.rotate`
must be a multiple of 90; `flip_h` / `flip_v` are allowed.

- **Atoms:** every H becomes an atom and every atom is labeled with its bare element symbol (C
  included); every lone pair and radical is drawn. Charges come from the SMILES (±2 or more draws
  "2+"), in every `electrons` mode: formal charges need no option (`electrons: formal_charge` is
  the electron-counting view, bond electrons split as dots); `charges.circled`, `circled_charges`
  and `charge_labels` apply as for any species.
- **Layout** (`geometry: vsepr`, the default): every bond the same length whatever its order, and
  every atom with 2 or more bonds in a VSEPR shape picked from its electron domains (bonds + lone
  pairs + 1 if it has unpaired electrons). Every direction is on a 30° grid (degrees
  counter-clockwise from the right), except `pbp`'s:

  | Domains | Default shape | Bond domains | Examples |
  |---|---|---|---|
  | 2 | `linear` | 0, 180 | CO₂, HCN |
  | 3 | `trigonal` (3 bonds) / `bent` (2 bonds, the pair or radical in the third direction) | 120° apart | nitrate, BF₃, H₂C=O; SO₂, nitrite, ozone, NO₂· |
  | 4 | `square`: a cross (AX₃E a T, AX₂E₂ straight) | 0, 90, 180, 270 | CCl₄, NH₃, H₂O |
  | 5 | `tbp` (projection): axial 90 / 270, equatorial 180 / 30 / 330; pairs equatorial | | PCl₅, SF₄, XeF₂, I₃⁻, ClF₃ (T-shaped) |
  | 6 | `octahedral` (projection): 90, 270, 30, 150, 210, 330; two pairs trans | | SF₆, XeF₄, BrF₅, ICl₄⁻ |
  | 7 | `pbp` (pentagonal bipyramid, 6 or 7 bonds): seven domains 360/7° apart, the first up (a pair takes it) | | IF₇ |

  The central atom's heavy neighbors take its shape's bond directions in order (a trigonal center
  puts a multiply bonded neighbor up: H₂C=O, nitrate). Each other atom's shape turns so one bond
  points back at its parent; its largest heavy branch goes as straight as the shape allows; H atoms
  fill what is left (CH₃OH: H–C–O–H with C's H's above and below; H₂O and CO₂ linear; CCl₄ a
  cross). Where non-bonded atoms can't be kept a bond length apart, the sides facing each other get
  no lone pairs.
- **Shapes** (`shapes: {<atom map>: <shape>}`) override the default where they fit the atom:
  `linear` and `bent` (2 bonds, up to 2 pairs), `trigonal` (3 bonds, or 3 bonds and a pair in a
  120° gap: ammonia drawn flat), `square` (2-4 bonds, at most 4 domains), `tbp` (5 domains, up to 3
  pairs), `octahedral` (6 domains, up to 2 pairs), `pbp` (7 domains, up to 1 pair). Any other shape
  is an error listing the shapes the atom can take; terminal atoms have none.
- **Lone pairs:** a center's go in its shape's free directions; an outer atom's on the free sides of
  its label, turned with its bond when the bond is off-axis.
- `geometry: lattice`: the earlier layout, every bond on a square lattice (nitrate a T, acetic
  acid's CH₃ beside the C=O), at most 4 neighbors.
- **Bonds as electrons**, between the two labels:
  - `shared`: one column per bond order (O : : C, N : : : N), each column two dots across the bond,
    set visibly farther from the labels than a lone pair.
  - `formal_charge`: each atom gets `order` electrons; `oxidation_state`: the more electronegative
    atom (Pauling) gets all of them, equal atoms split. The labels don't move between the three
    modes.
  - The `oxidation_state` view also draws each atom's nonzero oxidation state as a charge text (H
    `+`, C `2−` in CH₃OH); display only, and `charge_labels` override it by atom map.
- **Bonds as lines** (`bonds: lines`, shared only): the same layout, labels and lone pairs, with
  each bond drawn as ordinary lines.
- **Hypervalent halogens:** a Cl, Br, I or At center with more bonds than RDKit allows (ClF₃, BrF₃,
  BrF₅, ClF₅, IF₇) is accepted in a Lewis structure when it keeps a closed shell (7 − charge − bond
  orders an even number ≥ 0); that number over 2 is its lone pairs. Outside `lewis` the SMILES still
  fails RDKit's valence check.
- **Limits (errors):** rings; more than 7 electron domains (or 7 with 2 or more pairs: XeF₅⁻), or 4
  neighbors under `lattice`; trees that don't fit (neopentane); salts written as one SMILES; Lewis
  species in schemes, mechanisms, resonance or cycles. `validate` reports a triple bond assigned to
  one atom in `oxidation_state` and wide `labels:` symbols that crowd the shared pairs.
