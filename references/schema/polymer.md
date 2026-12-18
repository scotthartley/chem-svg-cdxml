# Polymers (`polymer`, `chain_ends`, `loop`)

Repeat units in brackets with a subscript; random and block copolymers; end groups; wavy chain
ends; nested repeats, grafts and crosslinks; a propagation loop.

```yaml
species:
  ps:      {polymer: {units: ["*CC(*)c1ccccc1"]}}                       # –[CH2–CH(Ph)]n–, bare ends
  ps_ends: {polymer: {start: "N#CC(C)(C)*", units: ["*CC(*)c1ccccc1"], end: "Br*"}}
  ps_10:   {polymer: {units: ["*CC(*)c1ccccc1"], label: 10}}            # also x, n-1 (drawn n−1)
  random:  {polymer: {kind: random, units: ["*CC(C)(*)C(=O)OC", "*CC(C)(*)C(=O)OCC"], ratio: "70:30"}}
  block:   {polymer: {kind: block, units: [{smiles: "*CC(*)c1ccccc1", label: m}, "*CC(C)(*)C(=O)OC"], end: "C*"}}
  adduct:                                                               # RAFT: Pm–S–C(Z)–S–Pn
    polymer:
      kind: block
      units:
        - {smiles: "*CC(*)(C)C(=O)OC", label: m}
        - {smiles: "*C[C:12](C)(C(=O)OC)[S:13][C:14]([*:15])[S:16][C:17](C)(C(=O)OC)C*", bracket: false}
        - {smiles: "*C(C)(C(=O)OC)C*", label: n}
  chain:   {smiles: "[*:1]C[CH]c1ccccc1", chain_ends: [1], abbreviate: [Ph]}   # ~~CH2–CH(Ph)•
steps:
  - {from: styrene, to: ps, coefficients: {styrene: n}}
```

Examples: `examples/m7/m7_polymers_x1.0.yaml`, `examples/m7/m7_scheme_x1.0.yaml`,
`examples/m7/m7_raft_x1.0.yaml`, `examples/m7/m7_propagation_x1.0.yaml`.

| Key | Type | Meaning |
|---|---|---|
| `species.<name>.polymer` | `{units, start, end, kind, label, ratio, crosslink}` | In place of `smiles` / `molfile`. |
| `units` | list | SMILES with two `*`, the first the head (drawn on the left), the second the tail; a string or `{smiles, label, bracket, repeats}` (label: block copolymers only). Atom maps must be unique across start, units and end. |
| `start` / `end` | SMILES with one `*` | An end group (its bond to the chain). Without one, the chain end is a bare bond. |
| `kind` | `homo` (default) \| `random` \| `block` | `homo`: one unit. `random`: one bracket pair round all units, a slash across each bond between them, optional `ratio` caption centered below. `block`: a bracket pair per unit; default subscripts m, n or l, m, n. |
| `label` | text | The subscript of `homo` / `random` (default n). Letters are set italic, digits and signs regular. |
| `units[].bracket: false` | bool | Block copolymers: a unit between two blocks drawn without brackets or subscript, for explicit atoms joining them (the adduct above; `labels: {15: Z}` at the spec level draws its Z). Not on the first or last unit: give those atoms as `start` / `end`. |
| `species.<name>.chain_ends` | list of atom-map numbers | On a SMILES species: draw these `[*:k]` atoms (one bond each) as wavy chain ends. Electron bookkeeping treats `*` as R. |
| `steps[].coefficients` | map: reactant → text | *n* before a monomer (`{styrene: n}`): `schemes.md`. |
| `species.<name>.loop` | `{text, smiles, side, direction}` | A propagation loop (below). |

- **Layout:** the backbone horizontal, head left, pendants below, running on through `start` /
  `end` along their longest chain. Bonds crossing a bracket are stretched where the bracket would
  crowd the unit. `bond_lengths` (`species.md`) lengthens one further: on a polymer a bond between
  units keeps its rise and the units stay level (the way to lengthen a random copolymer's slashed
  bond).
- Not with `kekule`, `orientation`, `lewis`, `chair` or `align_to`; a polymer aligns to nothing.
- Not in a step with curved `arrows` or a resonance step (its atoms sit inside the brackets). For a
  mechanism on a chain, draw it as a SMILES species with `chain_ends`
  (`[*:1][CH2:2][CH:3]c1ccccc1`, `chain_ends: [1]`), as `examples/m7/m7_propagation_x1.0.yaml` does.
- `formula:` gives the repeat unit's formula on a homopolymer only (`formula.md`).

## Nested repeats, grafts, crosslinks

```yaml
species:
  nested:                                  # –[C(O)NH(CH2)6NHC(O)–(OCH2CH2)m–O]n–
    polymer:
      units:
        - smiles: "*C(=O)NCCCCCCNC(=O)[O:1][CH2:2][CH2:3]O*"
          repeats: [{atoms: [1, 2, 3]}]    # label m, shape round (defaults)
  graft:                                   # a PS block, then a block carrying a PS graft
    polymer:
      kind: block
      units:
        - {smiles: "*CC(*)c1ccccc1", label: x}
        - {smiles: "*CC(*)[CH:4](c1ccccc1)[CH2:5]*", label: y, repeats: [{atoms: [4, 5]}]}
  poegma:                                  # a PEG graft ending in CH3 (end: the end group's first atom)
    polymer:
      units:
        - smiles: "*CC(C)(*)C(=O)O[CH2:1][CH2:2][O:3][CH3:4]"
          repeats: [{atoms: [1, 2, 3], end: 4}]
  crosslinked:                             # two styrene / DVB chains joined through the ring
    polymer:
      kind: random
      units: ["*C(c1ccccc1)C*", "*CC(*)c1cc[c:8]cc1"]
      crosslink:
        polymer: {kind: random, units: ["*C(c1ccccc1)C*", "*C[CH:9]*"]}
        bond: [8, 9]
```

Examples: `examples/m7/m7_polymers_2_x1.0.yaml`, `examples/m7/m7_graft_end_x1.0.yaml` (graft end groups).

- `repeats` (on a unit): `[{atoms, label, shape, end}]`, a repeat inside the unit with its own brackets
  and subscript (default `m`). `atoms`: map numbers in the unit's SMILES; branches off them that
  hold no `*` and don't come back to them belong to the repeat too (the graft's phenyl above needn't
  be mapped). Exactly two bonds must leave it. `shape`: `round` (default, parentheses) or `square`.
  - On the unit's backbone it is **nested**: its brackets sit between the unit's. It can't reach
    the unit's head or tail `*` (leave an atom between them).
  - Off the backbone it is a **graft**: drawn straight down from its backbone atom as a zigzag, its
    brackets across the branch, its subscript at the lower bracket's right end. Its free end is a
    further `*` in the unit, bonded to the repeat: a unit's first two `*` are its head and tail, any
    further `*` a graft's free end. Or an end group: `end` is the map number of its first atom
    (bonded to the repeat), and that atom's branch is drawn after the bracket; its terminal carbons
    are labeled (H₃C), since a bare line end reads as a free end. For OMe, end on the C after the
    repeat's O, or let `abbreviate: [OMe]` take an end group's O–CH₃. The backbone atom carries the
    graft and at most one other side group (a methacrylate's methyl). Not on a backbone through a ring.
  - A unit with repeats can't be `bracket: false`; repeats can't share atoms.
- `crosslink: {polymer, bond}`: a second chain (a `polymer` of any kind, with its own units, ends,
  labels and ratio, no crosslink of its own) drawn below the first, joined by one bond between map
  numbers `bond: [a, b]` (`a` in the first chain's units, `b` in the second's; not in a start or end
  group). The link is drawn straight down; a link atom written as a bracket atom gives up its radical
  or one H for the bond (`[c:8]`, `[CH:9]`).
  - Two block copolymers with as many blocks, linked block k to block k, get their brackets lined up
    block by block (`examples/m7/m7_crosslink_block_x1.0.yaml`: PS-*b*-PMMA through DVB, PMA-*b*-PEA
    through MBAm). Otherwise (different block counts, a block chain on a random one, block 1 linked
    to block 2) each chain keeps its own brackets.
  - A link atom at the end of a chain of atoms (MBAm's second C=O) is drawn as a vertex like the start, the
    atom before it bent to fit. The linking group is centered between the chains (its two bonds to them equally
    long), and a bracket stops short of it where its lip would meet it.
  - Only one bond: for two crosslinks between the chains, draw one and say so in a caption.

## Propagation loop (`loop`)

```yaml
species:
  radical: {smiles: "...", loop: {smiles: "C=CC(=O)OC", text: "*k*_p"}}   # the monomer drawn
  chain:   {smiles: "...", loop: {text: ["M", "*k*_p"], side: bottom}}
```

A small circular arrow beside the species for a step that gives the species back (Pₙ• + M →
Pₙ₊₁•, RAFT), its `text` (richtext, a line or a list) outside it; `smiles` draws the monomer as a
structure beyond the text, in place of "M". Over the radical when the species has one radical atom.
`side`: top (default; on a cycle's circle, the side facing away from the center), bottom, left,
right; `direction`: clockwise (default) or counterclockwise. The structure, not the loop, is
centered on the row. Not on a resonance contributor or a mechanism step's species. Example:
`examples/m7/m7_raft_main_x1.0.yaml`.
