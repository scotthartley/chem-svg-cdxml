# Mechanisms (curved arrows)

A step's `arrows:` lists its curved arrows, drawn on the step's reactants. The minimal SN2 spec,
a worked example and common mistakes are in `references/workflow.md`; a full mechanism is
`examples/m4/m4_nitration_x1.0.yaml`. Steps, conditions and omitted products: `schemes.md`.
Resonance and rows: `rows.md`.

```yaml
species:
  hydroxide: {smiles: "[H][O-:1]"}
  mebr:      {smiles: "[CH3:2][Br:3]", show_carbons: terminal}
  methanol:  {smiles: "[OH:1][CH3:2]", show_carbons: terminal}
  bromide:   {smiles: "[Br-:3]"}
steps:
  - from: [hydroxide, mebr]
    to: [methanol, bromide]
    arrows:
      - {from: "lp(1)", to: "between(1,2)"}
      - {from: "bond(2-3)", to: "atom(3)"}
overrides:
  arrows: [{step: 1, index: 1, bow: right}]
```

| Key | Type | Meaning |
|---|---|---|
| `steps[].arrows[].type` | `two_electron` (default) \| `fishhook` | Moves 2 or 1 electrons. |
| `steps[].arrows[].from` | endpoint | `lp(n)`: a lone pair of atom n (not for fishhooks). `bond(a-b)`, `bond(a=b)`, `bond(a#b)`: the bond, whose order must be as written. `electron(n)`: n's unpaired electron. |
| `steps[].arrows[].to` | endpoint | `atom(n)`: the electrons become nonbonding on n. `between(a,b)`: a new bond, or one order more. |
| `steps[].arrows[].color` | colour | The arrow's ink (`highlight.md`); default black. |
| `steps[].over` | list of names | Reactants drawn above the arrow (`rows.md`): an acid or base that only gives or takes a proton. |
| `species.<name>.show_lone_pairs` | list of map numbers | Also draw these atoms' lone pairs (all of them). |
| `species.<name>.triplet` | list of atom ids (map number, else 1-based index) | Carbenes / nitrenes kept as triplets: two unpaired electrons (two dots, `electron(n)`). Each must be written with two unpaired electrons (`[C]`, `[CH2]`, `[N]`). Unlisted ones are singlets. |
| `overrides.arrows[]` | `{step, index, …}` | Adjust one arrow (Overrides, below). |

## Map numbers

Map numbers are atom identities. They must be unique among a step's reactants (and among its
products) and keep the same atom across steps. H atoms that move must be atoms in the SMILES
(`[H:4]`). A SMILES atom with one H written as an atom gets its other H's as unmapped atoms
(`[H:4][CH2:3]` draws three C–H bonds, `C[OH+:3][H:4]` two O–H bonds), so write only the H that
moves, and take it out of the bracket count (`[C:11]([H:17])`, not `[CH:11]([H:17])`). An arrow
can't start or end inside an abbreviation; a heteroatom whose group merges into its label (the O
of OTf, OTBS) stays an atom and can be an arrow end.

## Electron bookkeeping

All of a step's arrows apply at once to the reactants taken together. The result must equal the
declared products, compared as canonical SMILES with atom maps, charges and radicals (H atoms
implicit, stereo dropped). These are errors: a source without the electrons (no lone pair, no such
bond or the wrong order written, no radical); a fishhook from a lone pair; a bond left with an odd
number of electrons; more than 8 electrons around a second-row atom or more than 2 around H; a
duplicate map number; an endpoint that doesn't resolve. Passing proves internal consistency, not
that the mechanism is right.

On a mismatch the message names map numbers found on one side only, and `validate.py` prints what
the arrows do give, one paste-ready line per molecule, named after the declared product it shares
the most atoms with (`?`: none does, so add a species):

```
step 1 (hydroxide, mebr ->): the arrows give (paste them if they are the products you meant; if not, fix the arrows):
  suggested: methanol: {smiles: "[OH:1][CH3:2]"}
  suggested: bromide: {smiles: "[Br-:3]"}
```

`validate.py --suggest` prints these for every step with arrows (and for each resonance list, the
next contributor), passing or not. The SMILES keep map numbers, charges, radicals, mapped H atoms
and the Kekulé form the arrows made. So the usual way to write products is: write the reactants and
arrows, put rough products, and paste the suggestions. Odd charges in a suggestion (`[OH+:1]`,
`[CH3-:2]`) mean the arrows are wrong: a new bond is `to: between(a,b)`, while `to: atom(b)` makes a
lone pair on b.

## Checking atoms and arrows

`render.py --maps` writes `<stem>_maps.png`: the drawing with each mapped atom's number beside it in
red, to check which atom is which before choosing arrows, `orientation` and overrides. It never
changes the SVG. `render.py` also prints each curved arrow's `bow` (the side it leaves toward),
the side its head came in from (`approach`), and `(S)` for an S-shaped arrow, so an override starts
from the default.

## Overrides

`overrides.arrows: [{step, index, …}]` adjusts arrow `index` (0-based, counting the step's arrows;
in a resonance step, across its lists in order) of step `step` (1-based). No coordinates:

- `bow: left | right`: the side of the tail → head direction it leaves toward.
- `tail_side: top | right | bottom | left`: which lone pair or radical the tail leaves (a radical
  is drawn on that side if it is free).
- `approach: top | right | bottom | left`: the side of the target the head comes in from (for a
  bond target, the side of the bond).
- `bulge`: 0.1–2, the curve's handle lengths × this (1 is automatic; smaller is flatter).

An override setting `approach` or `bulge` is kept as given. Try the other `bow` once, then
`tail_side`, then turn a species (`orientation`) or swap the reactants (`from: [b, a]`).

## Drawing (automatic)

- **Dots:** lone pairs are drawn on lp tails, on arrow targets (the atoms in `atom(n)` and
  `between(a,b)`), on atoms that gain a pair (Br⁻ after SN2), and on `show_lone_pairs`. So one
  species can look different from step to step (Br· with its pairs as a reactant, bare as a
  product): give it `show_lone_pairs` wherever it appears for one look. The pair an
  arrow leaves faces the arrow's target; arrows work around the other pairs. Radicals are always
  drawn. A carbanion or other carbon with lone pairs at a chain end (C≡N⁻) needs a label
  (`show_carbons: [n]`), or its dots sit on its bond; an internal one (an enolate's α-carbon) is
  drawn unlabeled, its pair and sign in the open angle (`show_carbons` takes end carbons only).
- **Carbenes and nitrenes:** an atom written with two unpaired electrons (`Cl[C]Cl`, `[CH2]`,
  `c1ccccc1[N]`) is a singlet: one more lone pair, always drawn, and an arrow can start there as
  `lp(n)`. List it in `triplet:` for two unpaired dots (`electron(n)` fishhooks). Arrows that form a
  carbene leave a singlet (α-elimination); a product in `triplet:` then fails validation. A carbene
  on a line end needs `show_carbons`.
- **Curved arrows** bow away from their species, or upward over the row, and are placed to cross as
  little as possible. A two-electron `between` across species points at the atom that isn't the
  source; a fishhook `between` points at the midpoint, where the bond forms. A C–H → C–C arrow
  forming a π bond (E2, a σ complex's deprotonation) passes *through* the target bond and curls
  back onto it: that is the intended drawing, accepted by the validator. On a chair or another ring
  it may also cross the shared atom's ring bond that lies between the two bonds (the E2 in
  `examples/m3/m3_e2_chair_x1.0.yaml`): also intended, and not reported.
- **Facing:** a reactant without `orientation` whose arrow atoms sit on the far side from their
  partner is mirrored to face it. Any `orientation` (even `{flip_h: false}`) turns this off.
- **Checks** (`validate.py`): curved arrows crossing bonds, labels, charges, dots, other curved
  arrows, reaction arrows, conditions or numbers (a stroke may pass over a plus sign, a head may not touch one); a curved arrow passing close to
  a reaction arrow (try the other `bow:`); heads and tails too close to a label; dots overlapping
  bonds, labels, charges or each other.
