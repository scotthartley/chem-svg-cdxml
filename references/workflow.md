# From a request to a mechanism (worked example)

The procedure in SKILL.md "Mechanisms", applied to: *"Draw the full arrow-pushing mechanism for
the nitration of benzene with HNO3 and H2SO4."* Keys, endpoints and overrides:
`references/schema/mechanisms.md`; resonance and rows: `references/schema/rows.md`. Commands are `uv run --project <repo> python
<repo>/scripts/<script>`.

## Minimal spec (SN2)

The smallest mechanism spec: hydroxide displaces bromide from methyl bromide. Every atom an
arrow touches has a map number, kept from reactants to products.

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
      - {from: "lp(1)", to: "between(1,2)"}            # type: two_electron (default) | fishhook
      - {from: "bond(2-3)", to: "atom(3)"}
overrides:
  arrows: [{step: 1, index: 1, bow: right}]           # index counts the step's arrows from 0
```

The rest of this page builds a larger mechanism step by step.

## 1. Steps in words

1. HNO3's OH takes H+ from H2SO4 (lp of O4 to H10; the O9–H10 bond goes to O9).
2. The protonated acid loses water (lp of O3 forms N=O; the N–O4 bond goes to O4).
3. Benzene's C11=C12 bond attacks N; one N=O goes to O1. The sigma complex is a cation.
4. Resonance: the + moves 12 → 14 → 16 (bond 13=14 to 12–13, then 15=16 to 14–15).
5. HSO4⁻ takes H17 from C11; the C11–H17 bond forms C11=C16.

## 2. Map numbers, once

| Atom | Map | Atom | Map |
|---|---|---|---|
| HNO3 O (=O) | 1 | H2SO4 O, S, O, OH | 5, 6, 7, 8 |
| HNO3 N | 2 | H2SO4 O–H oxygen | 9 |
| HNO3 O⁻ | 3 | the H that moves (step 1) | 10 |
| HNO3 OH oxygen | 4 | benzene C1…C6 | 11…16 |
| the ring H that leaves | 17 | | |

Map every atom an arrow touches and every H that moves (`[H:10]`, `[H:17]`). Map the other
atoms too when they are few: an unmapped atom in a product can't be matched, and the message is
harder to read. Keep the numbers for the whole scheme.

## 3. Reactants and arrows

```yaml
preset: acs1996
species:
  nitric:   {smiles: "[O:1]=[N+:2]([O-:3])[OH:4]"}
  sulfuric: {smiles: "[O:5]=[S:6](=[O:7])([OH:8])[O:9][H:10]"}
  benzene:  {smiles: "[CH:11]1=[CH:12][CH:13]=[CH:14][CH:15]=[CH:16]1"}
steps:
  - from: [nitric, sulfuric]
    over: [sulfuric]                  # only gives a proton: drawn above the arrow
    to: [nitric_h, bisulfate]
    omit: [bisulfate]                 # the next step doesn't take it
    arrows:
      - {from: "lp(4)", to: "between(4,10)"}
      - {from: "bond(9-10)", to: "atom(9)"}
  - from: nitric_h
    to: [nitronium, water]
    omit: [water]
    above: "−H2O"                     # a loss worth noting (below: under a → with a reagent above it)
    arrows: [...]
  ...
```

Benzene needs no `[H:17]`: the H appears in the sigma complex, where it is written as an atom.

`validate.py` prints a `note:` for each product of a multi-step mechanism that is drawn and
never used again (not a radical: a chain mechanism's carrier stays; see "A product that
disappears" below).

## 4. Rough products, then paste the suggestions

Write each product as any SMILES with the right map numbers, then
`validate.py --suggest spec.yaml` prints what the arrows give:

```
step 1 (nitric, sulfuric ->): the arrows give (paste them if they are the products you meant; if not, fix the arrows):
  suggested: nitric_h: {smiles: "[O:1]=[N+:2]([O-:3])[O+:4]([H:10])[H]"}
  suggested: bisulfate: {smiles: "[O:5]=[S:6](=[O:7])([OH:8])[O-:9]"}
```

Paste them, step by step (each step's products are the next step's reactants). For a
resonance step the suggestion is the next contributor.

## 5. Check atoms

`render.py spec.yaml --out DIR --maps` writes `spec_maps.png` with each map number beside its
atom. Use it to check that each arrow starts where you meant, and to decide orientations.

## 6. Orient, render, inspect

```yaml
  nitric:  {smiles: "...", orientation: {flip_h: true}}    # OH toward sulfuric acid's H
  benzene: {smiles: "...", orientation: {rotate: 180}}     # C11=C12 toward the nitronium
steps:
  - new_row: true                                          # row B: a new sequence
    from: [benzene, nitronium]                             # nitronium again: drawn as a copy
    ...
  - from: [sigma_c, bisulfate]                             # omitted in step 1: drawn here, over the arrow
    to: [nitrobenzene, sulfuric]                           # sulfuric again: regenerated
    omit: [sulfuric]
```

Orient only the first species of each sequence and separate reactants; products follow their
reactants. The approved result is `examples/m4/m4_nitration_x1.0.yaml` (written there with `_2`
copies; reusing the names gives the same drawing). At acs1996 it takes three rows (504 pt);
that is expected.

## Common mistakes

- **Changing the preset to make rows fit.** Rows wrap at 504 pt; a long mechanism takes three
  rows, and the products alone on the last row are fine.
- **Brute-force override loops.** Try the other `bow` once, then `tail_side`, then turn a
  species. Past the retry budget (SKILL.md, Adjust), deliver and report the arrow.
- **Unmapped atoms in a product that an arrow changed.** Map every atom an arrow touches, on
  both sides; the mismatch message lists the map numbers found on one side only.
- **A carbanion or other carbon with lone pairs drawn without a label** (C≡N⁻): its dots sit
  on the bonds. `show_carbons: [n]` labels it; the validator says so.
- **The H that moves, drawn too early.** Write `[H:17]` only where the H is an arrow end or
  changes partner; on benzene it would be drawn as a stray H.
- **A partner on the far side.** A reactant without `orientation` is mirrored automatically
  when its arrow atoms sit on the far side from their partner in the row. If an arrow still arcs
  over a whole molecule (the atom faces up or down, or the species is aligned), swap the
  reactants (`from: [b, a]`) or orient the species yourself, and check with `--maps`. Any
  `orientation` (even `{flip_h: false}`) turns the automatic mirror off.
- **A product that disappears.** A product the next step doesn't take (water, HSO4⁻, AcOH)
  drawn and never used again leaves the reader looking for it, and the next step's curved
  arrows have to reach across it. Omit it as SKILL.md "Mechanisms" step 5 says.
- **Pasting a suggestion that looks wrong.** The suggestions are what the arrows give. If
  they show odd charges (`[OH+:1]`, `[CH3-:2]`), the arrows are wrong, not the products: a
  new bond is `to: between(a,b)`, while `to: atom(b)` makes a lone pair on b.
- **Fighting the pass-through hook.** A C–H → C–C arrow forming a π bond (E2, the sigma
  complex's deprotonation) has no room on its own side, so by default it passes *through* the
  target bond and curls back onto it. That is the intended drawing (a user choice), and the
  validator accepts it on purpose. Don't spend overrides on it; only the head may not touch a bond.
- **Which H moves.** On a CH₂/CH₃, the H written as `[H:n]` is drawn where the SMILES puts it.
  To choose which drawn H is the mapped one (anti to the leaving group in E2), write all of the
  carbon's H explicitly with the mapped one last (`[C:3]([H])([H])[H:2]`), then orient the species.
- **A bracket H count left in.** Writing one H as an atom means removing it from the bracket:
  `[C:11]([H:17])`, not `[CH:11]([H:17])` (the validator names the atom).
