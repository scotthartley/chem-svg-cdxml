# Scheme spec schema

Validated by `src/chem_svg_cdxml/spec.py` (pydantic). Unknown keys are errors. Sections: schemes
(one row of species, plus signs, reaction arrows with conditions, compound numbers); mechanisms
(curved arrows, lone pairs, radicals); resonance, sequences and rows; catalytic cycles; single
species (every species key; a spec without `steps` draws its species side by side), with salts,
bracketed ions, the formula check, highlighting, transition states, polymers, chairs, bridged
bicyclic cages and Lewis structures; drawn conventions. Read one section at a time: `grep -n '^#'` on this file lists them.

## Compatibility

This is schema 1, read by every chem-svg-cdxml 1.x. A spec that validates on 1.0 validates on
every 1.x and draws the same, up to the corrections below.

- **1.x may:** correct a style value against a ChemDraw measurement (noted in `CHANGELOG.md`);
  add keys; add errors for combinations that drew wrongly.
- **1.x won't:** rename or remove a key (only in schema 2 / release 2.0, after a 1.x release has
  accepted the old key with a warning); change a default that moves an approved render without a
  `CHANGELOG.md` entry.

| Key | Type | Meaning |
|---|---|---|
| `schema` | whole number ≥ 1 (default 1) | The schema the spec is written for, at the top level of any spec (scheme, mechanism, resonance, cycle, polymers, single species). A higher number than this version reads is an error: `this spec needs schema 2; this chem-svg-cdxml supports schema 1: upgrade chem-svg-cdxml to draw it`. |

**Deprecated keys** (`DEPRECATED_KEYS` in `spec.py`; none in schema 1 so far) still work: the
spec is read with the new key, and `validate.py` prints `deprecated: <old> → use <new>` (e.g.
`deprecated: steps.2.old_key → use steps.2.new_key`). Giving both the old and the new key is an
error. Update the spec when you see one.

## Schemes

```yaml
preset: acs1996            # acs1996 (default) | acs1996_x0.8 | acs1996_x0.6 | path/to/own.yaml
species:
  ester:    {smiles: "COC(=O)c1ccc(O)cc1", abbreviate: [OMe], orientation: {rotate: 120}}
  bnbr:     {smiles: "BrCc1ccccc1", orientation: {rotate: 0}}   # drawn and numbered: only when the user asks (else "BnBr" over the arrow)
  ether:    {smiles: "COC(=O)c1ccc(OCc2ccccc2)cc1", abbreviate: [OMe, OBn]}
  alcohol:  {smiles: "OCc1ccc(OCc2ccccc2)cc1", abbreviate: [OBn]}
  benzene:  {smiles: "c1ccccc1", align: false}
steps:
  - {from: [ester, bnbr], to: ether, above: K2CO3, below: "acetone, reflux"}
  - {to: alcohol, above: LiAlH4, below: ["THF, 0 °C", "2 h"]}      # from: the previous `to`
  - {to: benzene, stages: ["*n*-BuLi, THF, −78 °C", "H3O+"]}       # "1. …" above, "2. …" below
numbers: {ester: 1, bnbr: 2, ether: 3, alcohol: "4a"}
align: auto                # or false: every species on its own layout
```

| Key | Type | Meaning |
|---|---|---|
| `steps[].from` | name or list | Reactants. Required in the first step; later steps default to the previous step's `to`. It starts with the previous step's first drawn product (then any more of its drawn products, in order). Further names are added reactants (`[alcohol, X]` draws "+ X" before the arrow; above the arrow in a mechanism step). A product the next step doesn't take should be omitted (`omit`), not left drawn. |
| `steps[].to` | name or list | Products (a list gets plus signs). |
| `steps[].omit` | list of names | Products of `to` that the electron bookkeeping uses but the drawing leaves out (water lost, the conjugate acid/base of a reagent drawn over the arrow, the acid/base regenerated in the last step). At least one product stays drawn; no `numbers:` on them. See "Omitted products" below the table. |
| `steps[].above` / `below` | string or list | Conditions, one string per line, centered on the arrow. A line too wide for the row wraps (**Wrapped conditions** below). |
| `steps[].stages` | list of ≥ 1 strings | Numbered stages, left-justified: the first ⌈n/2⌉ above, the rest below (2 → "1." / "2."; 3 → "1.", "2." / "3."). Exclusive with above/below. |
| `steps[].arrow_type` | `forward` (default) \| `equilibrium` \| `equilibrium_products` \| `equilibrium_reactants` \| `retro` \| `no_reaction` \| `no_reaction_hash` | The step's arrow: → , balanced ⇌, or unbalanced ⇌ with the long shaft pointing to the favored side (products: right; reactants: left). Equilibrium conditions sit above and below the outer shafts, centered on the arrow (style-spec.md §3.6). Not on resonance steps. Works with `stages` and curved `arrows` (a reversible proton transfer). **Retrosynthesis and failed reactions** below. |
| `arrow_head` | `standard` \| `large` | Head of every reaction, equilibrium and ↔ arrow. Default: the preset's (`large` at ×1.0, `standard` at ×0.8 and ×0.6; style-spec.md §3.1). `standard` at ×1.0 matches ChemDraw's default head. Curved arrows are unaffected. |
| `steps[].coefficients` | map: reactant → text | Drawn before that reactant, its ink centered on the arrow axis (`{styrene: n}` for *n* styrene → polystyrene; letters italic and digits regular, as the bracket subscript; richtext markup such as `"*n*"` is kept as written; style-spec.md §17). A free caption in the CDXML. |
| `numbers.<name>` | int or string | Bold compound number under the species, on one shared baseline. |
| `species.<name>.abbreviate` | list | Collapse these terminal groups to labels: any key of the registry (`src/chem_svg_cdxml/data/abbreviations.yaml`: groups Me, Et, *i*-Pr, *t*-Bu, Ph, Bn, Cy, Mes, Ac, Bz, Piv, Boc, Cbz, Fmoc, Ts, Ms, Tf, TMS, TES, TBS, TIPS, TBDPS, MOM, MEM, SEM, THP, PMB, …; formulas OMe, OAc, OTf, OTs, OTBS (a group on O can be named either way: `[TBS]` or `[OTBS]`), NHBoc, NMe2, N3, NO2, CO2Me, CO2*t*-Bu, CHO, CF3, CN, B(OH)2, Bpin, SnBu3, …; ligands PPh3, PMe3, PCy3, P(*t*-Bu)3, P(*o*-tol)3, bonded to the metal, `<-` included) or of the spec's `abbreviations:`. A group whose bond leaves to the right is set right-justified in reversed text (MeO, MeO₂C, TfO, BocHN, (HO)₂B, Me₃P; one-token names such as Boc, *t*-Bu, N₃ keep their text). A **group** collapsed on a heteroatom merges into its label (composition: TBS on O → OTBS, Ts on a ring N → NTs with Ts beside, above or below N, Bu ×3 on Sn → SnBu₃); a d-block metal keeps its groups. A free anion is one charged label, right-justified: `[O-]S(=O)(=O)C(F)(F)F` with `[OTf]` (or `[Tf]`) → TfO⁻, likewise AcO⁻, TsO⁻, MsO⁻; its O stays an arrow end (`lp(k)`, `atom(k)`). |
| `species.<name>.align` | bool (default true) | A product takes the orientation of the species it is drawn from (of several sources, the one it shares the largest unchanged part with). Shared atoms: atom maps (≥ 2 common maps, plus the unmapped atoms around them), else the maximum common substructure (with fewer than 3 atoms in common, a small species whose one end atom changed, CH₃CH₂Br → CH₃CH₂N₃, matches with the new group in the old one's place). **Pin**: when ≥ 3 connected shared atoms keep their neighbor count, those keep the reference's coordinates exactly; with no such group, all shared atoms do (a trigonal center turning tetrahedral). **Orient**: if pinning would bend an sp atom, stretch a bond or crowd an acyclic atom's bonds, the species gets its own layout, turned (or mirrored) the way its shared atoms point in the reference and snapped to the 30° grid. `false` = own layout, auto-oriented. Molfile species keep their layout unless `align_to` is set. |
| `species.<name>.align_to` | name | Align to this species instead (it must be drawn earlier). |
| `species.<name>.chicken_foot` | bool (default true) | `false` keeps CoordGen's layout round acyclic centers with three terminal heavy atoms (the chicken-foot rule below): e.g. a drawn-out H₂SO₄ (H on one O) shown like bisulfate, the four O's on a cross. |
| `abbreviations` | map: key → `{smiles, kind, text, reversed, nickname}`, or a path / list of paths and maps | A path is a YAML file of the same map, relative to the spec (a project's shared groups, `references/extending.md`); a list merges in order. The spec's own abbreviations, added to the registry (same key: replaces it). `smiles` has one `*` (the bond to the rest); none for a text label. `kind`: `group` (merges into a heteroatom's label: O + Xyz → OXyz), `formula` (default with smiles) or `text` (default without). `text`: richtext markup (`*t*-Bu`, `L_*n*`); `reversed`: the right-justified text where the token rule is wrong (a key with a part that is neither a group nor an element must give it, or the validator fails). `nickname: true` writes it as a ChemDraw Nickname. Example: `examples/m1/m1_abbrev2_x1.0.yaml`. |
| `align` | `auto` \| `false` | `false` turns alignment off for the whole scheme. |
| `labels` | map number → symbol | Draw a generic atom (X, Y, R, Nu, R′ as `R'`): `labels: {9: X}` draws atom 9 as X in every species. Write a real element with the same bonds, H count and electrons as its stand-in in the SMILES (`[Cl:9]` for a radical X·, `[H:6][Cl:9]` for HX); the electron bookkeeping uses the stand-in. Each map number must be on some atom. A registry **text** label (L, Ln → Lₙ, dppf, XPhos, IPr, Ar; or one the spec defines without SMILES) on an atom without H is drawn as an abbreviation with no chemistry: `[*:1][Pd]...` with `labels: {1: dppf}`. |

**Retrosynthesis and failed reactions** (style-spec.md §3.8). `arrow_type: retro` draws ⇒: write the step
from the target to its precursors (`{from: target, to: [synthon_a, synthon_b], arrow_type: retro}`); its
conditions (a disconnection label, "FGI") sit above and below the outer shafts, clear of the chevron.
`no_reaction` draws → crossed out (×) on the middle of the arrow, `no_reaction_hash` → with two slashes (//);
their conditions keep clear of the mark. Both take the `arrow_head` variant (ChemDraw's ⇒ 1200 / 600 and
no-reaction 1500 / 1000). Neither may carry curved `arrows` (a mechanism step's arrow is → or ⇌), and neither
works in a cycle (`cycle.steps[].arrow_type`: forward or equilibrium only). A no-reaction step's `to` is the
product that does not form, drawn after the crossed arrow; leave it out of `numbers:`. Example:
`examples/m2/m2_retro_x1.0.yaml`.

**Omitted products.** Write a loss on the arrow yourself if it matters (`above: "−H2O"`;
`below: "−AcO−"` under a → arrow with a reagent drawn above it), never below an equilibrium
arrow, where it reads as the reverse direction (the validator notes it). The conjugate of an
`over` reagent needs no text: reagents over the arrow aren't balanced. A later step that names
an omitted product adds it as a reactant (drawn there for the first time).

An aligned species can't also set `orientation` (set `align: false` to orient it yourself). A
species named again is drawn again as a copy (see "repeated names" under Resonance, sequences, rows).

### Conditions text

| Input | Drawn |
|---|---|
| `K2CO3`, `Pd(PPh3)4`, `CH2Cl2`, `C12H25` | digits after a letter or `)` are subscripts |
| `H3O+`, `Cl−` (U+2212) | a trailing `+` / `−` after a formula is a superscript; a `-` or `–` there (`Br-`, `Br–`) is an error: type `−` (or `'Br\-'` for a dash) |
| `*n*-BuLi` | `*…*` is italic |
| `hν`, `hν, ISC` (ν is Greek nu, U+03BD) | light is always italic, with no markup (`'\hν'` keeps it upright) |
| `'SN\2'`, `'\*'` (YAML single quotes) | `\` escapes the next character (set plain) |
| `0 °C`, `−78 °C`, `(4:1)`, `1,4-dioxane`, `12 h`, `n-BuLi` | unchanged (ASCII `-` is a hyphen) |

### Layout (automatic, style-spec.md §3)

Structures sit on the arrow axis by their ring centers when every structure in the row has a
ring (the ring nearest each one's ink center), else by their ink centers. A structure whose rings
are stacked across its ink center (2-chloro-3-phenylpyrazine drawn upright: the nearest ring on
the other side less than 2.5 times as far as the nearest ring) sits by its ink center, so it isn't
hung from one ring; arrows grow to fit their widest line; numbers share a baseline. SVG groups (editor
layers): `species-<name>`, `plus-<i>`, `arrow-step-<n>`, `conditions-step-<n>` (with `-above`,
`-below`), `numbers` (with `number-<name>`). `scripts/validate.py` checks the schema, the
chemistry, and overlaps.

## Mechanisms

A step's `arrows:` list its curved arrows, drawn on the step's reactants; the minimal SN2 spec
and a worked example are in `references/workflow.md`, a full mechanism in `examples/m4/m4_nitration_x1.0.yaml`.
`overrides.arrows` (below) adjusts one arrow: `{step: 1, index: 0, bow: left, bulge: 0.6, tail_side: top}`.

| Key | Type | Meaning |
|---|---|---|
| `steps[].arrows[].type` | `two_electron` (default) \| `fishhook` | Moves 2 or 1 electrons. |
| `steps[].arrows[].from` | endpoint | `lp(n)`: a lone pair of atom n (not for fishhooks). `bond(a-b)`, `bond(a=b)`, `bond(a#b)`: the bond, whose order must be as written. `electron(n)`: n's unpaired electron. |
| `steps[].arrows[].to` | endpoint | `atom(n)`: the electrons become nonbonding on n. `between(a,b)`: a new bond, or one order more. |
| `steps[].arrows[].color` | colour | The arrow's ink: a palette name, a CSS colour name or `'#RRGGBB'` (Highlighting); default black. |
| `species.<name>.show_lone_pairs` | list of map numbers | Also draw these atoms' lone pairs (all of them). |
| `species.<name>.triplet` | list of atom ids (map number, else 1-based index) | Carbenes / nitrenes kept as triplets: two unpaired electrons (two dots, `electron(n)`). Each must be written with two unpaired electrons (`[C]`, `[CH2]`, `[N]`). Unlisted ones are singlets. |
| `overrides.arrows[]` | `{step, index, …}` | Adjust arrow `index` (0-based) of step `step` (1-based): `bow: left\|right` (the side of the tail → head direction it leaves toward; an S ends on the other side), `tail_side: top\|right\|bottom\|left` (which lone pair or radical the tail leaves; a radical is drawn on that side if it is free), `approach: top\|right\|bottom\|left` (the side of the target the head comes in from; for a bond target, the side of the bond), `bulge` (0.1–2: the handle lengths × this; 1 is automatic, smaller is flatter). `curvature` and `shape` are retired: validate.py names their replacements. An override setting `approach` or `bulge` is the user's shape: the square-exit check leaves it alone. No coordinates. |

Map numbers are atom identities. They must be unique among a step's reactants (and among its
products) and keep the same atom across steps. H atoms that move must be atoms in the SMILES
(`[H:4]`). A SMILES atom with one H written as an atom gets its other H's as unmapped atoms
(`[H:4][CH2:3]` draws three C–H bonds, `C[OH+:3][H:4]` two O–H bonds), so write only the H that moves. An arrow can't start or end inside an abbreviation; a heteroatom whose group merges into its label (the O of OTf, OTBS) stays an atom and can be an arrow end.

### Electron bookkeeping (`electrons.py`)

All of a step's arrows apply at once to the reactants taken together. The result must equal
the declared products, compared as canonical SMILES with atom maps, charges and radicals, with
H atoms made implicit and stereo dropped. These are errors: a source without the electrons
(no lone pair, no such bond or the wrong order written, no radical); a fishhook from a lone
pair; a bond left with an odd number of electrons; more than 8 electrons around a second-row
atom or more than 2 around H; a duplicate map number; an endpoint that doesn't resolve.
Passing proves internal consistency, not that the mechanism is right.

On a mismatch the message names map numbers found on one side only, and `validate.py` prints
what the arrows do give, one paste-ready line per molecule, named after the declared product
it shares the most atoms with (`?`: none does, so add a species):

```
step 1 (hydroxide, mebr ->): the arrows give (paste them if they are the products you meant; if not, fix the arrows):
  suggested: methanol: {smiles: "[OH:1][CH3:2]"}
  suggested: bromide: {smiles: "[Br-:3]"}
```

`validate.py --suggest` prints these for every step with arrows (and each resonance list:
the next contributor), passing or not. The SMILES keep map numbers, charges, radicals, mapped
H atoms and the Kekulé form the arrows made; unmapped H are implicit. So the usual way to write
products is: write the reactants and arrows, put rough products, and paste the suggestions.

`render.py --maps` writes `<stem>_maps.png`: the drawing with each mapped atom's number beside
it in red, to check which atom is which before choosing arrows, `orientation` and overrides. It
never changes the SVG. `render.py` also prints the `bow` each curved arrow got, so an override
starts from the default (`bow: left` when it already bows left changes nothing). It adds the side the head came in from
(`approach`), and `(S)` for an S; its `bow` is the side it leaves toward, since an S ends on the other side.

### Drawing (automatic, style-spec.md §4)

- **Dots:** lone pairs are drawn on lp tails, on arrow targets (the atoms in `atom(n)` and
  `between(a,b)`), on atoms that gain a pair (Br⁻ after SN2), and on `show_lone_pairs`. On a
  labeled atom each pair takes a free side of the element (top, right, bottom, left; sides with
  a bond within 45°, the H run or an NH₃⁺ charge are taken). The pair an arrow leaves faces the
  arrow's target. Arrows never move the other pairs; they work around them. On an unlabeled atom
  pairs and radicals go on largest-gap bisectors. Radicals are always drawn.
- **Carbenes and nitrenes:** an atom written with two unpaired electrons (`Cl[C]Cl`, `[CH2]`,
  `c1ccccc1[N]`) is a singlet: one more lone pair, always drawn, and an arrow can start there as
  `lp(n)`. List it in the species' `triplet:` for two unpaired dots (`electron(n)` fishhooks).
  Arrows that form a carbene leave a singlet (α-elimination); a product in `triplet:` then fails
  validation, since no step makes a triplet. A carbene on a line end needs `show_carbons`.
- **Curved arrows:** a cubic stroke and a filled head (half head for fishhooks). The tail starts
  beyond its lone pair or radical dot, or beside the bond's midpoint. The head stops short of the
  target's label and its dots (above a lone pair, never between its dots), atom center, or (for `between` on an existing bond)
  the bond. A two-electron `between` across species points at the atom that isn't the source.
  A fishhook `between` points at the midpoint, where the bond forms; when a plus sign sits
  there, just past it, and the fishhooks that meet there share a side. Arrows bow away from
  their species, or upward over the row. Chords shorter than a bond curl into loops. Each arrow
  tries both bow sides, every lone pair, each solution for its end, a flatter curve and a tip
  stopped farther out, and the step keeps the combination that crosses the least. If all of those
  clash, it tries nearly straight arcs (so an arrow can reach a carbonyl carbon from the side). Two arrows from one bond go to opposite
  sides. An arrow of at least 1.2 bond lengths whose exit is over 30° off square, or which clashes, becomes a
  curve set by its end directions when a clean one exists: it leaves square (or up to 30° off, when square has no clean curve) and lands exactly on its aim, as a C or an S.
  Those keep clear of bonds, labels and plus signs. Fishhooks that meet land from their shared side, as a C or an S.
- **Groups:** `species-<name>-lone-pairs`, `species-<name>-radicals` (SVG `<circle>`s),
  `curved-arrows-step-<n>` with `curved-arrow-step-<n>-<index>` (a stroked path and a head).
- **Checks** (`validate.py`): curved arrows crossing bonds, labels, charges, dots, other curved
  arrows, reaction arrows, conditions or numbers (not plus signs; an arrow on a reagent over the
  reaction arrow may cross that arrow when its target is below the axis); a curved arrow passing
  within `margin_width` of a reaction arrow without crossing it (the planner avoids it; if one is
  reported, try the other `bow:`); heads and tails closer than `margin_width` to a label; dots overlapping bonds, labels, charges or each other, or a pair
  straddling a bond.

## Resonance, sequences, rows

```yaml
layout: {width: 504}                       # pt; default: the preset's scheme.wrap_width (504 = 7 in)
steps:
  - {from: [nitric, sulfuric], over: [sulfuric], to: [nitric_h, bisulfate], omit: [bisulfate], arrows: [...]}
  - {from: nitric_h, to: [nitronium, water], omit: [water], above: "−H2O", arrows: [...]}
  - {new_row: true, from: [benzene, nitronium], to: sigma_a, arrows: [...]}  # nitronium again
  - resonance: [sigma_a, sigma_b, sigma_c]                        # first = the previous step's first product
    arrows:                                                       # one list per contributor but the last
      - [{from: "bond(13=14)", to: "between(12,13)"}]
      - [{from: "bond(15=16)", to: "between(14,15)"}]
  - {from: [sigma_c, bisulfate], to: [nitrobenzene, sulfuric], omit: [sulfuric], arrows: [...]}
```

| Key | Type | Meaning |
|---|---|---|
| `steps[].new_row` | bool | Start a new sequence on a new row: `from` is required and the chain starts again. |
| `steps[].over` | list of names | Reactants drawn above the arrow of a step with curved `arrows` (their arrows reach them there). Default: a later mechanism step's added reactants. Use it on the first step or a `new_row` step for an acid or base that only gives or takes a proton (`from: [nitric, sulfuric], over: [sulfuric]`). Names must be `from` names the step adds (not kept products); at least one reactant stays inline. |
| repeated names | — | A species named again later in the scheme (in any step) is drawn again: occurrence k is a copy with the id `name~k`, aligned to its own predecessor like any product. `numbers:` apply to the first occurrence. To give a copy its own options, declare it: `species: {"nitronium~2": {smiles: ..., align: false}}`. A copy that is a product drops the original's `orientation` (it aligns). |
| `steps[].resonance` | list of ≥ 2 names | Contributors in square brackets, joined by double-headed arrows. The first must be the previous step's first product (or the step is the first); that step's other products are drawn after the closing bracket ("] + HX"). The next step continues from the last contributor. No conditions. |
| `steps[].arrows` (resonance) | list of lists | List k is drawn on contributor k and must give contributor k + 1. Omit `arrows` for none. `overrides.arrows[].index` counts across the lists in order. |
| `layout.width` | pt | Wrap width. Rows break only between steps; a step too wide for it wraps its conditions (see **Wrapped conditions** below); a unit that still can't fit alone is an error. |

Bookkeeping: contributors keep the first one's atom maps, connectivity (bonds ignoring order,
H counts) and total charge; each arrow list must turn contributor k into k + 1.

Not in a resonance step (schema errors): a `chair` species or a `polymer` species. Contributors
are aligned to each other, and a chair or a polymer aligns to nothing (polymer contributors may
come in a later version; draw the chain as a SMILES species with `chain_ends` meanwhile).

Drawing (style-spec.md §3.4, §4.3):
- **Brackets** enclose every contributor's ink, including its dots and curved arrows; the ↔
  arrows are `resonance.arrow_length` long, `resonance.arrow_gap` from the contributors (their
  curved arrows count). The arrow into the bracket stops `arrow_gap` before it. The next
  step's curved arrows may reach into the bracket.
- **Added reactants in mechanisms:** in a step with curved arrows, the reactants it adds
  (`from` names after the kept products, e.g. the base HSO₄⁻), or its `over` names, are drawn
  above its arrow, not as "+ X", side by side with "+" between them; the arrow lengthens to
  fit them, and conditions above the arrow stack above them. Steps without curved arrows keep
  "+ X". Omitted products are never drawn (nor their "+").
- **Rows:** units (the opening reactants; each step's arrow, conditions and products, with a
  following bracket and the next step's added reactants) fill each row up to `layout.width`.
  A continuation row starts with the reaction arrow at the left margin, except after a step
  with curved arrows: its arrow stays with its reactants, and the next row starts with its
  products; rows are left-aligned,
  `scheme.row_gap` apart (full ink, conditions to numbers). Each row has its own number
  baseline and its own vertical rule (ring centers on the axis when every structure in the row
  has a ring). A step's curved arrows stay with its reactants, even when its arrow starts the
  next row.
- **Wrapped conditions** (style-spec.md §3.4, user decision 2026-12-01): when a step (with its
  products, and what must stay on its row) is wider than `layout.width` on a row of its own, or
  doesn't fit beside its row's opening reactants, its conditions wrap so that it fits (beside the
  reactants if they can, else on a row of its own). A line breaks after ", " or "; " first, then
  at spaces; never inside `*…*`, parentheses or a formula, never before punctuation, and never
  between a number and its unit; the fewest lines, balanced. Lines stack as written ones do
  (centered, the usual pitch); a wrapped stage's later lines line up with its text after "1. ".
  The CDXML has the same lines. An escaped space (backslash, space) keeps two words together. A
  piece that still doesn't fit is an error naming the step and the `layout.width` it needs: raise
  `layout.width`, or shorten the text.
- **Groups:** `row-<r>` (only with several rows), `bracket-step-<n>` (`-left`, `-right`),
  `resonance-arrow-step-<n>-<k>`, `numbers-row-<r>` (several rows; else `numbers`).

## Catalytic cycles

```yaml
species:
  pd0:    {smiles: "CP(C)(C)->[Pd]<-P(C)(C)C"}
  oxadd:  {smiles: "Br[Pd](c1ccccc1)(<-P(C)(C)C)<-P(C)(C)C"}
  trans:  {smiles: "...", align: false}
  biaryl: {smiles: "Cc1ccc(cc1)-c1ccccc1"}
numbers: {pd0: I, oxadd: II, trans: III}
cycle:
  start: pd0                       # default: the first step's `from`
  start_at: top                    # where start sits: top (default), left, bottom, right, or degrees ccw from 3 o'clock
  stack: auto                      # list positions: auto (column near 3/9 o'clock, else row), row, column
  direction: clockwise             # or counterclockwise
  center: "Pd(0)"                  # optional text in the middle
  steps:                           # in order round the circle; the last returns to the first
    - {from: pd0, to: oxadd, label: oxidative addition, in: PhBr}
    - {from: oxadd, to: trans, label: transmetalation, in: "ArB(OH)2, base", out: "B(OH)3, Br−"}
    - {from: trans, to: pd0, label: reductive elimination, out: {species: biaryl}}
```

| Key | Type | Meaning |
|---|---|---|
| `cycle` | — | A catalytic cycle, in place of `steps` (not both). Example: `examples/m6/m6_suzuki_cycle_x1.0.yaml`, `examples/m6/m6_enamine_cycle_x1.0.yaml`. |
| `cycle.steps` | list of ≥ 2 | Each `to` is the next step's `from`, and the last `to` is the first `from`. Each species appears once round the circle (a second copy needs its own name). |
| `cycle.steps[].from` / `to` | name, or a list of names | A list puts those species at one place on the circle with "+" between (`from: [acid1, acid2]`; the matching `to` repeats the list in the same order): a row at 12 or 6 o'clock, a column at 3 or 9 (`cycle.stack: auto`, the default; `row` or `column` sets every list position). A species after it aligns to the best match among them. Example: `examples/m6/m6_anhydride_cycle_x1.0.yaml`. Only species that all come back round the cycle share a position (the last arc draws them as made again): a substrate that is used up enters on an `in: {species: ...}` tail, as products leave on `out:` (the catalyst alone at its position, the ester entering on the first arc). |
| `cycle.steps[].label` | text | Drawn inside the circle by the step's arrow (richtext). The radius grows until every label clears the species, the other labels and the center text. |
| `cycle.steps[].in` / `out` | text, `{text: ...}`, `{species: name}`, or a list of them | Entering tails join the arc in its first half; leaving tails branch off in its second half and end in a head. Consecutive texts on one side share one tail ("PhCHO, H+"); each species gets its own tail and is drawn as a structure. `{species: carbene, text: N2}` draws both on one tail: the structure, "+" and the text (one arrow to diphenylcarbene + N₂, `examples/m6/m6_sensitizer_cycle_x1.0.yaml`). A tail species must not be one of the cycle's species. |
| `cycle.steps[].arrow_type` | as `steps[].arrow_type`, but not `retro` or `no_reaction`(`_hash`) | `equilibrium` and the unbalanced forms draw ChemDraw's arc equilibrium arrow (style-spec.md §15.1); tails join the outer shaft. |
| `cycle.start` / `start_at` / `direction` / `center` | name / `top` \| `left` \| `bottom` \| `right` \| degrees / `clockwise` \| `counterclockwise` / text | See the example. `start` may be any species of a list position. Steps are numbered from `start` round (groups `cycle-arc-<n>`; the '+' signs `cycle-plus-<i>`). |
| `numbers` | as for schemes | Bold, under each cycle species; counted in its box on the circle. |
| `cycle.branches` | list of `{steps, angle}` | Off-cycle chains of straight steps (style-spec.md §15.5): a precatalyst activated into the cycle, a resting state or deactivation leaving it. Example: `examples/m6/m6_heck_precat_cycle_x1.0.yaml`. |
| `cycle.branches[].steps` | list of ≥ 1 `{from, to, above, below, arrow_type}` | One chain (each `to` the next `from`) with exactly one end on the circle, one species: the last `to` for a branch entering the cycle, the first `from` for one leaving it. The chain's other species are drawn off the circle, once (not on a circle, not tail species, not in another branch); a list puts several in a row with "+". `above` / `below` as a scheme step's (text or a list of lines), beside the arrow; `arrow_type` forward, equilibrium (and its unbalanced forms) or no_reaction(_hash), not retro. No curved arrows, labels or tails. |
| `cycle.branches[].angle` | degrees | The chain's direction, counter-clockwise from 3 o'clock, in place of the radial (the line from the circle's center through the species). Needed on a meshed species of `cycles:` (its radial points at the partner); useful when two branches meet one species. |

Every species is aligned to the one before it round the circle (`align: false` or `align_to`
to change that). Metal complexes: bind a neutral ligand by a dative bond (`P(C)(C)C->[Pd]`,
or `[Pd]<-P(C)(C)C`), drawn as a single bond with the donor's pair counted as the bond's (a
bracketed `[P](C)(C)C` would draw a radical dot on P). The electron check compares a dative
bond as the P⁺–Pd⁻ single bond that `lp(P)` → `between(P, Pd)` makes. A four-coordinate
d-block metal with four separate ligands is drawn as a cross on the axes, each ligand laid out
on its own; `@SP1` / `@SP3` (cis) and `@SP2` (trans) in the SMILES choose which ligands are trans
(`[NH3]->[Pt@SP2](<-[NH3])(Cl)Cl` is transplatin); without them the order is CoordGen's, so
write the `@SP` when it matters. A two-coordinate d-block metal with two separate ligands
(`Pd(PMe3)2`, L–Au–Cl) is drawn straight, on an axis. A species aligned to another keeps the
cross or line and its `@SP` order, or is laid out afresh and turned to match.
Chelates (two donors on one ligand) keep CoordGen's layout. As in ChemDraw, a two-letter symbol
(Pd, Si) is centered on its atom when two of its bonds are opposite each other, at any
orientation (a cross, a linear P–Pd–P, a tilted SiMe₃); otherwise its first letter is. An acyclic
center with three terminal heavy atoms and no drawn H (tBu, SiMe₃, CF₃, CCl₃, a drawn-out SO₃H) is
drawn as a "chicken foot": with the bond in at 0°, the other three at 120°, 180° and 240°
(`chicken_foot: false` on the species turns it off). `validate.py` reports a layout that lays one group over another (atoms on one spot,
bonds crossing in a flat species): try `orientation`, `align: false`, `flip_about` or a molfile.
Bridged bicyclic cages ([2.2.1], [2.2.2], [3.2.1], [3.3.1]: camphor, tropanes, quinuclidine, DABCO)
are drawn on ChemDraw's templates (Bridged bicyclic cages, below). Other bridged systems (morphine,
α-pinene, a lactone bridging a cyclohexane) mostly come out scrambled from CoordGen, and no
orientation fixes them; `validate.py` says so. Draw such a species as a molfile: the main ring as a
regular polygon, the bridge in perspective across it (a short bond from each bridgehead, the bridge
bond passing over the ring), and name the bridge bond in `front:`. Adamantane comes out fine.

Drawing (style-spec.md §15): species centered on a circle, the first at `start_at` (12 o'clock), spaced so
every arrow between neighbours is the same length; arc arrows with the measured head on the
chord; tails as small arcs tangent to the circle from outside. A tail that would touch
something tries other shapes, never moving the species; one still crowded is a `validate.py`
problem. The `.cdxml` has every arrow and tail as a ChemDraw arc arrow and one `<scheme>` with a
`<step>` per arrow (style-spec.md §15.3).
Branches (style-spec.md §15.5) lie on the ray from the circle's center through their species,
each arrow `cycle.clear` from the species' ink at both ends, conditions horizontal beside it (on a
horizontal ray, above and below as in a scheme). A branch that crowds a species, label, tail or the
arrows turns up to 30° off the radial, then lengthens its arrows; still crowded is a `validate.py`
problem (give it an `angle`). In the `.cdxml` each branch arrow is a straight arrow with a `<step>`.
Groups: `species-<name>`, `numbers`, `cycle-arc-<n>`, `cycle-in-<n>-<i>`, `cycle-out-<n>-<i>`,
`cycle-label-<n>`, `cycle-center`, `cycle-branch-<b>-<i>` (branch b's step i: arrow and conditions).

### Interacting cycles (`cycles:` and `links:`)

Two or more cycles that share an event: Sonogashira's Pd and Cu cycles at transmetalation, a
photocatalyst and an organocatalyst at a single-electron transfer. Examples:
`examples/m6/m6_sonogashira_cycles_x1.0.yaml`, `examples/m6/m6_photoredox_cycles_x1.0.yaml`.

```yaml
cycles:
  - name: pd                       # letters, digits and _ (it is part of the SVG ids)
    direction: clockwise
    center: "Pd cycle"
    steps:
      - {from: pd0, to: oxadd, label: oxidative addition, in: {species: arbr}}
      - {from: oxadd, to: transm, label: transmetalation}
      - ...
  - name: cu
    direction: counterclockwise
    steps:
      - {from: cubr, to: cuac, in: {species: alkyne, text: Et3N}, out: "Et3N·HBr"}
      - {from: cuac, to: cubr}
links:
  - {mesh: [oxadd, cuac]}          # the step from oxadd and the step from cuac are one event
arrange: row                       # the first meshed pair side by side (row, default) or stacked (column)
```

| Key | Type | Meaning |
|---|---|---|
| `cycles` | list of ≥ 2 | In place of `steps` or `cycle`. Each item takes `cycle:`'s keys plus `name`, except `start_at` (the meshes set where each cycle turns). |
| `links` | list of `{mesh: [a, b]}` | `a` and `b` are species on two different cycles; the steps leaving them are one event (transmetalation, SET). The two arcs face each other and touch (`cycle.mesh_gap`, 0). Each step meshes once; the meshes join every cycle in a chain or tree (no ring of meshes, no cycle left apart). No mesh label: the steps' own labels say what the event is. |
| `arrange` | `row` \| `column` | The first cycle turns so that its meshed arc faces right (row) or down (column); each later cycle faces back at its partner. |

- Meshed cycles may turn opposite ways (gears: Sonogashira) or the same way (antiparallel arcs:
  photoredox, where the two SET steps sit side by side). Choose each cycle's `direction` as the
  chemistry is usually drawn.
- Each species is drawn once, on one circle. A species made in one cycle and used in another
  (the malonyl radical) is drawn twice, as a leaving tail of the one and an entering tail of the
  other: give it two names with one SMILES (`malonyl`, `malonyl2`). There are no arrows between
  the cycles other than the touching arcs.
- `numbers` and `labels` are shared by all the cycles.
- Each cycle may have `branches`; one on a meshed species needs an `angle` (its radial points at
  the partner cycle). Example: `tests/specs/cycles_branch_x1.0.yaml`.
- When the two cycles' species or tails crowd each other near the touching arcs, the arrows of
  both grow (the circles do not move apart); still crowded is a `validate.py` problem.
- A charge on a whole text label goes after it with `^`: `Ru(bpy)3^2+`, `*Ru(bpy)3^2+` written
  `"\\*Ru(bpy)3^2+"` (the `*` escaped, or it starts italics).

Groups: `cycle-<name>` per cycle, holding its `species-<name>` and its own groups prefixed `cycle-<name>-` (`cycle-pd-arc-<n>`,
`cycle-pd-in-<n>-<i>`, `cycle-pd-label-<n>`, `cycle-pd-center`), and `numbers`. The `.cdxml` has
each cycle's arcs and its own `<scheme>` (style-spec.md §15.4).

## Single species

```yaml
preset: acs1996
species:
  aspirin:                 # name -> SVG group ids species-aspirin, -bonds, -labels, -charges
    smiles: "CC(=O)Oc1ccccc1C(=O)O"
  benzene:
    smiles: "[cH:1]1[cH:2][cH:3][cH:4][cH:5][cH:6]1"
    kekule: ["1=2", "3=4", "5=6"]          # which aromatic bonds are double (atom-map numbers)
  alanine:
    molfile: templates/m1/m1_set_x1.0__3.mol
    orientation: {rotate: 30, flip_h: false, flip_v: false}
```

| Key | Type | Meaning |
|---|---|---|
| `preset` | string | Preset name in `presets/`, or a path to a project's own `.yaml` preset (relative to the spec; its CDXML header in `cdxml/` beside it, `references/extending.md`). All lengths and sizes come from it. |
| `species.<name>.smiles` | string | SMILES. Kekulé bonds are kept as written. Aromatic input is kekulized by RDKit unless `kekule` is given. Explicit `[H]` atoms are kept and drawn. Stereo becomes wedges via RDKit. |
| `species.<name>.molfile` | path | V2000/V3000 molfile, relative to the spec file or the repo root. Its layout is kept and scaled so the median bond is the preset bond length (a 1.5 Å layout maps exactly). Its wedges are kept. An atom alias naming an abbreviation (OMe on an O) draws that label. |
| `species.<name>.kekule` | list of `"m=n"` | Atom-map pairs that are double bonds. Every other aromatic bond becomes single. An aromatic ring the pairs leave without its double bonds (another, unmapped phenyl) is an error, not a saturated ring: list its pairs too, or write it in Kekulé form (`C1=CC=CC=C1`). |
| `species.<name>.orientation.rotate` | number \| `auto` | Degrees, counter-clockwise on screen, applied to the raw CoordGen layout (a number replaces `auto`; it doesn't add to it). Flips apply after the rotation, so `{flip_h: true}` alone mirrors the automatic layout. SMILES default `auto` (bonds at ±30°, rings with vertical sides, linear molecules horizontal). Molfile default 0. |
| `species.<name>.orientation.flip_h` / `flip_v` | bool | Mirror. Wedges are re-derived so the stereo stays correct. Without `orientation`, a reactant on its own layout whose curved-arrow atoms sit on the far side from their partner in the row is mirrored (flip_h) to face it; any `orientation` keeps the layout as written. |
| `species.<name>.show_carbons` | `none` (default), `terminal`, or a list of atom ids | Explicit labels on terminal carbons (CH₃, H₃C, =CH₂). Internal CH₂/CH raise an error until measured (style-spec.md §6 Open 8). Atom ids are atom-map numbers if set, else 1-based atom indices. A molfile atom alias on a carbon (`A` line: CH3, H3C, …) also shows its label. Terminal carbons bonded only to a metal (Ru=CH₂, Pd–CH₃) are always labeled. |
| `charges.circled` | bool (default false) | Draw every ±1 sign in a ring (⊕ / ⊖). Unmeasured ring size (`charge.circle_radius`). |
| `species.<name>.circled_charges` | bool | Overrides `charges.circled` for this species. |
| `species.<name>.charge_labels` | map: atom-map number → text | Draw this charge text instead of the formal charge: one sign before or after optional digits (`+3`, `2+`, `-`; `-` draws the minus bar). Display only: electron bookkeeping keeps the SMILES charge; a neutral atom draws it too (an oxidation state). Never circled. |
| `species.<name>.lewis` | `true` \| `{electrons: shared \| formal_charge \| oxidation_state, bonds: dots \| lines, geometry: vsepr \| lattice, shapes: {<map>: <shape>}}` | Draw a Lewis structure (below). `true` = `{electrons: shared, bonds: dots, geometry: vsepr}`; `bonds: lines` needs `shared`. SMILES only, specs without `steps` only; not with `kekule`, `abbreviate`, `show_carbons` or `show_lone_pairs` (the last two are implied). `orientation.rotate` must be a multiple of 90; `flip_h` / `flip_v` are allowed. |
| `species.<name>.chair` | `true` \| `{ring, rings, flip, axial, equatorial, start, boat}` | Draw the six-membered ring as a chair, a fused or spiro pair of rings as two, or the ring as a boat (below). SMILES only; not with `lewis`, `molfile` or `orientation`. Atoms are atom-map numbers. |
| `species.<name>.bicyclic` | `perspective` (default) \| `flat` \| `false` | A bridged bicyclic cage on ChemDraw's template (below): in perspective, flat ([2.2.1] and [2.2.2] only: the two longest bridges a hexagon), or `false` for RDKit's layout. SMILES only. |
| `species.<name>.front` | list of `"m-n"` (atom ids of a bond: map number, else 1-based index, so a molfile's own atom numbers work) | Where two bonds cross at equal depth, draw these whole and cut the other (default: the later bond in the SMILES or molfile). Naming one also tells `validate.py` the crossings are meant (a bridge drawn in perspective); its crossing message names the bonds' atoms. A chair sets its own front/back from depth. |
| `species.<name>.polymer` | `{units, start, end, kind, label, ratio, crosslink}` | A polymer in repeat-unit brackets, in place of `smiles` / `molfile` (below); repeats nested in a unit, grafts and a crosslinked second chain too. |
| `species.<name>.loop` | `{text, smiles, side, direction}` | A propagation loop beside the species (style-spec.md §15.6): a small circular arrow for a step that gives the species back (Pn• + M → Pn+1•, RAFT), its `text` (richtext, a line or a list: `["M", "*k*_p"]`) outside it; `smiles` draws the monomer as a structure beyond the text, in place of "M" (`{smiles: "C=CC(=O)OC", text: "*k*_p"}`; in the CDXML its own fragment, not in a step). Over the radical when the species has one radical atom. `side` top (default; on a cycle's circle, the side facing away from the center), bottom, left, right; `direction` clockwise (default) or counterclockwise. Its ink counts as the species' (row heights, cycle boxes), but the structure, not the loop, is centered on the row. Not on a resonance contributor or a mechanism step's species. Example: `examples/m7/m7_raft_main_x1.0.yaml`. |
| `species.<name>.chain_ends` | list of atom-map numbers | Draw these `[*:k]` atoms (one bond each) as wavy chain ends: a squiggle across the bond's end (style-spec.md §17). Electron bookkeeping treats `*` as R. |
| `species.<name>.bond_lengths` | map `"m-n"` → factor | Make that acyclic bond factor x the bond length (0.5–5), along its own direction; the side with fewer atoms moves. On a polymer, a bond between units (or to an end group) keeps its rise instead and the units stay level: the way to lengthen a random copolymer's slashed bond (`polymer` has no key for it). A ring bond is an error. |
| `species.<name>.flip_about` | list of `"m-n"` (atom maps) | Mirror the side of acyclic bond m–n with fewer atoms (n's on a tie) across the line through m and n: a terminal ring or side chain turned over (`["5-6"]`). Lengths and the angles at m and n are kept; applied in list order, after alignment, and a product aligned to this species takes the flipped positions. Wedges are worked out again, so the stereo stays right. A ring bond, a missing map or unbonded atoms are errors. Not with `lewis`, `chair` or `polymer`. |
| `species.<name>.wedge_on` | list of `"c-n"` (atom maps) | Draw stereocenter c's wedge or hash on its bond to n, narrow end at c. Without it, a center's mark goes on its acyclic bond to a heteroatom or label when it has one (C–OH, C–NH₂, C–OMs, as ChemDraw draws alanine), else on RDKit's choice (e.g. a ring bond). The kind is worked out from the SMILES or molfile stereo; c's other marks go, other centers keep theirs. To draw a center's H with its mark, use `show_h` instead. Errors: c not a stereocenter, no such bond, a bond already carrying another center's mark (name that center too), c in a chair ring. Not with `lewis`. |
| `species.<name>.show_h` | list of atom ids (map number, else 1-based index) | Draw these atoms' implicit H's as H atoms (`[C@H:1]` with `show_h: [1]`): a stereocenter's H then carries its wedge or hash, with the stereo as written. Don't hand-edit the SMILES for this (`[C@@H:2]1` → `[C@@:2]1([H])` can invert the center, and `formula:` doesn't catch it). The H's are unmapped; for a mechanism arrow or `wedge_on` on an H, write it as a mapped atom (`[C@@:2]([H:9])`) and check the wedges in the PNG. A highlighted atom colours its shown H's. Errors: no such atom, an atom with no implicit H. Not with `lewis`, `polymer` or `molfile` (draw the H atom in the molfile). |
| `species.<name>.salt` | string \| `{text, atom}` | A salt or solvate drawn after a middle dot (below). Display only: the SMILES is the free base, and the bookkeeping ignores it. Not with `lewis`, `chair` or `polymer`. |
| `species.<name>.bracket` | `true` \| `{charge, atom_charges}` | Draw the species in square brackets with its overall charge at the ']' top right (below). Display only. Not with `transition_state`, `polymer` or `salt`, nor on a resonance contributor. |
| `species.<name>.formula` | string | The molecular formula the structure should have (`C8H8O2`, `C2H3O2-`): `validate.py` checks it against the SMILES / molfile (below). Never drawn. |
| `species.<name>.highlight` | `{atoms, bonds, color}` or a list of them | Colour these atoms (map numbers) and bonds (`"m-n"`) of this species (below). Display only. |
| `highlight` | `{atoms, bonds, color}` or a list of them | Spec-wide: colour these atoms and bonds in every species that has them (below). |

Give exactly one of `smiles`, `molfile` or `polymer`. Without `steps`, several species are placed left to
right, each centered vertically on its atom positions (so charges and dots don't move it, and like
skeletons share atom rows), with the pitch a '+' would give between their ink boxes (2 × `scheme.plus_gap`
+ the '+' width): `layout: {species_gap: 30}` sets that gap in pt (not with `steps` or `cycle`).

### Salts and solvates (`salt`)

```yaml
species:
  pen:  {smiles: "CC(C)(S)[C@H](N)C(=O)O", salt: HCl}               # structure ·HCl
  bnam: {smiles: "[NH2:1]Cc1ccccc1", salt: {atom: 1, text: HCl}}     # NH2·HCl
  gly:  {smiles: "[NH2:1]CC(=O)OC", salt: {atom: 1, text: HCl}}      # HCl·H2N (its bond leaves right)
  dia:  {smiles: "NCCN", salt: 2HCl}                                  # ·2HCl (the 2 full size)
  hyd:  {smiles: "OC(=O)c1ccccc1N", salt: "HCl·H2O"}                  # two adducts
```

- Write the free base, not `.Cl` or `[NH3+]…[Cl-]`: a second fragment is placed wherever the layout puts
  it (validate prints a `note:` for a small one).
- `text`: label markup (H2O subscripts, `*p*-TsOH` italic), without the leading dot: the `·` (U+00B7) is
  drawn, with no space.
- Without `atom`: `·` + text right of the whole structure, at the label size, `salt.gap` from its ink and
  centered on it vertically. Pluses, arrows and the compound number clear it.
- `atom`: a map number on one uncharged, labeled atom (an amine N, or an abbreviation such as NMe₂) whose
  label runs horizontally: the salt goes on the label's free end (NH₂·HCl; HCl·H₂N when the bond leaves
  to the right). A label with no free end (centered between two bonds, a ring NH with its H above /
  below, or a bond leaving on the salt's side: a tertiary amine N in a chain) can't take "·HCl":
  - A hydrohalide (`HCl`, `HBr`, `HI`, `HF`) on a tertiary amine N is drawn as its ion pair, the way
    it is drawn by hand: N⁺ with an explicit N–H bond into its widest gap (above or below N when the
    gaps are equal) and a free X⁻ in the open space beside it (Et₃N⁺–H Br⁻). Display only: the SMILES
    stays the free base, and the formula and bookkeeping are unchanged. In CDXML the H is its own node
    bonded to the N⁺ (ChemDraw re-lays an NH label with three bonds with the H through a bond), and
    the X⁻ an unbonded node in the same fragment: the file reads as the salt.
  - Any other salt (or atom) goes beside the whole structure, on that atom's side
    and on its baseline ("HCl·" at the left when the N is on the left), so it still marks the
    protonated site.
- CDXML: a salt in a label is part of the node's label text ("NH2·HCl"); a salt after the structure is a
  free caption beside the fragment.

### Bracketed ions (`bracket`)

```yaml
species:
  sulfate:  {smiles: "[O-]S(=O)(=O)[O-]", bracket: true}                 # [SO4]2−: the net charge
  ammonium: {smiles: "[NH4+]", lewis: true, bracket: true}               # [NH4]+, the N drawn plain
  copper:   {smiles: "N->[Cu](<-N)(<-N)<-N", bracket: {charge: "2+"}}    # override (the SMILES is neutral)
  nitrate:  {smiles: "[O-][N+](=O)[O-]", bracket: {atom_charges: true}}  # keep the atoms' charges too
```

- `charge`: default the net formal charge of the SMILES; a neutral species gets brackets and no charge.
  A text (`"+"`, `"-"`, `"2-"`, `"+3"`; quote it) or a number (`-2`) overrides it. Display only: the
  bookkeeping and `formula` see the SMILES.
- `atom_charges`: default `false`, the atoms' own charges are hidden inside the bracket; `charge_labels`
  texts are still drawn.
- Drawn as an atom's charge (bars, 2− digits at the digit size, ⊕ when the species circles its charges and
  the charge is ±1), at the ']' top right where a transition state's ‡ goes (style-spec.md §20).
- Works with `lewis`, `chair`, `highlight` and abbreviations, and in schemes, mechanisms and cycles.
- CDXML: the brackets and `<bracketedgroup>` of a transition state; the charge a free `<t>` (a circled
  one a free symbol); the nodes keep their SMILES charges.

### Formula check (`formula`)

```yaml
species:
  aspirin: {smiles: "CC(=O)Oc1ccccc1C(=O)O", formula: C9H8O4}
  acetate: {smiles: "CC(=O)[O-]", formula: C2H3O2-}     # charge compared because it is stated
  mehcl:   {smiles: "C[NH3+].[Cl-]", formula: CH5N·HCl} # components are summed
  ps:      {polymer: {units: ["*CC(*)c1ccccc1"]}, formula: C8H8}   # the repeat unit
```

`validate.py` prints every species' formula as an info line (`formula: aspirin: C9H8O4`), with or
without the key: compare it with the compound the user named. A `formula:` the structure doesn't
match is a problem naming the species, the formula given, the structure's, and each element that
differs.

- Counted: every atom of the structure as drawn from its SMILES or molfile, with its H's
  (isotopes as their element: `[2H]` is H). Display-only text is not: `salt:` (write the formula of the
  free base; validate notes the salt as not counted), `charge_labels`, `labels:` text. A transition
  state's SMILES is neutral (its δ labels are display): write its `formula:` without a charge.
- Syntax: element symbols with counts and parentheses (`Pd(C6H5)2`); components separated by `·` or `.`,
  each with an optional leading count (`CuSO4·5H2O`), are summed. A charge goes at the end: `+`, `-`
  or `−`, with its count after the sign (`C2O4-2`) or before it after `^` or a space (`C2O4^2-`,
  `C2O4 2-`). The charge (the sum of the formal charges) is compared only when the formula states one.
- A multi-fragment SMILES (a salt written into it) counts every fragment; validate also prints each
  fragment's formula.
- A polymer: the formula is its repeat unit's, without the two `*` and the end groups (kind `homo`
  only; validate prints each unit's for a copolymer). On a `random` or `block` copolymer `formula:` is
  a schema error.
- Generic atoms (`*`, `[*:1]`, an atom drawn as a `labels:` text such as X or L) can't be counted: validate
  prints the formula of the rest plus the number of generic atoms, and `formula:` on such a species is a
  schema error.

### Highlighting (`highlight`)

```yaml
highlight:                                   # spec-wide: wherever these maps are (every species)
  - {atoms: [1], color: blue}
  - {bonds: ["1-4"], color: blue}            # the new bond, in each product that has it
species:
  acetone:
    smiles: "[CH3:3][C:4](=[O:5])[CH3:6]"
    highlight: {bonds: ["4-5"]}              # this species only; default colour vermillion
  acid:
    smiles: "[O-:1][C:2](=O)C[OH:3]"
    highlight:                               # several colours: a list of groups
      - {atoms: [1, 2], color: blue}
      - {atoms: [3], color: "#CC79A7"}       # hex: quote it (# starts a YAML comment)
steps:
  - from: [cyanide, acetone]
    to: alkoxide
    arrows:
      - {from: "lp(1)", to: "between(1,4)", color: blue}      # a coloured curved arrow
```

- `color`: a palette name, `black`, `orange`, `sky_blue`, `bluish_green`, `yellow`, `blue`, `vermillion`,
  `reddish_purple` (Okabe–Ito, distinct under colour-blindness; prefer these), any CSS colour name
  (`red`, `forestgreen`), or `'#RRGGBB'`. Default `vermillion`. Where both have a name (`blue`,
  `orange`, `yellow`) the palette's colour is used; write `'#0000FF'` for CSS blue. `black` is uncoloured: a
  species' own `{atoms: [1], color: black}` takes atom 1 out of a spec-wide highlight.
- An atom is coloured whole: its label with its H's (and a salt in it), its H's drawn as atoms when
  unmapped (`show_h`, `[H]`; the bond to one isn't coloured; not on a d-block metal, where an H is a hydride ligand: colour it with its own map), its charge sign or
  `charge_labels` text, its lone pairs and radical dots. An unlabelled carbon shows only its charge and
  dots; colour its bonds to show it. An abbreviation is coloured by its own atom's map (the O of OMe);
  a map inside one is an error. A bond is coloured with all its lines (double, wedge, hash).
- Species-level: every map and bond must be drawn in that species (else an error naming the species
  and the key). Spec-level: applied wherever the atoms are; each map and bond must be in at least one
  species. Atom maps are scheme-wide, so the spec-level form follows atoms through a mechanism. There is
  no step-level form: a species drawn in two steps is one drawing. A species' own colour wins over the
  spec's; one atom or bond given two colours at the same level is an error.
- `steps[].arrows[].color` (and in resonance lists): the curved arrow's stroke and head.
- Works with every feature and context (`references/feature-matrix.md`): abbreviations, Lewis
  structures (an atom's dots, a bond's shared pair), chairs, polymers, resonance, cycles. Reaction
  arrows, conditions, numbers and brackets stay black.
- CDXML: each colour is added to the colour table and cited as ChemDraw does (style-spec.md §18); the
  charge symbols, dots and H's carry it too, which ChemDraw's own Color menu leaves black.

### Transition states (`transition_state`)

```yaml
species:
  ts_sn2:                                   # [HO···CH3···Br]‡ (examples/m2/m2_ts_sn2_x1.0.yaml)
    smiles: "[OH:1][C:2]([H:4])([H:5])([H:6])[Br:3]"
    transition_state:
      partial: ["1-2", "2-3"]               # dashed; a double bond in the SMILES: solid + dashed
      partial_charges: {1: "-", 3: "-"}     # δ− on O and Br ("+" for δ+)
      wedge: ["2-5"]                        # c-n: narrow end on c
      hash: ["2-6"]
  ts_e2:                                    # examples/m2/m2_ts_e2_x1.0.yaml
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

- Write every bond the TS draws in the SMILES, partial ones as ordinary bonds, and list them by atom
  maps. Their atoms are bracketed (they carry maps) and keep the H count written. For the chemistry
  check a partial bond counts half its order and a hydrogen bond nothing (the SN2 carbon: 3 + 0.5 +
  0.5 = 4); an atom over its valence that way is an error naming it. The rest of the SMILES is
  checked by RDKit as usual.
- Only a single or double bond can be partial; a hydrogen bond is single, with an H at one end.
- Layout: an atom with two partial single or hydrogen bonds (the SN2 carbon, a transferred H) has them
  in a straight line, its other bonds at 90° (one), ±90° (two) or 90° / −60° / −120° (three; the
  wedge and hash take the lower two); partial single and hydrogen bonds are 1.5 x the bond length.
  Without `orientation`, the SN2-type center's line is horizontal with the first partial neighbour on
  the left. A TS aligns to nothing; the product after it aligns to the species before it.
- δ labels are text at the charge digits' size, placed like `charge_labels` digits (top right first).
  Not on an atom with a formal charge or a `charge_labels` text.
- Brackets: `bracket.gap_*` round the structure and its δ labels; ‡ at the ']' top right.
- Not in a step with curved arrows, resonance or a cycle (no electron bookkeeping through partial
  bonds). Not with `molfile`, `polymer`, `lewis`, `chair`, `chain_ends`, `salt`, `align_to` or `triplet`.
- CDXML: ChemDraw's own bond kinds (Display="Dash"; Order="1.5" Display2="Dash"; Display2="DottedHydrogen"),
  δ and ‡ as free text, LipSize-60 brackets in a `<bracketedgroup>` (style-spec.md §19.2).

### Haptic complexes and aromatic circles (`haptic`, `aromatic_circles`)

```yaml
labels: {41: CO, 42: CO, 43: CO}
species:
  propene_pd:                               # η²: a line from the C=C (examples/m1/m1_haptic_x1.0.yaml)
    smiles: "[CH2:1]=[CH:2]C.[Pd:11]"       # the ligand its own fragment ("."), no bond to the metal
    haptic: [{metal: 11, atoms: [1, 2]}]
  allyl_pd:                                 # η³: an arc over the allyl, a line to the metal
    smiles: "[CH2:1]=[CH:2][CH2:3].[Pd+:11]"
    haptic: [{metal: 11, atoms: [1, 2, 3]}] # in chain order; the bound atoms' radical / charge not drawn
  ferrocene:                                # η⁵ / η⁶: rings in perspective with an ellipse
    smiles: "[CH:1]1C=CC=C1.[Fe:11].[CH:2]1C=CC=C1"
    haptic: [{metal: 11, ring: 1}, {metal: 11, ring: 2}]   # ring: any one ring atom's map
  arene_cr:                                 # a half-sandwich: the other ligands as legs under the metal
    smiles: "c1cc[cH:1]cc1.[*:41][Cr:11]([*:42])[*:43]"
    haptic: [{metal: 11, ring: 1}]
  naphthalene: {smiles: "c1ccc2ccccc2c1", aromatic_circles: true}   # a circle in each aromatic ring
```

- `haptic`: one entry per η group: its `metal` (a map) and either `atoms` (2 or 3 maps, a bonded chain:
  η² alkene, η³ allyl) or `ring` (one atom of a 5- or 6-membered ring: η⁵, η⁶). One group per ligand
  fragment, at most two rings per metal (a sandwich); an atom in one group only.
- Layout (automatic, style-spec.md §21): the first ring (else the first group) straight up from its metal; the
  η line runs behind a ring above its metal and in front of one below it. A metal with one η group has its other ligands under it: a
  half-sandwich's three legs as a piano stool (one wedge, one hash), two legs at 225° / 315°; legs 1.25 bond
  lengths. `orientation.rotate` turns an η² / η³ complex, not one with a ring; `flip_h` / `flip_v` work.
- The metal's charge is drawn as written (`[Pd+:11]`); the bound atoms' charges and radicals are not drawn
  (write the ligand as its neutral or ionic form, as you like: the formula check counts it as written).
- `aromatic_circles: true`: every all-aromatic ring (RDKit's aromaticity of the SMILES) drawn with single
  bonds and a circle. A haptic ring has its ellipse instead.
- Not in a step with curved arrows or as a resonance contributor (both); `haptic` not with `molfile`,
  `polymer`, `lewis`, `chair`, `transition_state` or `align_to` (`aromatic_circles` the same but `align_to`).
- CDXML: each η bond a MultiAttachment node on the bound atoms; circles and ellipses Oval graphics; the
  η³ arc an arc arrow with no head (style-spec.md §21.1).

### Coordination geometry (`coordination`)

```yaml
labels: {32: CO, 33: CO, 34: CO, 35: CO, 36: CO, 37: CO}
species:
  cis_pt:                                   # square planar: cisplatin (examples/m1/m1_coordination_x1.0.yaml)
    smiles: "[Cl:2][Pt:1]([Cl:3])(<-[NH3:4])<-[NH3:5]"
    coordination: [{metal: 1, shape: square_planar, ligands: [2, 5, 4, 3]}]   # left, up, right, down
  mo_co_6:                                  # octahedral: CO as labels on stand-ins
    smiles: "[*:32][Mo:31]([*:33])([*:34])([*:35])([*:36])[*:37]"
    coordination: [{metal: 31, shape: octahedral, ligands: [32, 33, 34, 35, 36, 37]}]
  dppe_pd:                                  # a chelate on two cis slots
    smiles: "c1ccc(cc1)[P:2]2(c3ccccc3)CC[P:3](c3ccccc3)(c3ccccc3)->[Pd:1]([Cl:4])([Cl:5])<-2"
    abbreviate: [Ph]
    orientation: {rotate: -45}
    coordination: [{metal: 1, shape: square_planar, ligands: [2, 3, 5, 4]}]
  ru_bpy3_delta:                            # Δ and Λ: which slots each bpy joins
    smiles: "[Ru+2:1]135(<-[n:2]2ccccc2-c2cccc[n:3]->12)(<-[n:4]2ccccc2-c2cccc[n:5]->32)<-[n:6]2ccccc2-c2cccc[n:7]->52"
    coordination: [{metal: 1, shape: octahedral, ligands: [4, 6, 3, 7, 5, 2]}]
    bracket: true                           # a charged complex: the sign at the bracket, clear of the bonds
```

- `coordination`: one entry per metal: its `metal` (a map), its `shape` and its `ligands`, the donor atoms' maps
  in the shape's slot order (directions on the page, style-spec.md §22):

  | `shape` | `ligands`, in order |
  |---|---|
  | `linear` | left, right |
  | `T` | left, right (the trans pair), up |
  | `square_planar` | left, up, right, down (1 and 3 trans, 2 and 4 trans) |
  | `tetrahedral` | up, left, front (wedge), back (hash) |
  | `trigonal_bipyramidal` | up, down (axial), left, front (wedge), back (hash) |
  | `octahedral` | up, down (axial), front left, front right (wedges), back right, back left (hashes) |

  So cis / trans and Δ / Λ are chosen by the order. Every atom bonded to the metal must be listed. Square
  pyramidal and seesaw are not drawn yet.
- Ligand bonds are 1.0 bond length in the flat shapes (linear, T, square planar) and 1.25 in the others;
  wedges and hashes are narrow at the metal. Bind a neutral donor with a dative bond (`<-[NH3:4]`, `->[Pd]`).
- A chelate (a ligand with two donors) takes two cis slots: rigid ones (bpy, phen) keep their ring's shape,
  flexible ones (dppe, en) are fitted between the slots. In a square-planar complex with one chelate, the other
  two ligands sit 60° apart and the chelate's donors 100° apart (coord_geom_x1.0's (dppe)PdCl₂). Not drawn: a
  chelate on trans slots, a ligand with three or more donors (terpy), a ligand bridging two metals.
- The drawing is not turned by default (the slots are the drawing): `orientation.rotate` turns it, `flip_h` /
  `flip_v` mirror it (a single mirror swaps wedges and hashes, so the molecule stays the same).
- Not with `molfile`, `polymer`, `lewis`, `chair`, `transition_state`, `haptic` or `align_to`, and not as a
  resonance contributor. Curved-arrow steps work (tests/specs/coordination_mech_x1.0.yaml).
- CDXML: ordinary bonds, WedgeBegin / WedgedHashBegin with the metal at the narrow end (style-spec.md §22).

### Polymers (`polymer`)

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

- `units`: SMILES with two `*`, the first the head (drawn on the left), the second the tail; a string
  or `{smiles, label, bracket}` (label: block copolymers only). Atom maps must be unique across start, units and end.
- `bracket: false` (block copolymers): a unit between two blocks drawn without brackets or subscript, for
  explicit atoms joining them (the adduct above; `labels: {15: Z}` at the spec level draws its Z). Not on the first
  or last unit: give those atoms as `start` / `end`.
- `start` / `end`: an end group, SMILES with one `*` (its bond to the chain). Without one, the chain end is
  a bare bond (a carbon in the CDXML, as ChemDraw draws it).
- `kind`: `homo` (default, one unit), `random` (one bracket pair round all units, a slash across each bond
  between them, optional `ratio` caption centered below) or `block` (a bracket pair per unit; default
  subscripts m, n or l, m, n).
- `label`: the subscript of `homo` / `random` (default n). Letters are set italic, digits and signs regular.
- The backbone is laid out horizontally, head left, pendants below, and runs on through `start` / `end`
  along their longest chain (a long end group stays on the zigzag); crossing bonds are stretched where a
  bracket would crowd the unit (style-spec.md §17); `bond_lengths` lengthens one further (a random copolymer's
  slashed bond), the units kept level. Where neighboring units' labels would meet across a random
  copolymer's slashed bond, their upright side groups are mirrored left to right (CONH2 drawn as H2N–C=O). Not with `kekule`, `orientation`, `lewis`, `chair`,
  `align_to`; a polymer aligns to nothing. Example: `examples/m7/`.
- Not in a step with curved `arrows` or a resonance step (schema errors): its atoms sit inside the
  repeat-unit brackets. For a mechanism on a chain, draw it as a SMILES species with `chain_ends`
  (`[*:1][CH2:2][CH:3]c1ccccc1`, `chain_ends: [1]`), as `examples/m7/m7_propagation_x1.0.yaml` does.

#### Several polymeric segments: nested repeats, grafts, crosslinks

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
  crosslinked:                             # two styrene / DVB chains joined through the ring
    polymer:
      kind: random
      units: ["*C(c1ccccc1)C*", "*CC(*)c1cc[c:8]cc1"]
      crosslink:
        polymer: {kind: random, units: ["*C(c1ccccc1)C*", "*C[CH:9]*"]}
        bond: [8, 9]
```

- `repeats` (on a unit): `[{atoms, label, shape}]`, a repeat inside the unit with its own brackets and subscript
  (default `m`). `atoms`: map numbers in the unit's SMILES; branches off them that hold no `*` and don't come back
  to them belong to the repeat too (the graft's phenyl above needn't be mapped). Exactly two bonds must leave it
  (its crossing bonds). `shape`: `round` (default, parentheses, as ChemDraw's polymer_2_x1.0) or `square`.
  - On the unit's backbone it is **nested**: its crossing bonds are stretched as the unit's, its brackets sit
    between the unit's. It can't reach the unit's head or tail `*` (leave an atom between them).
  - Off the backbone it is a **graft**: drawn straight down from its backbone atom as a zigzag, its brackets across
    the branch, its subscript at the lower bracket's right end. Its free end is a further `*` in the unit, bonded
    to the repeat: a unit's first two `*` are its head and tail, any further `*` a graft's free end. The backbone
    atom carries the graft and at most one other side group. Not on a backbone through a ring.
  - A unit with repeats can't be `bracket: false`; repeats can't share atoms.
- `crosslink: {polymer, bond}`: a second chain (a `polymer` of kind `homo` or `random`, with its own units, ends,
  label and ratio, no crosslink of its own) drawn below the first, joined by one bond between map numbers
  `bond: [a, b]` (`a` in the first chain's units, `b` in the second's; not in a start or end group). The link is
  drawn straight down; a link atom written as a bracket atom gives up its radical or one H for the bond
  (`[c:8]`, `[CH:9]`). Chains with the same subscript share one CDXML bracketed group (four brackets), as the
  reference's; the part of a chain that leads to the link stays out of its brackets' height.
- `formula:` is refused on a polymer with repeats or a crosslink (validate prints each unit's).

### Chairs (`chair`)

```yaml
species:
  menthol: {smiles: "CC(C)[C@@H]1CC[C@@H](C)C[C@H]1O", chair: true}
  axial_methyl: {smiles: "[CH3:1]C1CCCCC1", chair: {flip: true}}
  e2_substrate: {smiles: "[H:4][CH:3]1CCCC[CH:2]1[Br:5]", chair: {axial: [5, 4]}}   # start: 2 would crowd its E2 arrows
  trans_decalin: {smiles: "C1CC[C@H]2CCCC[C@@H]2C1", chair: true}
  a_b_steroid: {smiles: "C[C@]12CC[C@H](O)C[C@@H]1CCCC2", chair: true}
  boat: {smiles: "C[C@H]1CC[C@H](C)CC1", chair: {boat: true}}
```

- **Ring:** one six-membered ring of sp³ atoms (ring O, N, S allowed). Cyclohexene,
  cyclohexanone's sp² carbon and benzene are refused (drawn flat). With more than one
  six-membered ring and no fusion, `ring: [six maps]` names it.
- **Fused and spiro pairs** (style-spec.md §14.3): `chair: true` draws two six-membered rings
  sharing a bond (decalin) as two chairs, and a spiro pair (a six-membered ring with a five- or
  six-membered one on one atom) as a chair with a pentagon or a second chair. trans-Decalin is
  ChemDraw's drawing exactly; the cis ring joins on an axial bond. The fusion follows the SMILES
  stereo; a trans fusion is never diaxial. Steroid rings A/B are drawn as the decalins (5α trans,
  5β cis). `rings: [[maps], [maps]]` names the pair when the species has more. Refused: a
  six-membered ring fused to a five (hydrindane), bridged rings, three or more fused rings. RDKit
  keeps no stereo across a spiro atom, so the two rings of a spiro pair flip independently (each
  by its A-values).
- **Boat:** `chair: {boat: true}` draws the ring as a boat: the chair's back half turned level,
  the bow its mirror image, the front bow bond in front. Substituent bonds are the turned chair's
  (flagpoles lean in). Not with `flip`, `axial`, `equatorial` or `rings`.
- **Axial / equatorial** come from the SMILES stereo. Of the two ring flips, the one with the
  smaller sum of A-values over its axial groups is drawn (tBu locks the ring; F goes axial
  before CH₃). `flip: true` draws the other one; `axial: [maps]` / `equatorial: [maps]`
  (substituent atoms) pick the flip that has them so, and also place substituents without
  stereo (an H written as `[H:4]` on a CH₂). A substituent without stereo goes equatorial.
- **Drawing:** ChemDraw's two chair templates, axial bonds vertical, equatorial along the
  template's directions (style-spec.md §14.1). `start: <map>` puts that ring atom on the right
  tip; otherwise the layout with the least crowding is used (a ring O at the back right, as in
  sugars). Ring stereo shows in the geometry, so the ring gets no wedges.
- **Check:** `render.py` prints each chair's `axial: …; equatorial: …` substituents. Compare them
  with the name (cis-4-*tert*-butylcyclohexanol: O axial); a cis/trans slip in the SMILES validates.
- **Crossings:** where an axial bond crosses a ring bond, the farther bond gets a gap
  (§14.2). The CDXML export orders the bonds so ChemDraw cuts the same ones, but carries no ring
  stereo (ChemDraw's own chairs carry none).
- Nothing aligns to a chair, and a chair aligns to nothing: in a scheme it keeps its own layout.
  So a chair can't be a resonance contributor (a schema error): draw the contributors flat.

### Atropisomers (`axial`)

```yaml
species:
  r_binol:                                  # (R)-BINOL (examples/m1/m1_atrop_x1.0.yaml)
    smiles: "O[c:3]1ccc2ccccc2[c:1]1-[c:2]1[c:4](O)ccc2ccccc12"
    axial: [{axis: "1-2", config: Ra}]      # the two axis atoms' maps, the first drawn on top
  biphenyl:
    smiles: "Cc1cccc[c:1]1-[c:2]1ccccc1C"
    axial: [{axis: "1-2", config: M, ortho: anti}]
    orientation: {rotate: 90}
```

- `config`: `Ra` / `Sa`, or `P` / `M` (Ra = M, Sa = P). SMILES has no axial stereo, so this key is how a
  biaryl's configuration is given; it is RDKit's CIP label of the drawing (style-spec.md §24).
- Drawing (automatic): each half is marked as a ring seen in perspective, the ring edge parallel to the axis
  bold with a wedge on each side (narrow away from it), the two halves on opposite sides. Which sides is worked
  out from `config` on the final drawing, so `flip_h`, `flip_v`, `rotate`, `flip_about` and alignment in a
  scheme keep the configuration. A bold edge is a double bond where the SMILES's aromatic rings allow it.
- Layout: the halves mirror images, the axis vertical, each half's larger ortho group to the right (BINOL's
  OH's stacked); `ortho: anti` puts the lower half's to the left. An axis in a ring (a BINOL phosphoric acid)
  keeps RDKit's ring layout, turned upright. With several axes (a terphenyl) RDKit's layout is kept, a ring
  two axes share is marked once, and a half is mirrored when needed.
- Refused: an axis atom that is not an aryl ring atom with two ring neighbours, a half whose two ortho atoms are
  equivalent (2,6-dimethylphenyl: no axis), an axis with no six-membered ring edge to mark; with `molfile`
  (draw the wedges there), `lewis`, `chair`, `polymer`, `transition_state`, `haptic`, `aromatic_circles` or
  `coordination`. Works in schemes, mechanisms, resonance and cycles.
- CDXML: the bold edge `Display="Bold"`, the wedges `WedgeBegin`, as atrop_x1.0; ChemDraw reads them as its
  axial stereo (AS P / M).

### Bridged bicyclic cages (`bicyclic`)

```yaml
species:
  camphor: {smiles: "CC1(C)[C@@H]2CC[C@@]1(C)C(=O)C2"}       # automatic: on the norbornane template
  cocaine: {smiles: "CN1[C@H]2CC[C@@H]1[C@H]([C@H](C2)OC(=O)c1ccccc1)C(=O)OC"}
  exo_norborneol: {smiles: "O[C@H]1C[C@@H]2CC[C@H]1C2"}
  norbornane_flat: {smiles: "C1CC2CCC1C2", bicyclic: flat}   # hexagon, the bridge as two wedges
  flat_rdkit: {smiles: "C1CC2CCC1C2", bicyclic: false}       # RDKit's layout
```

- **Automatic:** a SMILES species whose one bridged ring system is a bicyclo[2.2.1], [2.2.2],
  [3.2.1] or [3.3.1] cage, whatever its atoms (7-aza, 2-oxa, a bridgehead N), is drawn on ChemDraw's
  template in the chairs' perspective (style-spec.md §23), the bond in front at the crossing whole and
  the other cut. Other cages ([3.1.1], [2.1.1], tricycles) keep RDKit's layout.
- **Stereo:** the drawing shows the SMILES configuration, so ring stereo gets no wedges: of the
  template and its mirror image, the one that matches the molecule; exo and endo groups point
  where they are (endo down, away from the one-atom bridge in norbornane). Without stereo in the
  SMILES either mirror image is drawn. `render.py` prints `bicyclo[a.b.c] cage, <view> view`.
- **Substituents:** a bridgehead's along the bridgehead axis (camphor's methyl), the others away
  from the cage, on the 30° grid; a gem pair 90° apart. On a chair ring of the cage ([3.2.1], [3.3.1]:
  cocaine) axial or equatorial as on a chair. The perspective cages are drawn 4/3 of ChemDraw's
  size, so their short bonds (norbornene's C=C) are a full bond length. A bridgehead N's lone pair points along
  the axis too. A label hides the bond behind it (quinuclidine's N).
- **Flat view** (`bicyclic: flat`): [2.2.1] and [2.2.2] only; refused when the bridge inside the
  hexagon carries substituents (camphor's gem-dimethyl).
- `orientation.rotate` and `flip_v` are refused (the template is the drawing); `flip_h` draws its
  mirror image. In a scheme a product keeps its reactant's placement (same atoms on the same
  vertices) unless that crowds it. Works in schemes, mechanisms, resonance and cycles.

### Lewis structures (`lewis`)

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

- **Atoms:** every H becomes an atom and every atom is labeled with its bare element symbol
  (C included); every lone pair and radical is drawn. Charges come from the SMILES (±2 or
  more draws "2+"), in every `electrons` mode: a request for formal charges needs no option
  (`electrons: formal_charge` is the electron-counting view, bond electrons split as dots); `charges.circled`, `circled_charges` and `charge_labels` apply as for any
  species.
- **Layout** (`geometry: vsepr`, the default): every bond `lewis.bond_length` long whatever its
  order, and every atom with 2 or more bonds in a VSEPR shape picked from its electron domains
  (bonds + lone pairs + 1 if it has unpaired electrons). Every direction is on a 30° grid
  (degrees counter-clockwise from the right), except `pbp`'s:

  | Domains | Default shape | Bond domains | Examples |
  |---|---|---|---|
  | 2 | `linear` | 0, 180 | CO₂, HCN |
  | 3 | `trigonal` (3 bonds) / `bent` (2 bonds, the pair or radical in the third direction) | 120° apart | nitrate, BF₃, H₂C=O; SO₂, nitrite, ozone, NO₂· |
  | 4 | `square`: a cross (AX₃E a T, AX₂E₂ straight) | 0, 90, 180, 270 | CCl₄, NH₃, H₂O |
  | 5 | `tbp` (projection): axial 90 / 270, equatorial 180 / 30 / 330; pairs equatorial | | PCl₅, SF₄, XeF₂, I₃⁻, ClF₃ (T-shaped) |
  | 6 | `octahedral` (projection): 90, 270, 30, 150, 210, 330; two pairs trans | | SF₆, XeF₄, BrF₅, ICl₄⁻ |
  | 7 | `pbp` (pentagonal bipyramid, 6 or 7 bonds): seven domains evenly spaced, 360/7° apart, the first up (a pair takes it); axial and equatorial are not told apart in 2D | | IF₇ |

  The root is the heavy-atom tree center; its heavy neighbors take its shape's bond domains in
  order (a trigonal root puts a multiply bonded neighbor up: H₂C=O, nitrate). Each other atom's
  shape turns so one bond points back at its parent; its largest heavy branch goes as straight
  as the shape allows, the others up first; H atoms fill what is left (CH₃OH: H–C–O–H with C's
  H's above and below; H₂O and CO₂ linear; CCl₄ a cross). The search keeps non-bonded atoms a
  bond length apart from each other where it can; where it can't, the sides facing each other
  get no lone pairs.
- **Shapes** (`shapes: {<atom map>: <shape>}`) override the default where they fit the atom:
  `linear` and `bent` (2 bonds, up to 2 pairs; bent's 2 pairs split the 240° gap: 50° and 130°
  with the bonds pointing down), `trigonal` (3 bonds, or 3 bonds and a pair in a 120° gap:
  ammonia drawn flat), `square` (2-4 bonds, at most 4 domains), `tbp` (5 domains, up to 3
  pairs), `octahedral` (6 domains, up to 2 pairs), `pbp` (7 domains, up to 1 pair). Any other shape is an error listing the
  shapes the atom can take; terminal atoms have none.
- **Lone pairs:** a center's go in its shape's free directions. An outer atom's go on the free
  sides of its label; when its bond is off-axis (30° grid), they turn with it, at the bond
  direction +90, +180 and +270°.
- `geometry: lattice`: the earlier layout, every bond on a square lattice (nitrate a T,
  acetic acid's CH₃ beside the C=O), at most 4 neighbors.
- **Bonds as electrons**, between the two element ink boxes:
  - `shared`: one column per bond order (O : : C, N : : : N), each column two dots across the
    bond, centered in the gap and at least 2 × `lone_pair.gap` from each label, so a shared
    pair sits visibly farther out than a lone pair.
  - `formal_charge`: each atom gets `order` electrons; `oxidation_state`: the more
    electronegative atom (Pauling, `chem.ELECTRONEGATIVITY`) gets all of them, equal atoms
    split. Assigned electrons pack outward from the owner's label like lone pairs (a pair, then
    one dot on the axis if odd). The labels don't move between the three modes.
  - The `oxidation_state` view also draws each atom's nonzero oxidation state as a charge text
    (H `+`, C `2−` in CH₃OH); display only, like `charge_labels`, which override it by atom map.
- **Bonds as lines** (`bonds: lines`, shared only): the same layout, labels and lone pairs, with
  each bond drawn as ordinary lines between the labels instead of shared-pair dots.
- **Hypervalent halogens:** a Cl, Br, I or At center with more bonds than RDKit allows (ClF₃,
  BrF₃, BrF₅, ClF₅, IF₇) is accepted in a Lewis structure when it keeps a closed shell (7 −
  charge − bond orders an even number ≥ 0); that number over 2 is its lone pairs (ClF₃ 2, BrF₅
  1, IF₇ 0). Every other atom is checked as usual, and outside `lewis` the SMILES still fails
  RDKit's valence check.
- **Limits (errors):** rings; more than 7 electron domains (or 7 with 2 or more pairs: XeF₅⁻), or 4 neighbors under `lattice`;
  trees that don't fit (neopentane); salts written as one SMILES (`salt:`, above, is for drawn
  structures, not Lewis ones); Lewis species in schemes.
  `validate` reports a triple bond assigned to one atom in `oxidation_state` (its 3 columns
  cross the middle of the bond) and wide `labels:` symbols that crowd the shared pairs.
- **SVG groups:** `species-<name>-labels`, `-lone-pairs`, `-radicals`, `-charges`, plus
  `-bonding-pairs` (shared) and `-bond-electrons` (assigned). There is no `-bonds` group.

## Drawn conventions (automatic)

- **Labels:** heteroatoms and explicit H atoms are labeled; carbons are not, except isolated
  ones and those chosen with `show_carbons` or a molfile alias. The H count goes on the side away from the bonds (H₂N– vs –NH₂);
  a shown CH₃ that would run into another label or bond is set the other way (H₃C), and `validate`
  reports a label that still overlaps.
- **Charges:** charges of ±1 are drawn as bars (⊕/⊖ geometry from the preset), in a ring with
  `charges.circled`; ±2 or more as digits then the sign ("2+", "2−", digits at `charge.digit_scale` ×
  label size). On a labeled atom they sit upper right, or above if the H is on the right. On an
  unlabeled atom they go on the bisector of the largest gap. A sign beside drawn lone pairs (or a
  circled / "2+" sign) moves outward until it clears the dots and bonds by 1 pt.
- **Not yet supported:** condensed labels that are not abbreviations or compositions of them (CH₃Cl as text),
  aromatic circles.
