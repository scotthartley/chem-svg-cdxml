# Catalytic cycles

Species on a circle joined by arc arrows, with entering and leaving tails, step labels inside,
off-cycle branches, and cycles that mesh at a shared event. Metal complexes (dative bonds, cis / trans
with `@SP`): `species.md`; every ligand placed in a named shape: `coordination.md`.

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

Examples: `examples/m6/m6_suzuki_cycle_x1.0.yaml`, `examples/m6/m6_enamine_cycle_x1.0.yaml`.

| Key | Type | Meaning |
|---|---|---|
| `cycle` | — | A catalytic cycle, in place of `steps` (not both). |
| `cycle.steps` | list of ≥ 2 | Each `to` is the next step's `from`, and the last `to` is the first `from`. Each species appears once round the circle (a second copy needs its own name). Two steps: an activation / deactivation pair, species at 12 and 6 o'clock. |
| `cycle.steps[].from` / `to` | name, or a list of names | A list puts those species at one place on the circle with "+" between (`from: [acid1, acid2]`; the matching `to` repeats the list in the same order): a row at 12 or 6 o'clock, a column at 3 or 9 (`cycle.stack: auto`; `row` or `column` sets every list position). Only species that all come back round the cycle share a position: a substrate that is used up enters on an `in: {species: ...}` tail, as products leave on `out:`. Example: `examples/m6/m6_anhydride_cycle_x1.0.yaml`. |
| `cycle.steps[].label` | text, or a list of lines | Drawn inside the circle by the step's arrow (richtext). A list stacks its lines, each centered, as a scheme's `above` / `below` (`label: [alkene coordination, migratory insertion]`): a long label on two lines keeps the circle smaller. The radius grows until every label clears the species, the other labels and the center text. Example: `examples/m6/m6_heck_precat_cycle_x1.0.yaml`. |
| `cycle.steps[].in` / `out` | text, `{text: ...}`, `{species: name}`, or a list of them | Entering tails join the arc in its first half; leaving tails branch off in its second half and end in a head. Consecutive texts on one side share one tail ("PhCHO, H+"); each species gets its own tail and is drawn as a structure. `{species: carbene, text: N2}` draws both on one tail: the structure, "+" and the text (`examples/m6/m6_sensitizer_cycle_x1.0.yaml`). A tail species must not be one of the cycle's species. In a list, a text beside a species gets a tail of its own (`in: [{species: arbr}, base]`: two tails). |
| `cycle.steps[].arrow_type` | `forward` (default) \| `equilibrium` \| `equilibrium_products` \| `equilibrium_reactants` | Equilibria draw ChemDraw's arc equilibrium arrow; tails join the outer shaft. No `retro` or `no_reaction` in a cycle. |
| `cycle.start` / `start_at` / `direction` / `center` | name / `top` \| `left` \| `bottom` \| `right` \| degrees / `clockwise` \| `counterclockwise` / text | See the example. `start` may be any species of a list position. Steps are numbered from `start` round. |
| `numbers`, `captions` | as for schemes | Bold number, then the caption, under each cycle species (tail and branch species too; `captions.md`). |
| `cycle.branches` | list of `{steps, angle}` | Off-cycle chains of straight steps (below). |

Every species is aligned to the one before it round the circle (`align: false` or `align_to` to
change that). No curved arrows in a cycle. Species are spaced so every arrow between neighbours is
the same length; a tail that would touch something tries other shapes, never moving the species,
and one still crowded is a `validate.py` problem.

## Branches (`cycle.branches`)

Off-cycle chains: a precatalyst activated into the cycle, a resting state or deactivation leaving
it. Example: `examples/m6/m6_heck_precat_cycle_x1.0.yaml`.

| Key | Type | Meaning |
|---|---|---|
| `cycle.branches[].steps` | list of ≥ 1 `{from, to, above, below, arrow_type}` | One chain (each `to` the next `from`) with exactly one end on the circle, one species: the last `to` for a branch entering the cycle, the first `from` for one leaving it. The chain's other species are drawn off the circle, once (not on a circle, not tail species, not in another branch); a list puts several in a row with "+". `above` / `below` as a scheme step's, beside the arrow; `arrow_type` forward, equilibrium (and its unbalanced forms) or no_reaction(_hash), not retro. No curved arrows, labels or tails. |
| `cycle.branches[].angle` | degrees | The chain's direction, counter-clockwise from 3 o'clock, in place of the line from the circle's center through the species. Needed on a meshed species of `cycles:`; useful when two branches meet one species. |

A branch that crowds a species, label, tail or arrow turns up to 30° off the radial, then
lengthens its arrows; still crowded is a `validate.py` problem (give it an `angle`).

## Interacting cycles (`cycles:` and `links:`)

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
| `links` | list of `{mesh: [a, b]}` | `a` and `b` are species on two different cycles; the steps leaving them are one event (transmetalation, SET). The two arcs face each other and touch. Each step meshes once; the meshes join every cycle in a chain or tree (no ring of meshes, no cycle left apart). No mesh label: the steps' own labels say what the event is. |
| `arrange` | `row` \| `column` | The first cycle turns so that its meshed arc faces right (row) or down (column); each later cycle faces back at its partner. |

- Meshed cycles may turn opposite ways (gears: Sonogashira) or the same way (antiparallel arcs:
  photoredox, where the two SET steps sit side by side). Choose each cycle's `direction` as the
  chemistry is usually drawn.
- Each species is drawn once, on one circle. A species made in one cycle and used in another (the
  malonyl radical) is drawn twice, as a leaving tail of the one and an entering tail of the other:
  give it two names with one SMILES (`malonyl`, `malonyl2`). There are no arrows between the
  cycles other than the touching arcs.
- `numbers` and `labels` are shared by all the cycles.
- Each cycle may have `branches`; one on a meshed species needs an `angle` (its radial points at
  the partner cycle).
- When the cycles' species or tails crowd each other near the touching arcs, the arrows of both
  grow (the circles do not move apart); still crowded is a `validate.py` problem.
- Text in labels, tails and the center takes the conditions markup (`schemes.md`, "Conditions
  text"): a charge on a whole label is `Ru(bpy)3^2+`, an excited state `"\\*Ru(bpy)3^2+"`.
