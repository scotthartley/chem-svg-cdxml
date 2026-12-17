# Resonance, sequences, rows

Resonance contributors in brackets, a species drawn again, a new sequence on a new row, and
wrapping long schemes. Steps and conditions: `schemes.md`. Curved arrows: `mechanisms.md`.

```yaml
layout: {width: 504}                       # pt; default: the preset's wrap width (504 = 7 in)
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

Examples: `examples/m4/m4_nitration_x1.0.yaml`, `examples/m4/m4_resonance_x1.0.yaml`,
`examples/m2/m2_rows_x1.0.yaml`, `examples/m3/m3_radical_chain_x1.0.yaml` (row labels).

| Key | Type | Meaning |
|---|---|---|
| `steps[].new_row` | bool | Start a new sequence on a new row: `from` is required and the chain starts again. |
| `steps[].label` | string \| list | A row label ("Initiation") left of the row this step starts: only on the first step or a `new_row` step (see "Row labels"). |
| `steps[].over` | list of names | Reactants drawn above the arrow of a step with curved `arrows` (their arrows reach them there). Default: a later mechanism step's added reactants. Use it on the first step or a `new_row` step for an acid or base that only gives or takes a proton (`from: [nitric, sulfuric], over: [sulfuric]`). Names must be `from` names the step adds (not kept products); at least one reactant stays inline. |
| repeated names | — | A species named again later in the scheme (in any step) is drawn again: occurrence k is a copy with the id `name~k`, aligned to its own predecessor like any product. `numbers:` apply to the first occurrence. To give a copy its own options, declare it: `species: {"nitronium~2": {smiles: ..., align: false}}`. A copy that is a product drops the original's `orientation` (it aligns). |
| `steps[].resonance` | list of ≥ 2 names | Contributors in square brackets, joined by double-headed arrows. The first must be the previous step's first product (or the step is the first); that step's other products are drawn after the closing bracket ("] + HX"). The next step continues from the last contributor. No conditions. |
| `steps[].arrows` (resonance) | list of lists | List k is drawn on contributor k and must give contributor k + 1. Omit `arrows` for none. `overrides.arrows[].index` counts across the lists in order. |
| `layout.width` | pt | Wrap width. Rows break only between steps; a step too wide for it wraps its conditions (below); a unit that still can't fit alone is an error. Keep the default unless the user asks: a long mechanism taking three rows is expected. |

## Resonance

Contributors keep the first one's atom maps, connectivity (bonds ignoring order, H counts) and
total charge; each arrow list must turn contributor k into k + 1. They are aligned to the first
(orient only it). The brackets enclose every contributor's ink, its dots and curved arrows
included; the next step's curved arrows may reach into the bracket. Each contributor draws only the
lone pairs its arrows need: to show the same pairs on every contributor (both O
of acetate), give each one `show_lone_pairs` with the same maps.

Not a resonance contributor (schema errors): a species with `lewis`, `chair`, `polymer`,
`transition_state`, `bracket`, `haptic`, `aromatic_circles`, `coordination` or `loop`. No equilibrium arrow in a
resonance step (↔ only). Draw a chain as a SMILES species with `chain_ends` (`polymer.md`).

## Added reactants in mechanisms

In a step with curved arrows, the reactants it adds (`from` names after the kept products, e.g.
the base HSO₄⁻), or its `over` names, are drawn above its arrow, not as "+ X", side by side with
"+" between them; the arrow lengthens to fit them, and conditions above the arrow stack above
them. Steps without curved arrows keep "+ X". Omitted products are never drawn (nor their "+"). A
later step's added reactants need no `over:`. An added reactant keeps its own `orientation`: turn
it to bring its reacting atom toward the arrow's target (`orientation: {rotate: 180}` on HSO₄⁻).

## Rows

Units (the opening reactants; each step's arrow, conditions and products, with a following
bracket and the next step's added reactants) fill each row up to `layout.width`. A continuation
row starts with the reaction arrow at the left margin, except after a step with curved arrows:
its arrow stays with its reactants, and the next row starts with its products. Rows are
left-aligned, each with its own number baseline.

## Wrapped conditions

When a step (with its products, and what must stay on its row) is wider than `layout.width` on a
row of its own, or doesn't fit beside its row's opening reactants, its conditions wrap so that it
fits. A line breaks after ", " or "; " first, then at spaces; never inside `*…*`, parentheses or a
formula, never before punctuation, and never between a number and its unit; the fewest lines,
balanced. A wrapped stage's later lines line up with its text after "1. ". An escaped space
(backslash, space) keeps two words together. A piece that still doesn't fit is an error naming the
step and the `layout.width` it needs: shorten the text, or raise `layout.width` if the user agrees.
Example: `examples/m2/m2_wrap_conditions_x1.0.yaml`.

## Row labels

`label` on the first step or a `new_row` step names its row, as a radical chain's "Initiation",
"Propagation", "Termination" (`examples/m3/m3_radical_chain_x1.0.yaml`).

- Drawn left of the row in regular caption text, with the conditions markup (`*Step 1*` italic,
  `**A**` bold); a list stacks its lines, left-aligned. Each label is centered vertically on its
  row's arrow line, as a '+' is.
- The labels share one margin: left-aligned, the widest ending a structure gap before the rows. Every
  row keeps the margin, labeled or not, so the rows stay aligned. The margin counts in `layout.width`.
- A row the scheme wraps onto has no label; to label it, start it with `new_row: true`.
- Refused: `label` on any other step, on a resonance step (start the row with a reaction step), an
  empty line. A catalytic cycle's step `label` is the step's own label (`cycles.md`).
