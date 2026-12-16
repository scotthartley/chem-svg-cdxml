# Pre-1.1 consolidation of the rendering code

## Context

The 12-09 refactor (six stages, `references/lessons.md` 2026-12-09) left the package clean. Since then
F1–F10 added haptic, coordination, bicyclic, atrop, chair_2, polymer_2, interacting cycles, branches and
loops. Each feature was bolted on where it was needed, so:

- **Re-invented helpers.** The new modules carry private copies of geometry and RDKit helpers.
- **The spec kind is decided in four places.** `figure.py` says it is "the one place", but
  `scripts/render.py` and `scripts/validate.py` decide again, and a single cycle and interacting cycles have
  parallel paths through checks, CDXML records and the render report.
- **Each species feature is spread over 5–7 files.** spec.py (validators, resonance refusals,
  parse marks), chem.py (`_layout` if-chain, `to_molecule` finishes, raw prop strings), species.py
  (`reference_for`, `scheme_prepared`, M1 `molecules`, `with_geometry`), and `Prepared` flags whose names
  no longer say what they mean (`haptic` also covers coordination, `chair_ring` also covers bicyclic
  cages).

The goal: the same output, byte for byte, from code where adding feature 11 touches one table entry
plus its own module. The user chose all three tiers.

## Sessions and status

One session per group, each ending with a commit per stage; a session starts with "do the next
stages of docs/refactor-1.1.md" and marks its stages done here.

- [x] Session 1: stages 1–2 (tier 1), 2026-12-16 (lessons.md 2026-12-16)
- [x] Session 2: stages 3–5 (tier 2), 2026-12-16 (lessons.md 2026-12-16, stages 3–5)
- [x] Session 3: stages 6–7 (tier 3: feature table, parse, layout), 2026-12-16 (lessons.md 2026-12-16, stages 6–7)
- [x] Session 4: stage 8 (one species path, polymer split), then the docs commit, 2026-12-16 (lessons.md 2026-12-16, stage 8)

Golden baseline: `build/golden/pre-cleanup/`, written on 9b9135b (2026-12-16). Every stage compares
against it; don't clear `build/` until session 4 is done (rewrite it on 9b9135b if it is lost).

## Method (every stage)

- Baseline (done, see above): `uv run python scripts/golden.py --write pre-cleanup` on 9b9135b.
- After each stage: `golden.py --compare pre-cleanup` must show **zero** differences. Then `uv run pytest`,
  `uv run python scripts/check_rasterizer.py` and `scripts/gallery.py` (no gallery changes expected), then commit.
- As in 12-09 stage 1, replace a duplicate only where the arithmetic is the same operation for
  operation. Where it isn't (for example `round(...)` or a different `atan2` sign), keep the local copy
  and note why in lessons.md.
- `tests/test_module_boundaries.py` must keep passing. A helper used across modules becomes public.
- After any new module: `git add` it before `chat_skill.py --check` (lessons 12-09).

## Tier 1: mechanical (stages 1–2)

### Stage 1: shared helpers
Found by an AST scan for structurally identical functions:
- `cycle._block` = `loop._block` → one `richtext.stacked_lines(texts, preset, src)`.
  `cycle._lines_box` = `loop.richtext_box` → `richtext.lines_box`.
- `bicyclic._unit`, `chair._unit` (vector) → `geometry.unit` if the arithmetic matches, else one
  `geometry.unit_exact`. `cycle.unit_vec(a, b)` → geometry.
- Angle → screen vector: `bicyclic._dir`, `coordination._unit` (degrees) and `cycles._unit` (radians) →
  one `geometry.screen_dir(deg)` (+ the radians form). Check each against `arc_point`.
- `haptic._name` = `ts._name` → `chem.atom_name` (chem already has `_atom_name`; merge them).
- The map → index dicts (10 copies in atrop, chair, chem, coordination, haptic, polymer, ts) →
  `chem.idx_by_map(mol)`, next to the existing `_idx_by_map`.
- `atrop.has_axes` / `haptic.is_haptic` keep their names (domain predicates), but both use a
  `chem.has_atom_prop(mol, PROP)` helper.
- `charges.box_dist` ×2 and `dots.box_dist` → `geometry.point_box_dist` if it's the same rule.
- `spec.TransitionState.pairs` / `Species.map_pairs` → one module function.

### Stage 2: one pinned RDKit depiction and prop constants
- `chair.pinned_layout` and polymer.py's two inline copies (`SetPreferCoordGen(False)` +
  `Compute2DCoords(coordMap)` + restore, lines ~313 and ~652) → `chem.pinned_layout(mol, coord_map)` with
  a `prefer_coordgen(flag)` context manager. `layout_2d` and `coordination._sub_layout` use the same
  context manager.
- Raw prop strings in chem.py (`"_hapticMetal"`, `"_coordShape"`, `"_aromCircle"`) → the owning module's
  constant, as `POLY_SEG` / `TS_PROP` already are (move them to chem.py's prop block if importing them would
  create a cycle).

## Tier 2: one dispatch (stages 3–5)

### Stage 3: one cycles layout for consumers
- `Figure` keeps one `cycles: CyclesLayout`. A `cycle:` spec becomes a `CyclesLayout` holding its single
  `CycleLayout` under the key `""`, with no meshes and `root` = that cycle's root (ids stay `cycle-…`, so the
  SVG doesn't change). `cycle.build_cycle` stays the engine. Add `cycles.single(spec, …)`.
- `geometry_checks.check_cycle` and `check_cycles` merge: the message prefix is `cycle` for key `""` and
  `cycle <name>` otherwise (same text as now).
- `cdxml_writer.cycle_records` and `cycles_records` merge (they already share `_cycle_into`).
- `Figure.kind` keeps `"cycle"` vs `"cycles"`. `Figure.cycle` becomes a property returning the single
  cycle (tests and scripts use it).

### Stage 4: Figure as the only dispatcher
- Each layout kind gets the same small surface: `species`, `records(spec, offset)` (CDXML),
  `problems()` (geometry checks), `crop_boxes(offset)` and `report()` (render.py's stderr lines). Put these
  as methods or as functions in one table in `figure.py`.
- `scripts/render.py` (`render`, the crop-box block, the cycle and mesh prints) and
  `scripts/validate.py::_checked_layout` (the four-way branch) call `build_figure` and these methods instead
  of re-deciding the kind. validate keeps its M1 / electron-check order and its "chemistry" vs
  "chemistry/layout" prefixes (golden covers validate output).
- `Figure.cdxml` and `Figure.species` lose their if-chains.

### Stage 5: Prepared flags named for what they mean
- `Prepared.haptic` → `own_layout` (nothing aligns to it and it aligns to nothing: haptic, coordination). Fold
  `ts` in if every use means the same thing (in `scheme_prepared` and `_layout`'s ref filter it does).
- `Prepared.chair_ring` → `geometric_stereo` (atoms whose stereo the drawn geometry shows: a chair ring,
  a cage's flat atoms). The same for the `to_molecule` parameter.
- `species.reference_for` / `scheme_prepared`'s repeated `sp.transition_state is not None or sp.haptic or
  sp.coordination …` tests → one `aligns(sp)` predicate. Stage 6 replaces it with the table.

## Tier 3: a species-feature table (stages 6–8)

New module `src/chem_svg_cdxml/features.py`, imported lazily where the call sites are (as chem.py already does):

```python
@dataclass(frozen=True)
class Feature:
    name: str                      # "polymer", "transition_state", "haptic", ...
    on: Callable[[Species], bool]  # does the spec species use it
    source: Callable | None        # replaces parse_smiles (polymer.assemble, ts.parse)
    mark: Callable | None          # parse-time props (haptic.mark, coordination.mark, atrop.mark, mark_aromatic)
    layout: Callable | None        # (mol, LayoutOptions) -> Prepared | None: chem._layout's branch
    finish: Callable | None        # (rdmol, Molecule): to_molecule's haptic / atrop finish
    own_layout: bool               # aligns to nothing; nothing aligns to it; no _faces_away flip
    resonance: str | None          # why it can't be a resonance contributor (spec.py's message)
FEATURES: list[Feature] = [...]    # chem._layout's current order: polymer, chain end, haptic, coordination, ts, chair, bicyclic, atrop
```

### Stage 6: parse and spec checks
- `spec.parse_species`: `source` then `mark` from the table, in today's order.
- spec.py's resonance block (eight near-identical `if sp.X: raise`) → a loop over `FEATURES` plus the
  entries that aren't features (`bracket`, `loop`), messages unchanged.

### Stage 7: layout
- A `LayoutOptions` dataclass (`rotate`, `flip_h`, `flip_v`, `chicken_foot`, `stubs`, `registry`, `preset`) replaces
  `chem.prepare` / `_layout`'s 16 positional parameters and the per-feature
  `haptic_params` / `coord_params` / `chair` / `bicyclic` arguments. A feature reads its preset section from
  `preset`.
- `chem._layout`: first feature whose `layout` returns a Prepared wins. After that comes the alignment
  search (unchanged), then the default layout.
- `to_molecule`'s finishes loop over `finish`.
- `species.reference_for`, `scheme_prepared` and `_faces_away` read `own_layout` (the stage 5 predicate is
  removed).

### Stage 8: one species path
- `species.molecules` (M1) calls the same `chem.prepare` as `scheme_prepared` (no refs). Lewis stays a separate
  branch, because it is a different layout. Then `chem.from_smiles` / `from_molfile` become thin wrappers over
  `prepare` (placed.py's loop and compare.py use them) or go away.
- **Golden is the gate here:** the paths look equivalent (from_smiles = condense, layout_2d, orient; from_molfile =
  `_orient_molfile(rotate or 0)`), but if any spec differs, stop. List the difference and either
  keep the M1 branch or ask the user.
- `polymer.py` (1429 lines) splits along its seams: `polymer.py` (assemble, schema-side helpers),
  `polymer_layout.py` (`layout`, `chain_layout`, `_tree_layout`, `orient`), `polymer_marks.py` (`finish` and the
  `BracketPair` / `PolymerMarks` placement). Whole line ranges move by script, as in 12-09 stage 4.

## Docs (last commit)
- `docs/design.md` §2: the module list is stale (no haptic, haptic_draw, atrop, bicyclic, coordination,
  cycles, loop, ink, arrow_fit, derive). Add these and `features.py`. Add one paragraph on the feature table:
  how to add a species feature.
- `references/extending.md`: only if it describes adding a feature.
- `references/lessons.md`: a dated entry per stage (what was merged, what was kept and why).
- `docs/release-1.1.md` "Done on dev-1.1": a "pre-release consolidation" bullet.
- No CHANGELOG line (nothing user-visible). The public API (`__all__`, `Figure.root`, `Figure.cdxml`) doesn't change.

## Critical files
`src/chem_svg_cdxml/{chem,species,spec,figure,cycle,cycles,loop,geometry_checks,cdxml_writer,polymer,chair,
bicyclic,coordination,haptic,atrop,ts,richtext,geometry}.py`, new `features.py`, `scripts/{render,validate}.py`,
the tests that call `check_cycle` / `cycle_records` / `Prepared` (test_cycle*.py, test_cdxml_cycle.py, test_loop.py,
test_charges.py).

## Verification
- `golden.py --compare pre-cleanup`: zero differences after every stage (SVG, CDXML and validate output of every
  example, test spec and broken spec, plus every reference render and gate phase).
- `uv run pytest` (including test_module_boundaries, test_gallery, test_chat_skill),
  `scripts/check_rasterizer.py`, `scripts/gallery.py` (no changes), and
  `chat_skill.py --check` for both targets.
- A line-count check per stage, so the consolidation shows: chem._layout's branch count, spec.py's resonance block,
  and the number of `sp.haptic` / `sp.transition_state` / `sp.coordination` tests outside features.py (target: 0
  in species.py).
