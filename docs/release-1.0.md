# 1.0 release plan

Drafted 2026-12-01, from 0.5.0 (commit 650c259). Items marked **[decide]** need the user's call
before work starts.

## What 1.0 promises

1. **Specs keep working.** A spec that validates on 1.0 still validates on every 1.x and renders
   the same up to style-spec corrections (noted in the CHANGELOG). Keys are removed only in 2.0;
   until then a deprecated key still works and `validate.py` warns about it.
2. **No silent wrong drawings.** Every combination in `references/feature-matrix.md` either works
   (✓, covered by an example or gallery case) or is refused by a schema error (✗). There are no `?` cells.
3. **The documented install paths work for a first-time user:** the claude.ai chat zip, the Claude
   Code plugin and the per-project symlink, each tried by a fresh agent.

New drawing features are optional for 1.0 (Phase C). Phases A, B and D are the release.

## Phase A: stability contract

**Done 2026-12-01** (A1–A7). A5's check also requires a date in the version's heading, so D6 must date `## 1.0.0`.

| # | Task | Done when |
|---|---|---|
| A1 | Optional top-level `schema: 1` key. A missing key means 1. A higher number is an error that names the version needed. | `scheme-schema.md` documents it; there's a test for a missing key, `1`, and `2` |
| A2 | Deprecation mechanism: a table of old key → new key in `spec.py`; `validate.py` prints `deprecated:` lines and still accepts the old key. | One test with a made-up deprecated key |
| A3 | Compatibility rule written in `scheme-schema.md` (top) and README: what 1.x may change (measured corrections, new keys, new errors for combinations that drew wrongly) and what it won't (renaming or removing keys, changing defaults that move approved renders without a CHANGELOG entry) | Written |
| A4 | `CHANGELOG.md`: a "1.0.0" entry summarising what's in it (milestones M1–M7, CDXML export, the chat and plugin builds) and an empty "Unreleased" section. Add to CLAUDE.md's Rules: every user-visible change adds a line under Unreleased; a release renames it. | File exists; CLAUDE.md rule added |
| A5 | Release workflow: the tag job fails if CHANGELOG.md has no section for the tag's version. | `release.yml` checks it |
| A6 | Make room in SKILL.md (151 lines, limit ~150): move the Mechanisms YAML example into `references/workflow.md`, keeping the numbered steps and a pointer. Target ≤ 135 lines so Phase C has room. | `wc -l SKILL.md` ≤ 135; `chat_skill.py --check` passes for both targets (CHAT_EDITS / PLUGIN_EDITS updated if they break) |
| A7 | Public API for scripts (decided: the five `extending.md` lists: `build_figure`, `Figure.root` / `Figure.cdxml`, `to_svg`, `rasterize`, `load_spec`) stable in 1.x, everything else internal. | Listed in `extending.md`; `chem_svg_cdxml/__init__.py` re-exports them |

## Phase B: coverage

**Done 2026-12-02** (B1–B3).

### B1. Close every `?` in the feature matrix

**Done 2026-12-02:** the matrix has no `?` or `✓ p` cells. Refused (user decision): chair and
polymer in resonance, polymer in a mechanism. The user approved the nine new gallery cases on
2026-12-02, after two rounds of review fixes: charge_labels ranked top right first, as snug
superscripts; italic hν; carbene contributors keep the reactant's positions; a cycle tail can give a
species + text.

There are 25 `?` cells and 7 `✓ p` cells (tried, not covered). Each one gets an example or gallery
case (✓) or a schema error (✗). Gallery additions need the user to approve the renders, so batch them
into one or two review rounds (`scripts/gallery.py --review`).

| Feature | `?` cells |
|---|---|
| `labels` | scheme step, resonance |
| `charges.circled` | scheme step, mechanism |
| `charge_labels` | scheme step, mechanism, resonance |
| `chair` | resonance, cycle |
| `polymer` | mechanism, resonance, cycle |
| `kekule` | single species, scheme step, resonance, cycle |
| `molfile` | mechanism, resonance, cycle |
| `triplet` | scheme step, mechanism, resonance, cycle |
| `salt` | mechanism, resonance |

`✓ p` to cover: `abbreviate` in a mechanism, `charges.circled` in resonance and cycle,
`charge_labels` in a cycle, `chair` in a scheme step, `polymer` with `new_row`, `salt` in a cycle.

Probable ✗ (refuse rather than build): `chair` and `polymer` in resonance, `polymer` in a mechanism
(the `chain_ends` route already covers propagation). **[decide]** each of these.

One gallery case can cover several cells. For example, a scheme with a Kekulé, circled-charge,
labelled species covers three. Aim for about 8 new cases, not 32.

### B2. Undefined behaviour

**Done 2026-12-01**; the user approved the gallery case m2_wrap_conditions_x1.0 on 2026-12-02.

- **Conditions wider than the row width** (style-spec Open 13). Decided (user, 2026-12-01): wrap
  the conditions text (style-spec.md §3.4); a piece that can't break is an error naming the step
  and the width needed.
- Sweep `NotImplementedError`s and bare exceptions reachable from a spec: each should be a schema
  error that names the key, not a traceback. Add a broken spec to `tests/broken/` for each.

### B3. Docs match the matrix

**Done 2026-12-02.** README Limits names every ✗ cell and exclusion; `tests/test_docs_limits.py`
checks it against the matrix. SKILL.md Known limits points to the matrix. The matrix's "Known
rough edges" list is gone (its one item, free anions, was fixed on 2026-11-30).

- README "Limits" and SKILL.md "Known limits" list exactly the ✗ cells and the exclusions in
  `feature-matrix.md`. Add a test that every ✗ feature named in the matrix appears in README Limits.
- Remove "Known rough edges" items that are fixed (the free-anion entry was fixed on 2026-11-30).

## Phase C: features

Decided (user, 2026-12-02): all five go in 1.0.

**Status (2026-12-02): C1–C5 merged into main** (one branch per feature, built in parallel), with their
gallery cases approved and the CDXML gates passed (phases 9, 10, 11 and C3's interhalogens in 4b;
style-spec §3.8, §18, §19). Later decisions: highlight colours also take CSS names (`red`); the E2
example draws the O···H transfer as a partial bond and `m1_hbond_x1.0` keeps the hydrogen bond; δ± keeps
1.0 pt from its own symbol and bonds; a lone H-first label (HO⁻, H₂O) is stored in CDXML as ChemDraw
stores its own. The style probe holds the specimens (⇒, both no-reaction arrows, the SN2 and
E2 transition states, and a sweep of dashed bonds at 0.5–2.5 × bond length, into labels, partial doubles and
H-bonds). The user's re-saves at x1.0, x0.8, x0.6 and presentation (2026-12-03) settled the dash count rule
(odd count nearest span / 1.3 x HashSpacing, at every style), the hydrogen bond's scaling, the centered partial
double and the m1_hbond label shift (explained; ours keeps the O on its atom, user decision); the presets and `new_preset.py`'s rules follow them (§3.8, §19). Nothing
open: a centered partial double's side is the drawer's choice in ChemDraw, and the ⇒ / no-reaction stroke widths
(hundredths of a point) aren't pursued (user, 2026-12-03). Phase C is done.

**References** (supplied 2026-12-02, `reference_renders/chemdraw/`, ACS x1.0 only, CDXML + SVG + PNG):
`arrows_retro_x1.0` (⇒ at HeadSize 600 / 1200 and no-reaction arrows with a cross and with a hash, at
HeadSize 1000 / 1500, each at two lengths, no text), `highlight_x1.0` (ChemDraw's red and blue on bonds,
a double bond, a wedge, an O of OH, an O⁻ with lone pairs and a curved arrow), `ts_x1.0` (SN2 and E2
transition states: dashed bonds, a solid + dashed partial double bond, a dotted hydrogen bond, δ− and ‡
typed as text, square brackets). References hold only what ChemDraw generates. Positions typed or placed
by hand use the existing rules and round defaults on a 0.5 pt grid; parameters comparable to existing
ones (bracket gaps, charge spots, polymer subscript offsets) keep the existing values.

**Other styles.** x0.8, x0.6 and presentation_x1.0 are not drawn by hand. Once our CDXML writer emits
the new features, `presets/probe/style_probe.yaml` gains a specimen of each (⇒, both no-reaction
arrows, a dashed bond, a partial double bond, an H-bond); the user re-saves the probe in each style
(§16), which measures those presets and doubles as a CDXML check. Colour doesn't vary by style and has
no probe specimen.

**Decisions (user, 2026-12-02):**

- Highlight colours are user-specifiable (name or hex). The default palette is Okabe–Ito: black
  #000000, blue #0072B2, vermillion #D55E00, bluish green #009E73, reddish purple #CC79A7, orange
  #E69F00, sky blue #56B4E9, yellow #F0E442.
- A coloured atom colours the whole atom: symbol, its H's, its charge sign and its dots (ChemDraw
  colours the symbol only).
- δ+ / δ− and ‡ are text at 0.75 × label size, like charge digits and polymer subscripts. δ± takes the
  charge digits' ranked spots; ‡ sits at the bracket's top right, offsets as the polymer subscript's.
- Transition states have two bond kinds: partial (dashed; a partial double bond is solid + dashed) and
  hydrogen bond (ChemDraw's dotted H-bond).
- The no-reaction arrow supports both ChemDraw marks, cross (default) and hash.

| # | Feature | Reference needed | Size | Recommendation |
|---|---|---|---|---|
| C1 | **Formula check:** `validate.py` prints each species' molecular formula. Optional `formula:` on a species is checked against the SMILES. SKILL.md step 2: compare the formula with the named compound. | None | Small | **In 1.0**: it catches SMILES written wrong from memory, the most likely silent error |
| C2 | **Retrosynthetic arrow (⇒)** `arrow_type: retro`; **no-reaction arrow** (crossed shaft) `arrow_type: no_reaction` | `arrows_retro_x1.0/x0.8/x0.6` (both arrows, with conditions) | Small–medium; CDXML gate | **In 1.0** |
| C3 | **Interhalogens** (ClF₃, BrF₅, IF₇) in Lewis structures: valence override before RDKit sanitisation | None (shapes already measured) | Small | In 1.0 |
| C4 | **Highlighting:** `highlight: {atoms: [maps], bonds: ["1-2"], color: red}` per species or step | `highlight_x1.0` (coloured atoms, bonds, label) for the CDXML colour table | Medium; CDXML gate | 1.1 unless wanted for teaching this term |
| C5 | **Transition states:** partial bonds (dashed), δ+/δ−, ‡ bracket | `ts_x1.0/x0.8/x0.6` (SN2 TS, E2 TS) | Large: needs new bond kinds and bookkeeping rules | 1.1 |

Leave for after 1.0 (already refused with errors): fused and spiro chairs, boats, Lewis species in
schemes, aromatic circles, internal CH₂/CH labels, polymers in resonance (B1).

Each feature that goes in follows the usual path: reference → `measure_refs.py` method →
style-spec section → preset keys → schema section → feature-matrix row (no `?`) → gallery case
(approved) → CDXML gate passed (`cdxml_gate.py --phase …`, ChemDraw re-save) → SKILL.md
Features row.

## Phase D: release candidate

| # | Task | Done when |
|---|---|---|
| D1 | Bump to `1.0.0rc1` (pyproject), build both targets | `chat_skill.py --check` passes for both |
| D2 | **M5 round r4** on the frozen RC (`examples/benchmarks/README.md`). Keep the 15 r3 prompts for comparison, and add about 6 new ones unlike any doc example, which exercise features added since r3: salts, `flip_about` / `wedge_on`, `cycle.start_at` and list positions, and the Phase C features that went in. | `trial.md` for each; totals compared with r3 (34/30) in `lessons.md`; all delivered |
| D3 | **Install-path trials:** run ≥ 3 of the r4 prompts through the chat zip (claude.ai) and ≥ 3 through the plugin, by a fresh agent with only the install instructions | Each delivers; friction goes to the inbox |
| D4 | Triage the r4 / D3 inbox. Fix anything that drew wrong; changes that only affect docs go into SKILL.md / schema. Repeat D2 only for prompts whose result changed. | Inbox empty |
| D5 | Full pre-commit checks (`pytest`, `check_rasterizer.py`, gallery) with `reference_renders/` present; `cdxml_gate.py --diff` for every phase, after the re-saves below | All pass |
| D6 | Update `docs/design.md` §10 (status line, "Later" row), README (version, install), CHANGELOG: fold the `## Unreleased` items into the `## 1.0.0` section (one 1.0.0 heading, dated) and start an empty `## Unreleased` | Written (done 2026-12-04) |
| D7 | Bump to `1.0.0`, commit, tag `v1.0.0` on main | Release workflow green; plugin branch and GitHub release published (done 2026-12-04; 1.0.1 the same day drops the chat and plugin builds' problem report for the author) |

**D5 re-saves (done 2026-12-03).** `--diff` now undoes a translation of the whole layout since the
re-save (the exact-ink canvas, aa4a291, moved files by 0.15–8 pt). The 23 files that no longer paired
(layout changes since their gates passed) were re-saved; the old re-saves are in
`reference_renders/resaves/phase<N>_pre1.0/`. Every phase (1–13) pairs every node and shows only what its
gate already accepted. Each new re-save has the element and attribute counts of the one it replaces, or
differs only where our output changed. One fix came out of it: ChemDraw applies its current curve
default to a curve without head attributes, and with an arrowhead as the default it drew the copolymer
slash as an arrow (ChemDraw's own polymer_x1.0 too), so the slash now says it has no heads (style-spec
§17). ChemDraw still writes the default on save (a ChemDraw bug); the phase 7 re-save was made with the
arrowhead removed by hand. Phase 13 (`show_h`) passed the same day. D5 still needs its full run before
the release.

## Order and dependencies

```
A1–A3 ─┐
A4–A5 ─┼─> B1 ─> B3 ─┐
A6 ────┤   B2 ───────┼─> D1 ─> D2, D3 ─> D4 ─> D5 ─> D6 ─> D7
A7 ────┘   C1, C3 ───┤
           C2 (after its reference) ─┘
```

Ask for the Phase C references (C2, and C4/C5 if they're in 1.0) at the start, so they arrive while A
and B are underway. Start with A6 (it unblocks SKILL.md edits) and A1–A4. B1 is the largest piece
of work: about 8 gallery cases, in two approval rounds.

## Decisions needed

1. ~~A7: which Python calls are public in 1.x.~~ Decided: the five in `extending.md`.
2. ~~B1: confirm the probable ✗ cells (chair / polymer in resonance, polymer in a mechanism).~~ Decided: refuse all three.
3. ~~B2: conditions wider than the row: error (recommended) or wrap.~~ Decided: wrap.
4. ~~Phase C: which features are in 1.0, and the references.~~ Decided: all five; references supplied 2026-12-02.

## After 1.0

Moved 2026-12-11: these items are now in docs/release-1.1.md (F3, F7) or docs/backlog.md.

- **Users' own styles and new features.** A preset built from the style probe (`new_preset.py`)
  covers the features the probe had when it was saved. When a release adds a feature with a probe
  specimen, users with their own styles need to re-save the probe. Needed: the probe's version
  recorded in each generated preset, a warning when a preset predates a specimen (naming the keys
  carried over from acs1996 instead of measured), and README instructions for the re-save.
  **Partly done (2026-12-03, user decision: fall back with a prominent warning):** a preset missing
  sections or keys loads with them derived from acs1996 (`derive.fill_missing`), and render.py /
  validate.py warn, naming the sections. Still open: the probe's version in each generated preset,
  for a specimen whose key already exists (a change of rule rather than a new key).
- **Cycle step labels on more than one line** (D3, chat heck_cycle): `label` takes one string, so
  "alkene coordination, migratory insertion" runs as one long line across the circle. It reads
  fine and collides with nothing; a list of lines, as `above` / `below` take, would be tidier.
- **A short vertical bond into an "I" label** (D3, chat heck_cycle): Pd–I drawn vertically, the
  clipped bond and the letter I read as two strokes. ChemDraw's clip gives the same; a workaround
  would be a layout choice (prefer I horizontal), not a geometry fix.
- **A layout for bridged ring systems** (inbox 2026-12-04, reserpine lactone): CoordGen scrambles
  most cages (camphor, cocaine, morphine, a lactone across a cyclohexane), and RDKit's own
  depictor and ring templates do no better. validate says to use a molfile (2026-12-07, user
  decision). A layout of our own: the fused system without the bridge, then a 1–2 atom bridge in
  perspective across its ring, its bond in front.
