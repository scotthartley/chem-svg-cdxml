# chem-svg-cdxml: design brief

The original design brief for development sessions (CLAUDE.md). New users: start with
[README.md](../README.md). Section numbers (§) are cited throughout the code and
`docs/style-spec.md`; where this brief and `style-spec.md` disagree, `style-spec.md` wins.

A Claude Code skill for producing chemical structures, reaction schemes, and arrow-pushing mechanisms in the style of ChemDraw's ACS Document 1996 setting as **SVG**, for direct use in vector editors (Inkscape; Affinity via `--affinity`) and documents.

Target usage: in any Claude Code session, the user asks in plain language, e.g.

> Draw the mechanism for electrophilic nitration of benzene, including all curved arrows and resonance structures.

Claude writes a declarative scheme spec (YAML), runs the scripts in this repo to validate and render it, **looks at the rendered PNG**, iterates until it is right, and returns `.svg` + `.yaml` + `.cdxml` (+ `.png` preview).

**Why SVG first.** Claude can rasterize SVG and inspect the result itself, which closes the visual feedback loop. CDXML output cannot be visually verified without ChemDraw. SVG is therefore what Claude checks, and it remains the primary output. A CDXML writer was added later from the same layout model (`docs/style-spec.md` §13); it was checked through ChemDraw re-saves and aims for visual consistency, not ChemDraw's chemical reading of every label.

Items marked **[VERIFY]** are assumptions that have not been confirmed and must be checked (against reference renders or by measurement) before code depends on them.

---

## 1. Design principles

1. **Claude writes chemistry; scripts write geometry.** Claude never hand-edits SVG coordinates. It edits the YAML spec and re-renders.
2. **Our renderer owns the style.** No external program does the drawing, so the renderer must implement ACS conventions exactly (bond offsets, label clearance, wedge shapes), measured in pt.
3. **Look before delivering.** Every render produces a PNG, and Claude inspects it, including zoomed crops of dense regions (arrowheads, labels, lone pairs).
4. **Numbers before pictures.** Structural, electron-bookkeeping, and geometric checks run first, so visual inspection is spent on aesthetics rather than on catching errors a script can find.
5. **Editable output.** Clean, flat, grouped SVG with real text (Helvetica by default) that opens sensibly in Inkscape (Affinity: render with `--affinity`, which writes arrowheads as separate shapes and bold/italic as face names).
6. **Curated memory.** Use sessions log problems; development sessions turn them into fixes, tests, or lessons (§9).

---

## 2. Repository layout

```
chem-svg-cdxml/
├── SKILL.md                 # Entry point for use sessions (keep < ~150 lines)
├── CLAUDE.md                # Instructions for development sessions in this repo
├── README.md                # Introduction and installation
├── CHANGELOG.md             # User-visible changes, per release
├── docs/design.md           # This file (design brief)
├── docs/release-1.0.md      # The 1.0 release plan (phases A–D)
├── docs/release-1.1.md      # The 1.1 plan; docs/backlog.md: work not scheduled for a release
├── docs/style-spec.md       # Numeric style spec + drawing conventions (measured)
├── docs/lessons.md          # Curated, dated lessons (dev sessions only)
├── docs/renderer-spike.md   # M0 spike result (§4.1)
├── pyproject.toml / uv.lock # Pinned environment
├── fonts/                   # Metric font(s) for label measurement (see §4.3)
├── presets/
│   ├── acs1996.yaml         # also acs1996_x0.8, acs1996_x0.6; presentation_x1.0 (generated, §16 of style-spec.md)
│   ├── cdxml/               # CDXML header and nickname templates per preset
│   └── probe/               # The style probe for new presets
├── references/
│   ├── schema/              # Authoritative YAML schema, one file per feature (index.md first)
│   ├── workflow.md          # Worked example: request to mechanism
│   ├── feature-matrix.md    # Which features work in which contexts (✓ / ✗)
│   └── extending.md         # Project-side styles, groups, molfiles, scripts
├── reference_renders/       # local only (gitignored)
│   └── chemdraw/            # User-supplied ChemDraw SVG/PDF exports (visual ground truth)
├── src/chem_svg_cdxml/
│   ├── spec.py              # Load + validate YAML; parse each species (parse_species)
│   ├── species.py           # Species laid out, aligned and decorated for drawing (DISPLAY_STEPS)
│   ├── chem.py              # RDKit: parse, 2D coords, stereo, ring perception; prepare (feature, aligned or own layout)
│   ├── align.py, lewis.py   # Alignment to a reference species (MCS, pinned core); Lewis layout and oxidation states
│   ├── electrons.py         # Electron-bookkeeping validator for curved arrows
│   ├── fontmetrics.py       # Text measurement for labels and captions
│   ├── draw_mol.py          # ACS molecule renderer → scene graph
│   ├── charges.py, dots.py  # Drawer's charge signs and their placement; lone pairs, radicals, Lewis bond electrons
│   ├── decorations.py       # Polymer marks, wavy ends, salts, TS / bracketed-ion brackets around a drawn species
│   ├── layout.py            # Scheme layout: species, arrows, text, brackets
│   ├── row.py               # Rules shared by scheme rows and cycles: axis anchor, '+', number baseline
│   ├── mechanism.py         # Lone pairs, radicals, curved-arrow geometry
│   ├── parts.py             # Drawn species and arrows as obstacles (segments, boxes, dots)
│   ├── label_checks.py      # Checks on one drawn species: label overlaps, crossings, Lewis dots
│   ├── geometry_checks.py   # Checks on a whole scheme, mechanism or cycle
│   ├── features.py          # Species-feature table: what each feature does in parsing, checks and layout (below)
│   ├── abbrev.py, chair.py, ts.py   # Abbreviations, chairs (fused, spiro, boat), transition states
│   ├── polymer.py, polymer_layout.py, polymer_marks.py   # Polymers: assembly; backbone layout; brackets, subscripts, stretched bonds
│   ├── haptic.py, haptic_draw.py   # Haptic complexes and aromatic circles: layout; their η marks drawn
│   ├── coordination.py, bicyclic.py, atrop.py   # Coordination geometry; bridged bicyclic cages on templates; atropisomers
│   ├── cycle.py, cycles.py, loop.py   # A catalytic cycle; interacting cycles; propagation loops
│   ├── arrow_fit.py, ink.py # Curved-arrow geometry and the rules a curve is judged by; distance to drawn ink
│   ├── arrows.py, brackets.py # Reaction arrows; square brackets
│   ├── richtext.py, colors.py, formula.py   # Conditions and label text (lines, stacked blocks); highlight colours; formula check
│   ├── scene.py, geometry.py, graph.py   # Scene graph; 2D helpers; graph walks (a bond's side, ring systems)
│   ├── placed.py, preset.py # Placed species (and M1 rows, the text under a species), preset access
│   ├── figure.py            # Spec → laid-out figure (shared by render.py and the gallery)
│   ├── crop_boxes.py, derive.py   # render.py --crops boxes; a preset's unmeasured values derived from acs1996 (style-spec.md §16)
│   ├── svg_writer.py        # Scene graph → SVG
│   ├── cdxml_writer.py      # Same layout → CDXML (style-spec.md §13)
│   └── preview.py           # SVG → PNG, zoomed crops, side-by-side comparisons
├── scripts/                 # CLI: render, validate, compare, measure_refs, cdxml_gate, new_preset, gallery, chat_skill (CLAUDE.md, Tools)
├── templates/               # Curated molfiles with hand-set 2D coordinates
├── examples/                # Specs by milestone (m1/ … m7/) and M5 benchmarks (benchmarks/)
├── tests/
│   ├── gallery/             # Approved renders for regression comparison
│   └── test_*.py
└── issues/                  # local only (gitignored)
    └── inbox.md             # Append-only log written by use sessions
```

Installation (per project, by symlink): README.md.

**Species features.** A species feature (a polymer, a transition state, a haptic or coordination complex, a
chair, a bridged cage, an atropisomer, …) is one `Feature` entry in `features.FEATURES`: when the spec species
uses it (`on`), how the species is read (`source`, in place of its SMILES or molfile) and marked on its RDKit
atoms and bonds (`mark`), why it can't be a resonance contributor, its layout (`layout`: the first that
returns a `chem.Prepared` wins in `chem._layout`, before alignment to a reference), its changes to the default
layout (`relayout`), the marks `chem.to_molecule` draws from its props (`finish`), and whether it has its own
layout that nothing aligns to (`own_layout`). M1 species and scheme species go through the same
`spec.parse_species` and `chem.prepare`. Adding a feature means writing its module, its `Species` field and
validators in spec.py, and one table entry; the entry's place in the list is its place in each pass.

---

## 3. Style

### 3.1 ACS Document 1996 base values (ChemDraw)

| Parameter | Value |
|---|---|
| Fixed bond length | 14.4 pt |
| Line width | 0.6 pt |
| Bold width | 2.0 pt |
| Margin width | 1.6 pt |
| Hash spacing | 2.5 pt |
| Bond spacing | 18 % of bond length (2.592 pt at base) |
| Chain angle | 120° |
| Atom label font / size | Helvetica / 10 pt |
| Caption font / size | Helvetica / 10 pt |

Font family is a preset parameter (`font_family`). The default is Helvetica, one of the two fonts named in ACS guidance (Arial or Helvetica); presets can switch to Arial.

### 3.2 Scaled presets

Every length and font size is multiplied by *k*, **except** parameters listed in `exempt` (line width at minimum). The renderer computes geometry at the scaled values directly; no post-hoc SVG scaling is needed.

| Parameter | ×1.0 | ×0.8 | ×0.6 |
|---|---|---|---|
| Bond length | 14.4 | 11.52 | 8.64 pt |
| Bond spacing | 2.592 | 2.074 | 1.555 pt |
| Bold width | 2.0 | 1.6 | 1.2 pt |
| Margin width | 1.6 | 1.28 | 0.96 pt |
| Hash spacing | 2.5 | 2.0 | 1.5 pt |
| Label/caption size | 10 | 8 | 6 pt |
| Line width (exempt) | 0.6 | 0.6 | 0.6 pt |

**[VERIFY]** against the user's ChemDraw presets: exact values, rounding, and whether arrows or arrowheads are also exempt.

### 3.3 Rendering conventions the renderer must implement

These are the rules ChemDraw normally applies. Several are **[VERIFY]**: measure them from `reference_renders/chemdraw/` and record the results in `docs/style-spec.md`.

**Bonds**
- Single bonds: stroked line, `line_width`, butt caps.
- Double bonds in rings: second line inside the ring, offset by `bond_spacing`, shortened at both ends. **[VERIFY]** shortening amount.
- Acyclic double bonds: centered (two lines symmetric about the bond axis) or offset toward the substituent side, following ChemDraw's choice. **[VERIFY]** the rule, especially for terminal and C=O bonds.
- Triple bonds: centered, three lines.
- Bonds to labeled atoms stop `margin_width` short of the label's glyph box.

**Stereo**
- Wedge: filled triangle from a point at the stereocenter to width `bold_width` at the far end. **[VERIFY]** wide-end width against ChemDraw.
- Hashed wedge: lines perpendicular to the bond at `hash_spacing`, widening along the bond.

**Labels**
- Heteroatoms and terminal carbons with attached H are labeled (e.g., OH, NH₂, CH₃ where shown explicitly). Implicit H are attached on the side away from bonds (H₂N vs. NH₂ orientation).
- H counts are subscripts; charges are superscripts at the upper right, or circled per user preference.
- The label's anchor is the element letter's visual center, not the text baseline.

**Schemes**
- Compound numbers: bold, centered below the structure.
- Reaction arrows: `line_width`, filled arrowhead. **[VERIFY]** head dimensions against ChemDraw.
- Conditions: reagents above the arrow, solvent/temperature/time below, with true subscripts.
- Resonance: square brackets around the set; ↔ arrows between contributors.
- Ring orientation consistent across a scheme (structures aligned to a common core).

**Mechanisms**
- Lone pairs: two dots placed in the largest angular gap around the atom, clear of the label. Radical: one dot.
- Two-electron curved arrows: cubic Bézier, full arrowhead. One-electron: fishhook (half arrowhead).
- The tail starts at the electrons (lone-pair dots or bond midpoint). The head ends at an atom (new lone pair or charge) or at the midpoint between two atoms (new bond), stopping short of labels.
- Arrows bow away from the molecule's centroid unless the spec overrides. Every arrow is one cubic set by its ends and end directions (a C or an S); the planner prefers ChemDraw's arc and gives way to another curve only for a poor exit or a clash, by one cost (`docs/style-spec.md` §4.2).

---

## 4. Renderer architecture

### 4.1 Own renderer, RDKit for chemistry

RDKit provides parsing, sanitization, 2D coordinates, ring info, stereo-bond assignment, and core alignment. **Drawing is our own code** (`draw_mol.py`), because mechanisms need:

- exact atom coordinates and label bounding boxes in the final SVG frame, so arrows, lone pairs, and clearance checks share one coordinate system;
- full control over ACS conventions (double-bond placement, label clearance, wedge geometry).

**M0 spike:** render the M1 test set with RDKit's `MolDraw2DSVG` (ACS1996 mode) as a baseline, and compare it against ChemDraw references. If RDKit output is close enough that wrapping it is simpler, document why and revise this section before building the custom renderer.

### 4.2 Scene graph

`draw_mol.py`, `layout.py`, and `mechanism.py` produce a backend-agnostic scene graph: lines, filled polygons, Bézier paths, text runs, and groups, all in pt. `svg_writer.py` serializes it. Geometric checks run on the scene graph, not on SVG text.

### 4.3 Text measurement

Label layout and clearance require real glyph metrics.

- Default font: **Helvetica**. On macOS, measure with `fontTools` from the system Helvetica (`/System/Library/Fonts/Helvetica.ttc`, a TrueType collection; select the Regular and Bold faces by name). **[VERIFY]** the path and face names on the user's macOS version.
- Fallback for environments without Helvetica: system Arial where installed (Windows, Linux with the MS core fonts), so the SVG's second family is the font measured; else (e.g., cloud sessions) a freely redistributable Helvetica clone such as TeX Gyre Heros or Nimbus Sans, bundled in `fonts/`. **[VERIFY]** that its advance widths match system Helvetica closely enough. Compare widths for the label character set (C H N O S P F Cl Br I, digits, +, −, parentheses) and record the maximum deviation in pt at 10 pt.
- `fontmetrics.py` records which font file was actually used for every render, and warns when the fallback was used.
- Emit real `<text>` elements with `font-family="Helvetica, Arial, 'TeX Gyre Heros', 'Nimbus Sans', sans-serif"`, so text stays editable.
- Previews must render with the same font that was used for measurement. Point the rasterizer at the same font file, or the PNG will not match the metrics.
- **[VERIFY]** that Affinity's SVG import positions `<text>` identically, including baseline and `dominant-baseline`. If not, use `x`/`y` baselines only (no `dominant-baseline`), or provide an optional text-to-outlines export.

### 4.4 SVG output rules

- Root `width`/`height` in pt, with `viewBox` in pt, so 1 user unit = 1 pt.
- No `transform` attributes in output (bake all coordinates), no clip paths, no `vector-effect`.
- Exception: arrowheads are `<marker orient="auto">` (`markerUnits="userSpaceOnUse"`) in one `<defs>`,
  the one implicit transform. The renderer places each head on its path's end along the end
  tangent, so a head follows when the curve is edited (Inkscape, browsers). Affinity drops markers
  on import, so `render.py --affinity` writes each head as a separate filled shape instead.
- Bold and italic text: the font family list with `font-weight` / `font-style`. `--affinity` writes
  a bare face name in `font-family` (`Helvetica Bold`, `Helvetica Oblique`) instead, the only form
  Affinity imports as bold or italic; Inkscape and Chrome can't resolve a face name.
- Strokes: `stroke-width` explicit on every element, butt caps unless a convention requires round.
- Groups with meaningful `id`s, e.g. `species-benzene`, `species-benzene-bonds`, `species-benzene-labels`, `arrows-step-1`, `conditions-step-1`, `numbers`. These appear as layer or object names in the editor.
- Black on transparent background; no white rectangle.
- Coordinates rounded to 0.01 pt for clean diffs.

---

## 5. Scheme spec (YAML) — sketch

The authoritative schema lives in `references/schema/`. Key ideas:

- **Atom maps** (`[C:3]`) give atoms stable identities across the whole scheme, and arrows reference them. Map numbers are global within a scheme.
- Hydrogens or other atoms involved in arrows must be explicit and mapped.
- Species can come from SMILES or from a curated molfile in `templates/`.

```yaml
preset: acs1996
layout: {width: 504}         # pt (7 in); rows wrap between steps to stay within it
species:
  benzene:     {smiles: "[CH:11]1=[CH:12][CH:13]=[CH:14][CH:15]=[CH:16]1", orientation: {rotate: 180}}
  nitronium_2: {smiles: "[O:1]=[N+:2]=[O:3]"}
  sigma_a:     {smiles: "[H:17][C:11]1([N+:2](=[O:3])[O-:1])[CH+:12][CH:13]=[CH:14][CH:15]=[CH:16]1"}
  # sigma_b, sigma_c, bisulfate, nitrobenzene, sulfuric_2 ... (examples/m4/m4_nitration_x1.0.yaml)
steps:
  # row A (nitronium formation) first; then a second sequence on a new row:
  - new_row: true
    from: [benzene, nitronium_2]
    to: sigma_a
    arrows:
      - {from: "bond(11=12)", to: "between(11,2)"}
      - {from: "bond(2=1)", to: "atom(1)"}
  - resonance: [sigma_a, sigma_b, sigma_c]      # in square brackets, joined by ↔
    arrows:                                     # list k turns contributor k into k + 1
      - [{from: "bond(13=14)", to: "between(12,13)"}]
      - [{from: "bond(15=16)", to: "between(14,15)"}]
  - from: [sigma_c, bisulfate]                  # the base sits above the arrow
    to: [nitrobenzene, sulfuric_2]
    omit: [sulfuric_2]                          # regenerated: in the bookkeeping, not drawn
    arrows:
      - {from: "lp(9)", to: "between(9,17)"}
      - {from: "bond(11-17)", to: "between(11,16)"}
numbers: {nitrobenzene: 1}
overrides:                   # escape hatch for aesthetics, applied after auto-layout
  arrows:
    - {step: 4, index: 0, bow: left, bulge: 0.6}
```

Arrow endpoint vocabulary: `lp(n)`, `atom(n)`, `bond(n-m)`, `between(n,m)`, and `electron(n)` for radicals. Arrow types: `two_electron`, `fishhook`. The `overrides` block is how visual iteration happens: Claude adjusts semantic parameters (bow side, approach side, bulge, label side, rotation), never raw coordinates.

---

## 6. Validation and iteration loop

Run in order on every render. Failures return actionable messages; Claude fixes the spec and re-runs.

1. **Spec validation.** Schema, references resolve, map numbers consistent.
2. **Chemistry validation (RDKit).** Species sanitize; valences and formal charges are sane.
3. **Electron bookkeeping** (`electrons.py`):
   - Apply each curved arrow to an explicit electron model (bond orders, lone pairs, formal charges) of the step's starting species.
   - Compare the result, as atom-mapped canonical SMILES with charges, to the declared product(s).
   - For resonance sets: contributors share atoms, connectivity, and total charge, and the arrows interconvert them.
4. **Geometric checks** (`label_checks.py` per species and `geometry_checks.py` per figure, numeric, on the scene graph):
   - Curved arrows crossing bonds, labels, or other arrows.
   - Arrowheads or tails within `margin_width` of label glyph boxes.
   - Lone pairs overlapping bonds or labels.
   - Text overlapping structures.
   - Species overlapping, or gaps outside tolerance.
5. **Visual inspection.**
   - Render the full PNG at ≥ 4× (≈ 300 px per inch of output at minimum).
   - Render automatic zoomed crops of every curved arrow and every labeled atom with charges or lone pairs.
   - Claude reviews them against `docs/style-spec.md` and adjusts `overrides` as needed.
   - Cap at ~5 visual iterations per request; then deliver with a note of remaining issues.
6. **Reference comparison** (development only). `scripts/compare` renders our output side by side with a ChemDraw reference PNG at the same scale, plus a difference overlay.

Limitation: validation proves internal consistency, not mechanistic correctness. Research-level mechanisms need user review.

---

## 7. Environment

- Python managed with `uv`; dependencies pinned in `uv.lock`.
- Core dependencies: `rdkit`, `fonttools`, `pyyaml`, `pydantic`, `resvg` (preferred, via CLI or Python binding) or `cairosvg` for rasterization, `pillow`, `pytest`.
- **[VERIFY]** that the rasterizer honors the chosen font and renders `<text>` faithfully. Pick one rasterizer and use it everywhere.
- Use sessions call scripts only via `uv run --project <repo> ...` (`<repo>`: the skill symlink's target).

---

## 8. Reference renders needed from the user

Export from ChemDraw (ACS Document 1996 unless noted) as both **SVG and PDF** into `reference_renders/chemdraw/`:

(The three-preset exports below are the original M1–M4 set. Since the style probe (style-spec.md §16), new
references are drawn at ×1.0 only, and every other style, the ×0.8 and ×0.6 presets included, is measured
from a re-save of the probe.)

1. `m1_set`: benzene, aspirin, (R)-alanine with a wedge and a hash, nitronium, acetic acid (C=O and OH labels), a terminal alkyne. Export in all three presets.
2. `scheme_basic`: two structures, a reaction arrow with conditions above and below, a plus sign, bold compound numbers.
3. `mech_basic_x1.0` / `_x0.8` / `_x0.6`: hydroxide + bromomethane SN2 with curved arrows and lone pairs on O; a fishhook pair. Export in all three presets.
4. `resonance_x1.0` / `_x0.8` / `_x0.6`: the nitration σ-complex contributors in brackets with ↔ arrows. Export in all three presets.
5. `scheme_wrap_x1.0` / `_x0.8` / `_x0.6`: a two-row scheme drawn as it would go in a paper (where the arrow breaks, row gap, row alignment). Not yet supplied: optionally `nitration_x1.0`, the full mechanism (HNO₃ + H₂SO₄ → NO₂⁺ + H₂O + HSO₄⁻, attack, bracketed σ-complex, deprotonation by HSO₄⁻) as the M4 style target.
6. Optionally, a figure from a recent manuscript as an overall style target.

Also note the ChemDraw version. These are measured (bond spacing, wedge widths, arrowhead size, label offsets) and used for side-by-side comparison; they are not parsed as chemistry.

---

## 9. Session roles and memory

**Use sessions** (a project folder with the skill linked in `.claude/skills/`):

- Follow `SKILL.md`: write spec → validate → render → inspect PNG and crops → adjust `overrides` → deliver `.svg`, `.yaml`, `.png`, `.cdxml`.
- **Never edit** `src/`, `scripts/`, `presets/`, or `references/`.
- Append problems and workarounds to `issues/inbox.md` with date, spec excerpt, symptom, and workaround.

**Development sessions** (opened in this repo, governed by `CLAUDE.md`):

- Triage `issues/inbox.md`: each item becomes a fix + regression test, a `lessons.md` entry, or is discarded.
- Run tests and the regression gallery before every commit. Gallery changes require user approval.
- Keep `SKILL.md` short; push detail into `references/`.

---

## 10. Milestones

Each milestone ends with renders the user approves, which are added to `tests/gallery/`.

| # | Scope | Acceptance |
|---|---|---|
| **M0** | Scaffold, `uv` env, presets, `SKILL.md`/`CLAUDE.md` stubs, font metrics, rasterizer choice. Measure the reference renders and record values in `docs/style-spec.md`. RDKit-vs-custom renderer spike (§4.1). | Measured-conventions table with values in pt and the reference file each came from. Spike result documented with side-by-side images. |
| **M1** | Single structures, all three presets. | M1 set renders with measured bond lengths, line widths, double-bond spacing, and label clearance matching references within 0.1 pt. Side-by-side comparisons approved. Opens cleanly in Affinity with editable text and named groups. |
| **M2** | Linear schemes: arrows, conditions, plus signs, bold numbers, aligned orientation. | 3-step sequence in all presets, approved. |
| **M3** | Mechanisms: lone pairs, radicals, two-electron and fishhook arrows; electron bookkeeping; geometric checks; zoomed-crop inspection. | SN2, E2, carbonyl addition, and radical bromination pass validation and visual review. Deliberately broken specs are caught. |
| **M4** | Resonance brackets, ↔ arrows, multi-row wrapping. | Full nitration mechanism approved. |
| **M5** | Natural-language workflow polish; benchmark prompts in `examples/`. | From a one-sentence request, Claude produces an approved nitration mechanism without the user editing the spec. |
| Later | Catalytic cycles (done, M6, examples `m6/`); CDXML backend from the same layout (done); polymers (done, M7, examples `m7/`); foldamer templates (not started, after 1.0; `docs/backlog.md` lists the rest). | — |

Status: M0–M7 are done, released as 1.0.0 (2026-12-04; `CHANGELOG.md`). M5 was accepted on 2026-10-25: a use session turned the one-sentence
nitration prompt (`examples/benchmarks/prompts.yaml`) into `examples/benchmarks/nitration_accepted.yaml`,
approved without edits; fresh-agent trials of all six benchmark prompts are summarized in
`docs/lessons.md`.

Catalytic cycles (`cycle:`, `docs/style-spec.md` §15, 2026-10-29): arc arrows measured on
the user's arcs_x\* reference (§15.1); the circle layout, labels and tails are our own placement
(§15.2), with the rules settled on a geometry spike (since retired). CDXML export of cycles
(§15.3, `cdxml_gate.py --phase 6`): ChemDraw arc arrows, gate passed 2026-10-30. Gallery cases:
the Suzuki and proline/enamine cycles, approved 2026-10-30.

CDXML export (the "Later" backend, written by every `render.py` run, `docs/style-spec.md` §13): phase 1,
M1 species, and phase 2, M2 schemes (arrows, conditions, plus signs, numbers, `<scheme><step>`,
§13.1), both passed their ChemDraw gates on 2026-10-28. Phase 3, M3 mechanisms (curved arrows as
`<curve>`, lone-pair and radical dots as symbols, §13.2), passed its gate the same day. Phase
4a, abbreviations (ChemDraw's nickname nodes), resonance ↔ arrows and brackets, and the wrapped
and multi-row specs that use them (§13.3), is implemented and passed its ChemDraw gate (2026-10-28). Phase 4c, general abbreviations (generated
fragments, ring NTs, text labels; §13.3), passed its gate on 2026-11-03. Phase
4b, Lewis structures (dots or bond lines) and the remaining charge forms (circled signs, 2+ / 2−,
`charge_labels`, oxidation states, two unpaired electrons; §13.4, from the user's
charges_lewis_x\* reference), is implemented and passed its ChemDraw gate (2026-10-29; no 4b edit check, closed by the user). Known chemistry-only limits: a lone "+" text beside an atom becomes a charge (`InterpretChemically="no"` doesn't stop it), and ChemDraw drops the charge of an atom whose charge is text (2+, +3); the drawing is unchanged, since the CDXML is for appearance (style-spec.md §13.4).


Chairs and crossings (2026-10-29, `docs/style-spec.md` §14, from the user's chair_x\*
reference): `chair: true` draws a single six-membered sp³ ring on ChemDraw's two chair templates,
axial/equatorial from the SMILES stereo and the flip from A-values (`chair.py`); bonds that cross
are drawn ChemDraw-style in every species, the front bond whole and the rear one cut with
oblique ends margin_width beyond it (`draw_mol.Drawer.crossings`). Both match ChemDraw within
0.1 pt on the reference's templates. The CDXML export writes bond Z rear-first; its ChemDraw gate
(`cdxml_gate.py --phase 5`) passed (re-saves of 2026-10-29; closed by the user 2026-11-05;
details in style-spec.md §14.2). Not yet: fused chairs (decalins, steroids), boats.

Polymers (2026-11-25, `docs/style-spec.md` §17, from the user's polymer_x1.0 reference):
`polymer:` species draw repeat units in square brackets with a subscript (homopolymers with bare
ends or end groups, random copolymers with a slashed bond and a ratio, block copolymers), with
the crossing bonds stretched where a bracket would crowd the unit (`polymer.py`); `chain_ends`
draws wavy ends, `bond_lengths` stretches any acyclic bond, and `coefficients` sets n before a
reactant. The CDXML writes ChemDraw's bracketed groups (`<bracketedgroup>`, crossing bonds,
parameterized labels); its gate (`cdxml_gate.py --phase 7`) passed on ChemDraw's re-saves of 2026-11-25 (§17.1). ×0.8 / ×0.6 values
are acs1996's x k (no references); new styles derive them too (no probe specimen).

Toward 1.0 (`docs/release-1.0.md`, 2026-12-01 to 2026-12-03): the stability contract (`schema:` key,
deprecations, compatibility rule, public Python API, CHANGELOG), every cell of
`references/feature-matrix.md` covered or refused, conditions wrapped to the row width, and the five
Phase C features: the formula check, ⇒ and no-reaction arrows, interhalogens in Lewis structures,
colour highlighting and transition states (style-spec.md §3.8, §18, §19), each with its CDXML gate
passed. Since then: salts (`salt:`), bracketed ions (`bracket:`, §20), `flip_about` / `wedge_on` /
`show_h` and the presentation preset's probe re-saves. Phase D (2026-12-03 to 2026-12-04): the
release candidate 1.0.0rc1, M5 round r4 and the install-path trials (chat, plugin, clone), their
triage (`docs/lessons.md`), and the full checks with every CDXML gate phase re-diffed.
---

## 11. Sources

- ChemDraw ACS Document 1996 preset values: https://support.revvitysignals.com/hc/en-us/articles/4408234173332
- ACS-style drawing parameters (journal guidelines): https://chemistry.org.tw/downFile/files/news_14_1206068950.pdf
- RDKit drawing (ACS1996 mode): https://rdkit.org/docs/source/rdkit.Chem.Draw.html
- Claude Code skills: https://code.claude.com/docs/en/skills.md
