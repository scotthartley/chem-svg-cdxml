# 1.1 release plan

Started 2026-12-09, from 1.0.3; scope set 2026-12-11 (user). Candidates not taken are in
docs/backlog.md.
1.1 keeps the 1.0 promises (docs/release-1.0.md, "What 1.0 promises"): new keys only, nothing
renamed or removed, and a new feature fills its feature-matrix row with no `?` cells.

Each feature follows the 1.0 path: reference → `measure_refs.py` method → style-spec section →
preset keys → schema section → feature-matrix row → gallery case (approved) → CDXML gate passed
(ChemDraw re-save) → SKILL.md Features row → CHANGELOG line.

References are drawn at ACS ×1.0 only. The skill is style-agnostic: every other preset (acs1996_x0.8,
acs1996_x0.6, presentation_x1.0 and users' own) gets a feature's values from the style probe
(style-spec.md §16), as 1.0's late features did (release-1.0.md, "Other styles"). A feature with
values ChemDraw sets per style adds a specimen to `presets/probe/style_probe.yaml` once our CDXML
writer emits it; the user re-saves the probe in each style, which measures those presets and doubles
as a CDXML check. A feature that only scales with the bond length or line width needs a derivation
rule in `derive.py` instead (§16 "Sources").

## Features (user, 2026-12-09; F5–F8 added 2026-12-11, F9–F10 2026-12-15)

| # | Feature | Reference needed | Notes |
|---|---|---|---|
| F1 | **Hapticity (η², η³, η⁵, η⁶ complexes), with aromatic circles** (circles were C8) | η²-alkene, η³-allyl, η⁵-Cp (ferrocene, CpM half-sandwich), η⁶-arene (Cr(CO)₃) drawn in ChemDraw: its multicenter attachment node and the bond to it. Aromatic circles in benzene, Cp and a fused ring (naphthalene): the circle's inset and stroke, and how the CDXML holds it | Inbox 2026-12-07 (Tsuji–Trost: no η³-allyl or η²-alkene Pd). Spec sketch: `haptic: [{metal: 7, atoms: [1, 2, 3]}]`. Needs a layout rule for the metal relative to the π face, and bookkeeping (valence of the bound carbons). Use case below ("F1 notes"). Circles come in with F1 because η⁵-Cp and η⁶-arene are usually drawn with them (ferrocene); a spec key for any aromatic ring (sketch: `aromatic_circles: true`), not only haptic ones. Lifts a standing refusal (SKILL.md) |
| F2 | **Interacting catalytic cycles** (Sonogashira Pd + Cu, dual photoredox: photocatalyst + Ni or organocatalyst) | Probably none (arcs measured, §15.1); positions hand-placed | Two circles side by side or stacked, linked by a shared species or an exchange arrow (transmetalation, SET). `tests/specs/sonogashira_cycle` is the single-cycle version |
| F3 | **Bridged bicyclic templates** | ChemDraw drawings of norbornane, bicyclo[2.2.2]octane, [3.2.1], [3.3.1], tropane, camphor, quinuclidine, in perspective | release-1.0.md "After 1.0": CoordGen scrambles most cages; validate now points to a molfile. Templates as for chairs (`templates/`, front bonds), matched by substructure |
| F4 | **Polymers with several polymeric segments** (crosslinked chains, graft and nested brackets, a polymer repeat unit inside a larger one) | polymer_x1.0 covers one bracket; nested and crosslinked brackets need a new reference | Bracket bookkeeping for brackets inside brackets and for a bond shared by two chains |
| F5 | **Atropisomers** (biaryl axial chirality: BINOL, BINAP, ortho-substituted biaryls) | ChemDraw drawings of (R)- and (S)-BINOL, BINAP, 2,2′-dimethylbiphenyl with its wedge: the angle between the rings, which bond next to the axis takes the wedge or hash, how the 2,2′ groups are kept apart | User 2026-12-11. Wedge and hash geometry is measured (stereo_x*, hash_end_x*); new are the input and the layout. SMILES has no axial chirality, and RDKit 2026.09 found none in a 3D embed of BINOL with default settings, so the spec needs a key (sketch: `axial: [{axis: "1-2", wedge: "2-3", config: Ra}]`) or a molfile with the wedge drawn. The stereo must survive `flip_h` / `flip_about` / alignment. Ra/Sa or P/M labels belong with C10 (backlog) |
| F6 | **Coordination geometry** (was C1) | Probably ChemDraw drawings of T-shaped, square-planar, tetrahedral, trigonal-bipyramidal and octahedral complexes (wedges for the out-of-plane ligands) | Inbox 2026-12-07: three-coordinate Pd is drawn trigonal (120°), where the session wanted a T (90°, by hand-written molfile). The donor-label valence error and the stub bonds on three-coordinate Pd were fixed 2026-12-09. Geometry templates go with F1 and F2 |
| F7 | **Probe version in generated presets** (was C5) | None | The open half of release-1.0.md "After 1.0", users' own styles: record the probe's version in each preset `new_preset.py` writes, and warn when a preset predates a specimen, naming the keys carried over from acs1996 rather than measured (including a specimen whose key already exists: a change of rule, not a new key). README: how to re-save the probe |
| F8 | **Fused and spiro chairs, and boats** (was C6) | A chair_x* follow-up: trans- and cis-decalin, a steroid A/B ring pair, a spiro chair, a boat cyclohexane | Lifts a standing refusal. Templates and front bonds as for chair_x* (style-spec.md §14.1) |
| F9 | **Off-cycle branches** (precatalyst activation, resting states, deactivation) | None: straight arrows, heads and conditions are measured (§3, §13.1); positions hand-placed like tails (§15.2) | User 2026-12-15: straight and radial (on the line from the circle's center through the species), a chain of steps; `cycle.branches: [{steps, angle}]` |
| F10 | **Propagation loop** (RAFT: the self-loop on Pn• marked + M, kp) | None (user 2026-12-15): §15.1's arc arrow at any sweep; radius, gap and text offsets hand-placed | A species key `loop: {text, side, direction}`; gate item: ChemDraw keeping an `<arrow>` AngularSize above 270 (fallback 270) |

### F1 status

**Done 2026-12-14** (commit 4ae14b5): references haptic_x1.0 and aromatic_x1.0 (`measure_refs.py --haptic`),
style-spec.md §21, preset keys `haptic.*` (dimensionless: the same in every preset, copied by `derive.py`, no
probe specimen), schema section, feature-matrix rows, gallery cases m1_haptic, m1_aromatic and
m6_tsuji_trost_cycle (the use case below; approved 2026-12-14, re-approved with Fe and Pd centred after gate round 2), CDXML gate phase 14 (two rounds of re-saves,
2026-12-12 and 2026-12-14), SKILL.md row, CHANGELOG. User decisions on the way: the ellipse cuts the η line
of a ring above its metal; the η² gap is the canonical one for η³ too; square ends on the η³ arc; labeled
piano-stool legs at 300°, not 315°; legs 1.25 bond lengths on haptic metals only (a general option is backlog
C14); a bond into the gap of a metal symbol stops outside it.
F1 covers backlog C8 (aromatic circles): reference aromatic_x1.0, style-spec.md §21, gallery m1_aromatic,
gate phase 14; C8 dropped from backlog.md (stage 1, 2026-12-17).

### F6 status

Started 2026-12-14: `measure_refs.py --coord` (`scripts/chemdraw_refs/coord.py`), style-spec.md §22 (the
measured slots and lengths; our rules as decided). User decisions 2026-12-14: an explicit key with the ligands
in slot order (`coordination: [{metal, shape, ligands}]`; no key keeps 1.0's layout); ligand bonds 1.0 for
flat shapes, 1.25 for wedged ones; all chelates, rigid (bpy) and flexible (dppe); linear added, square
pyramidal and seesaw refused (backlog). Done 2026-12-14: preset keys `coordination.flat_length` / `stereo_length`, the spec key, `coordination.py` (slots, chelates, the square-planar chelate rule: the user chose the reference's look), `examples/m1/m1_coordination_x1.0.yaml` (coord_geom_x1.0's complexes), `tests/test_coordination.py`. Gallery case m1_coordination_x1.0 approved 2026-12-14, with a fix from the review: a hash narrow at a label starts at the clip (style-spec.md §1.2; m1_haptic_x1.0's legs too). Contexts: plain step, curved-arrow step and cycle (tests/specs/coordination_*), refused as a resonance contributor. Schema section, feature-matrix row, SKILL.md row, CHANGELOG done. Gate phase 15 (re-saves 2026-12-14): the drawing passed (style-spec.md §22.1); a left-hand CO stored as "OC" showed "CO" in ChemDraw, fixed (stored as "CO", also phase 14's Cr(CO)3). Round-2 re-saves (phases 14 and 15) confirm it. **F6 done 2026-12-14.**

### F2 status

Started 2026-12-14. User decisions 2026-12-14: `cycles:` (a list of named cycles, each with
`cycle:`'s keys) and `links:`, of two kinds. A **mesh** makes one step of each of two cycles one
event (transmetalation, SET): the circles sit so those two arcs face each other across a gap, like
gears, so the two cycles turn opposite ways. A **connector** is one arrow from a step of one cycle
to a step of another, carrying text or a species (R• from the photocycle to the organocatalyst's
enamine). Two or more cycles: the meshes form a tree. The first cycle turns so that its meshed arc
faces the `arrange` side (`row`, the default: to the right; `column`: below). Each later cycle turns
so that its meshed arc faces back at its partner, on the ray through the partner's arc. A meshed
cycle's `start_at` is refused. Gallery cases: Sonogashira Pd + Cu (from
`tests/specs/sonogashira_cycle`) and photoredox + organocatalyst (MacMillan 2008 α-alkylation). Second round
(user, 2026-12-14, on the photoredox render): meshed cycles may turn either way (opposite: gears,
Sonogashira; the same: antiparallel arcs, photoredox, where the radical's two steps then sit side
by side); a connector is a cubic Bézier (leaving the source arc outward, arriving at the target arc
from outside), the reaction head on its chord, written as a CDXML `<curve>` with the head's sizes
(a gate item), since one circular arc through both joins cut through circles. Third round (user,
2026-12-14, on both renders): meshed arcs **touch** (`cycle.mesh_gap` 0, so each cycle's species
reads as a reagent of the other; no mesh label, the steps' own labels say SET or transmetalation);
when the species beside the touching arcs crowd, the arrows grow rather than the circles moving
apart. A radical made in one cycle and used in the other is drawn twice, as a leaving tail and an
entering tail (MacMillan's drawing; two names, one SMILES), not on a connector. A charge on a whole
text label goes after it: richtext `^` superscripts (`Ru(bpy)3^2+`; CDXML face 64, a gate item).
Fourth round (user, 2026-12-14): connectors **removed** (no example needs one now that the radical
is drawn twice; a link is a mesh only, `{mesh: [a, b]}`, the list form left open for a later link
kind); a tail with a species and text draws both on one arrow (the malonyl radical + Br⁻).
Sonogashira approved as drawn.

Fifth round (user, 2026-12-14): gaps measured to the drawn structure, not its box (style-spec.md
§15.2): arc ends `clear` from each position's convex ink hull and tail items `tail_text_gap` from
their tail, at the radius the boxes give (ink-sized radii shrank cycles until tails crowded; an
enclosing hull, not an ellipse, as the user suggested); a cycle whose tails can't fit lengthens its
arrows. Both examples and the 8 changed single-cycle gallery renders approved.

Documented and held (2026-12-14): both examples are gallery cases (PNG and CDXML snapshot, the renders
approved above); style-spec.md §15.4; schema/cycles.md "Interacting cycles"; the feature matrix (the
Cycle column covers `cycles:`; its exclusions); a SKILL.md row; `tests/test_cycles.py`,
`tests/broken/cycles_*.yaml` (every refusal) and the `^` tests in `tests/test_richtext.py`. CDXML gate
phase 16 passed (re-saves 2026-12-14; style-spec.md §15.4): arcs and `^` runs kept. Two left-hand labels
showed in ChemDraw unlike our drawing (PPh3 → Ph3P, our H13C6 → C6H13); user decision: the examples follow
ChemDraw by `reversed:` (Open 39 for the alkyl rule). Open 39 resolved 2026-12-14 (alkyl_left_x1.0): CnH2n+1
stays in order right-justified, so the photoredox example needs no `reversed:`. **F2 done 2026-12-14.**

### F8 status

Started 2026-12-14: `measure_refs.py --chair-2` (`chair_2_summary` in `scripts/chemdraw_refs/chair.py`),
style-spec.md §14.3. User decisions 2026-12-14: the decalins stand for the steroid A/B rings (no
steroid reference); spiro rings of 5 and 6 atoms (the 6-ring a second chair on the spiro atom's axial and
equatorial bonds, derived); `chair: true` draws every fused or spiro chair ring (cis / trans from the
SMILES stereo at the fusion), a `rings:` list picks some. The boat: ChemDraw's is drawn by eye; of the
candidates rendered in `build/scratch/f8/`, the user chose the chair template turned so its middle bonds
are horizontal, with the bow the stern's mirror image (§14.3).

2026-12-15: the boat's substituent bonds are the turned chair's (user: no 90° angles). Code in
`src/chem_svg_cdxml/chair.py` (second chairs fitted to the shared atoms, spiro pentagon, boat frame),
`chair: {rings, boat}`; gallery cases chair_2_x1.0 and m1_chair_2_x1.0 approved 2026-12-15; schema,
feature matrix, SKILL.md and CHANGELOG done. Gate phase 17 passed (re-saves 2026-12-15; style-spec.md
§14.3): every node paired, the crossings' front bonds (decalins, boats) the same as ours; the boat's back base
atom gets ChemDraw's "very close to another atom or bond" warning, as ChemDraw's own boat does. **F8 done
2026-12-15.**

### F3 status

Started 2026-12-15: the user redrew bicyclic_x1.0 in the chairs' perspective (one [3.2.1], quinuclidine's N not
knocking out its rear bond in ChemDraw: hidden in our SVG) with flat views of norbornane, [2.2.2] and quinuclidine.
`measure_refs.py --bicyclic` (`scripts/chemdraw_refs/bicyclic.py`), style-spec.md §23, preset keys `bicyclic.*`
(templates per bond length, `geminal_deg`), `templates/bicyclic/`. User decision 2026-12-15: automatic on any SMILES
species with a templated cage, `bicyclic: false` opts out, `bicyclic: flat` for the flat views. Code in
`src/chem_svg_cdxml/bicyclic.py` (cage detection, placement by an RDKit 3D fit so the drawing shows the SMILES
stereo, substituents), `draw_mol.label_cut` (a bond behind a label stops short of it), a product keeping its
reactant's placement; schema, feature matrix, SKILL.md, README and CHANGELOG done; context specs
`tests/specs/bicyclic_{step,mech,resonance,cycle}_x1.0.yaml`. Gallery cases bicyclic_x1.0 and m1_bicyclic_x1.0
approved 2026-12-15 (again with the sharp corners, with chair_2_x1.0 and m1_chair_2_x1.0). Gate phase 18 passed 2026-12-15 (style-spec.md §23.1), after the re-saves showed ChemDraw
drawing the whole miter at sharp corners (`stroke-miterlimit` 10, §1). **F3 done 2026-12-15.**

### F5 status

Started 2026-12-15: `measure_refs.py --atrop` (`scripts/chemdraw_refs/atrop.py`), style-spec.md §24. The reference
marks both halves of every biaryl as a ring in perspective (§21's bold edge and wedges), the halves' marks on opposite
sides of the axis; every bold edge is a double bond (its second line measured). RDKit 2026.09 reads the reference's
wedges as atropisomers and labels them P / M as ChemDraw does. User decisions 2026-12-15: `axial: [{axis: "a-b",
config}]`, config Ra / Sa / P / M (Ra = M); the halves syn with the axis vertical by default, `ortho: anti` for
the biphenyl look; both halves marked.

Code 2026-12-15: `src/chem_svg_cdxml/atrop.py` (mark at parse time with the whole molecule kept for CIP; layout;
marks on the final coordinates from RDKit's label of a one-wedge molblock, so flips, turns and alignment keep the
configuration), §21's mitered strips for marked rings (`Molecule.persp_rings`, `haptic_draw.ring_polygons`), the
bold double's second line (`draw_mol`). Beyond the reference: an axis in a 7-ring (BINOL phosphoric acid: RDKit
perceives none there, so its label is read with the ring cut), several axes (a shared ring marked once, a half
mirrored when needed), Kekulé forms chosen so the bold edges are double (only bonds the SMILES wrote aromatic).
m1_atrop_x1.0's first four species land on atrop_x1.0's atoms and marks (0.01 bond length); RDKit reads our CDXML
back as the spec's configuration under turns and flips (`tests/test_atrop.py`). Context specs
`tests/specs/atrop_{step,mech,resonance,cycle}_x1.0.yaml`, `tests/broken/axial_*.yaml`; schema, feature matrix,
README, SKILL.md and CHANGELOG done. Gallery case m1_atrop_x1.0 approved by the user 2026-12-15.

Gate phase 19 passed (re-saves 2026-12-15): ChemDraw reads AS M on every Ra axis and P on every Sa (both BINOLs,
BINAP, the phosphoric acid, both BINOL-type species of the step), and keeps every Bold and WedgeBegin bond. No AS on
the 2,2′-dimethylbiphenyl (none on ChemDraw's own in atrop_x1.0 either) or on the terphenyl's two axes. ChemDraw reads
the caption Tf2O as a formula fragment (seen before). **F5 done 2026-12-15.**

### F4 status

Started 2026-12-15. Spec (user, 2026-12-15): a unit's `repeats: [{atoms, label, shape}]` by map numbers (nested on
the backbone, a graft off it with a further `*` as its free end), `crosslink: {polymer, bond}` for a second chain;
inner brackets round by default (`shape: square` overrides); the CDXML nests an inner `<bracketedgroup>` after its
parent's attachments, the DTD's order rather than ChemDraw's. Measured (`measure_refs.py --polymer-2`, style-spec.md
§17.2): ChemDraw's Round bracket is an arc of radius = its chord (new key `polymer.round_radius_per_chord`, copied),
the nested parentheses reach ~6 pt past their ink (`polymer.round_reach`, a placement default). Done: assembly,
layout (graft zigzag, chains apart), brackets and subscripts, CDXML (gate phase 20 files written), example
`examples/m7/m7_polymers_2_x1.0.yaml`, context specs (tests/specs/polymer_2_step, polymer_2_cycle), `tests/test_polymer_2.py`,
schema section, feature-matrix row, SKILL.md row, CHANGELOG. Gallery case m7_polymers_2_x1.0 approved (after the
user's review: the crosslinked chains' brackets aligned and the lower slash mirrored, as the reference's; the graft
pair's bracket ending at its free end). Gate phase 20 passed 2026-12-15 (round 2; round 1 found the graft's free end
missing from its unit's group). With it, the user asked for a carbon between two in-line double bonds (the
isocyanates of polymer_2_step) to be labeled C. **F4 done 2026-12-15.** Follow-up 2026-12-18 (inbox: a crosslinked
block copolymer was refused): `crosslink` takes block chains, lined up in columns (§17.2), example
`examples/m7/m7_crosslink_block_x1.0.yaml`; gate phase 20 round 3 passed 2026-12-18 after ChemDraw's re-save split
the four-bracket groups outside the link's column (the writer now does the same; docs/lessons.md).

### F7 status

Done 2026-12-15. The probe's versions live in `derive.PROBE_VERSIONS` (the package: `presets/probe/` isn't shipped):
version 1 (2026-11-06, unreleased) and version 2 (2026-12-02, shipped in 1.0.0; its ⇒, no-reaction and transition-state
specimens check rules and measure no key). No 1.1 feature added a specimen (their keys are copied, scaled or placement
defaults), so the probe stays at version 2 and the probe re-saves planned above are not needed for 1.1. `build` writes
`probe_version`; `stale_warning` names the `derived` keys a later version measures (a generated preset without the key
counts as version 2; a newer version than the package knows asks for an update); `build` names the version when it
refuses a probe with a specimen missing. presentation_x1.0 records version 2, and its `derived` list now holds the 1.1
keys it carries over (bicyclic, coordination, haptic, ts.dash_length; added by hand with each feature, no value changed:
a rebuild from its probe (with `--wrap-width 900`) would move a few probe values by up to 0.005 pt, so it was not
rebuilt). README "Adding a style" (re-saving the probe), references/extending.md, style-spec.md §16 "Probe versions",
CHANGELOG; `tests/test_probe_version.py`. **F7 done 2026-12-15.**

### F9 and F10 status

Started 2026-12-15 (plan: user decisions 2026-12-15, above). Code: `cycle._place_branch` (BranchLayout on
CycleLayout; tails keep their places; a crowded branch turns ±15°, ±30°, then lengthens its arrows, else a
`validate.py` problem), `cdxml_writer` (slanted `<arrow>`s, a `<step>` each in the cycle's `<scheme>`), the spec's
`CycleBranch` / `BranchStep` and their refusals; `loop.py` (`Placed.loop`, drawn in the species' group so every
layout sees its ink; over the radical when there is one), preset keys `loop.radius` / `sweep` / `gap` /
`text_gap` (x1.0 placement defaults, the others by `derive.py`'s placement rule, `loop.sweep` unscaled).
style-spec.md §15.5, §15.6; schema rows; feature-matrix rows; README Limits; SKILL.md rows; CHANGELOG.
Examples `examples/m6/m6_heck_precat_cycle_x1.0.yaml`, `examples/m7/m7_raft_main_x1.0.yaml`; context specs
`tests/specs/cycles_branch_x1.0.yaml`, `loop_cycle_x1.0.yaml`, `loop_species_x1.0.yaml`; `tests/test_cycle_branches.py`,
`tests/test_loop.py`, `tests/broken/cycle_branch_*.yaml`, `cycles_branch_mesh.yaml`, `loop_*.yaml`. golden.py
--compare against the baseline before the work: no existing output changed.

Gallery: m6_heck_precat_cycle_x1.0 and m7_raft_main_x1.0 approved by the user (2026-12-15), the RAFT
example on one row with the monomer drawn (`loop.smiles`) and each radical centered on the row without its
loop (`row.anchor_y`). Gate phase 21 passed (re-saves 2026-12-15, `cdxml_gate.py --phase 21 --diff`): the loop's `<arrow>` keeps
AngularSize ±300 (no 270° fallback needed); branch arrows kept to 0.08 pt, their BoundingBox now the drawn
ink box (within 0.33 pt of ChemDraw's); ChemDraw re-derives a large cycle's steps (as phases 6, 16) and adds
a step per loop (monomer → species). Details in style-spec.md §15.5, §15.6.

### F1 notes: the use case (inbox 2026-12-07, moved here 2026-12-09)

A Tsuji–Trost cycle (`output/tsuji_trost_cycle/spec.yaml` in struct_svg_gen) needed:

- the η³-allyl Pd(II) cation, the cycle's key intermediate;
- the η²-alkene Pd(0) complexes before oxidative addition and after the nucleophile attacks.

Neither can be drawn in 1.0: there is no haptic bond and no drawing of a delocalized allyl. Dashed
partial bonds, which could stand in for the allyl, are refused in a `cycle:` (C3). The session drew
the σ-allyl (η¹) form, wrote "(η³-allyl)" in the step label and left the η² complexes out. Its
spec for the cation:

    cation: {smiles: "[*:1]/C=C/C[Pd+](<-PPh3...)<-PPh3...", abbreviate: [PPh3], align: false, orientation: {rotate: 30}}

Done when the Tsuji–Trost cycle can be drawn with its η³ and η² species (a gallery case, approved).
C3 (transition states in a cycle) is deferred, so the η³-allyl needs a drawing that isn't a
transition state. The stub P–Pd bond the same
cation showed at `rotate: 0` was a layout bug, fixed 2026-12-09 (docs/lessons.md).

## Done on dev-1.1 (not features)

- **Refactor in six stages** (2026-12-09 on): shared geometry vocabulary, module boundaries,
  species.py, charges / dots / decorations, records follow their groups, RowPlacer. Checked
  byte for byte with `scripts/golden.py`.
- **Curved-arrow planner:** one curve model, one cost and one clearance rule for every arrow
  (planner and validator), hooks included; π-bond and fishhook starts; `arrow_report.py` and
  `arrow_fit.py`; property tests.
- **Pre-release consolidation** (2026-12-16, docs/refactor-1.1.md, eight stages): shared helpers
  and one pinned RDKit depiction; one `CyclesLayout` for single and interacting cycles; `Figure` as
  the only dispatcher (render.py and validate.py ask it); `Prepared` flags named for what they mean;
  the species-feature table (`features.py`: parsing, resonance refusals, layout, finishes);
  `chem.LayoutOptions`; one species path for M1 and schemes; polymer.py split into assembly,
  layout and marks. Golden (`pre-cleanup`) identical after every stage.
- **Consolidation pass 2** (2026-12-18, after stages 2–10; lessons.md 2026-12-18): `richtext.Block`
  for stacked text, one tag placer (`row.place_tags`), `graph.py` walks in place of nine copies,
  `lewis.py` and `align.py` out of chem.py. Golden (`pre-1.1-pass2`) identical after every stage.
  Then (user, 2026-12-18) lewis's and chair's atom names merged into `chem.atom_name`: four broken specs'
  error text changed, nothing else.

- **C14, long bonds** (backlog, 2026-12-16): crowded bonds between labels stretched in 25% steps
  (`stretch.py`, style-spec.md §25, `references/schema/long-bonds.md`); `haptic.leg_length` and
  `coordination.flat_length` / `stereo_length` removed in its favour.

## Before release: stages (user, 2026-12-17)

Backlog items pulled into 1.1 and the inbox items from the phase 22 gate, one stage at a time. Each
stage is its own commit (or a few), with a CHANGELOG line where the change is user-visible. Before each
commit: `uv run pytest`, `scripts/check_rasterizer.py`, the gallery; `golden.py --compare` where a stage
says so (baseline `pre-triage`, written on the commit before stage 1).

### Part 1: bookkeeping and inbox triage

- **Stage 1. C8 bookkeeping** (docs only; done 2026-12-17). Drop C8 from backlog.md; F1 status notes that it covers C8
  (aromatic_x1.0, style-spec.md §21, gallery m1_aromatic, gate phase 14).
- **Stage 2. Dative metal charges in electron bookkeeping** (inbox 2026-12-16; done 2026-12-17: RDKit
  gives a ligated Cu(II) no radical, so the d⁹ count lost its odd electron to the lone-pair rounding;
  `build_model` counts a d-block atom's electrons exactly and `canonical` drops d-block radicals). A Cu(NH₃)ₙ²⁺ complex
  comes out one charge apart on the two sides of a step, with or without an arrow on the metal.
  `electrons.canonical` turns each dative bond into +donor / −acceptor; find where the model the arrows
  act on reads dative bonds differently and use one rule for both. Regression tests: the Cl⁻ +
  Cu(NH₃)₃²⁺ step, Cu(NH₃)₄²⁺ as a spectator of an SN2 step, the Cu resonance pair; the covalent Pd
  spectator still passes. No render changes.
- **Stage 3. DoublePosition for offset double bonds** (inbox 2026-12-16, Zeise's salt; CDXML only; done
  2026-12-17, confirmed by re-save). ChemDraw centres a double bond with no substituents, so its second line meets
  the η² line. Every double bond whose drawn placement differs from ChemDraw's own (the user, 2026-12-17: not only
  η² ones) gets `DoublePosition` (`Drawer.double_position`: §1.1's rule without our overrides; today only the η²
  side differs). Golden: only m1_long_bonds_x1.0's CDXML changes (Zeise's C=C). Re-save 2 (`phase22_2/`): ChemDraw's
  Left / Right are y-up (our "Left" drew the line below, onto the η line), so Zeise's is "Right"; re-save 3 confirmed
  it (the line above at 9.52, as ours; the η line whole; CrossingBonds stays, as for η²-propene in phase 14).
- **Stage 4. The clip at P's open lower corner: dropped** (2026-12-17). The inbox item asked to copy
  ChemDraw's longer Pd–Cl at 240°, drawn up under the P's bowl. The user had already decided against it
  (2026-12-12, style-spec.md §21: ChemDraw draws into the gap, we don't), and ours keeps the two Pd–Cl equal.
  Discarded; lessons.md 2026-12-17.
- **Stage 5. Lone small species at odd tilts** (inbox 2026-12-16: sulfate, Cp⁻, tropylium in
  m1_bracket_charge_x1.0; done 2026-12-17). The user's rules (unmeasured): a ring vertex up, S–O on the
  axes. A molecule that is one non-metal centre and four terminal heteroatoms is laid out as a cross
  (`chem._lone_cross`; a C or a drawn H on it is left alone, as tBuO⁻ and CHCl₃ in m4_cyclopropanation
  showed); a molecule that is one odd-membered ring stands vertex up, a charged or radical atom on top
  (`chem._lone_odd_ring`; cyclopropylidene's pair on top). Golden (`pre-stage5`): m1_bracket_charge
  (and its phase 12 gate file), m1_carbenes' cyclopropylidene, ref_imidazole_cycle (sub-pixel: CoordGen's
  near-vertex-up imidazoles made exact). Gallery: m1_bracket_charge_x1.0 and m1_carbenes_x1.0, approved by the user 2026-12-17.

`issues/inbox.md` is cleared item by item as stages 2–5 land (fix, lesson, or discarded with the reason).

### Part 2: small features (each with a schema section, a feature-matrix row with every cell tried, a gallery case approved, a SKILL.md row and a CHANGELOG line)

- **Stage 6. C4, multi-line cycle step labels** (done 2026-12-17). `label` takes a list, as `above` / `below` do; the
  radius-growth check uses the stacked box; the CDXML caption gets one line per item (one centered `<t>` with
  LineStarts, or a `<t>` per line when one has a sub- or superscript, as a scheme's conditions; a one-line label
  stays Left, as 1.0 wrote it). C4 dropped from backlog.md. Gallery: m6_heck_precat_cycle_x1.0's step 2 reads
  [alkene coordination, migratory insertion] (D3's case); the radius is unchanged (the one-line labels set it).
- **Stage 7. C18, captions under species** (from F5's "(Ra)" / "(Sa)"; done 2026-12-17). A top-level
  `captions:` beside `numbers:` (user, 2026-12-17: a key of its own, not plain text only): richtext markup, with
  `**…**` bold added for every text (a cited compound number), a list for several lines. Under each species its
  number, then its caption (`placed.Tag`), the row's first lines on one baseline; `numbers:` works without `steps`.
  Every context (feature-matrix row), cycle tail species included (their numbers were dropped before). M1: a
  caption wider than its species widens its place. CDXML: a number's Left `<t>` as before, a caption Left (one
  line) or centered. Golden (`pre-stage7`): no render changes. C18 dropped from backlog.md. Gallery: m1_captions_x1.0.
- **Stage 8. C19, row labels** (done 2026-12-17). A `label` on the first step or a `new_row` step; the blocks
  left-aligned in one margin (the widest + arrow_gap, counted in `layout.width`), each ink-centered on its row's
  axis as a '+' (the planned baseline-on-axis sat visibly high: both rendered, centered kept). Regular caption
  text with markup, a list for several lines. No labels on wrapped rows; refused on other steps and resonance
  steps. CDXML: a Left `<t>`. Golden: no render changes. C19 dropped from backlog.md. Gallery: m3_radical_chain_x1.0.
- **Stage 9. Gate phase 23** (done 2026-12-18) for the text of C4, C18 and C19 (a ChemDraw re-save by the user). Files written
  2026-12-17 (`cdxml_gate.py --phase 23`): m6_heck_precat_cycle, m1_captions, m3_radical_chain and
  tests/specs/captions_scheme_x1.0 (a scheme's captions, a two-line row label with bold, bold in conditions).
  Round 1 (`phase23_1/`): everything kept (bold faces, captions and numbers within 0.01 pt), but `LineHeight="auto"`
  set two-line blocks 10.46–10.54 apart, against our 10.05. The user chose to pin it: multi-line `<t>`s carry the
  drawn pitch. Round 2 (adds m2_wrap_conditions): ChemDraw keeps it in whole points (drawn 10.0). Done 2026-12-18;
  gallery CDXML snapshots m2_scheme_basic, m2_wrap_conditions, m6_heck_precat_cycle changed in LineHeight only.

### Part 3: the riskiest item, then the release

- **Stage 10. C17, `coordination` with `haptic`**, with stage 3's Zeise fix. Needs a rule for the η
  line's centroid as one slot of a named shape and a decision on leg lengths (C14 removed the haptic
  leg key); no ChemDraw reference for a square-planar η² complex yet. Its own gate phase 24, or deferred
  to 1.2 if it slips. Built 2026-12-18 (the user's choices): an η² / η³ group takes one slot, named in `ligands`
  by any of its bound atoms; its line runs along the slot at §21's measured distance (no new number: style-spec.md
  §22 "η groups on slots"); the other bonds a bond length, stretched by §25, the η line with them (the user, after the
  first review); on a wedge or hash slot the η line is
  plain; η⁵ / η⁶ rings refused on a slot. Every haptic metal of the species needs an entry. Contexts:
  tests/specs/coordination_haptic_step / _cycle ✓, curved arrows and resonance ✗ (as haptic). C17 dropped from
  backlog.md. Gallery: m1_coordination_x1.0 gains Zeise's anion and (η²-C₂H₄)Fe(CO)₄, approved by the user 2026-12-18. Gate
  phase 24 passed (re-saves 2026-12-18; style-spec.md §22). **Done 2026-12-18.**
- **Stage 11. Release prep.** Optional M5 round r6 on the release candidate (the six new prompts plus
  C18 / C19 prompts); version bump, CHANGELOG date, gallery `CreationProgram` stamps, tag.
  M5 rounds r6 and r7 done 2026-12-18 (docs/lessons.md); r7's fixes in fbb13f4 and 666e79f, its feature gaps in
  backlog.md. Isotope mass numbers stay in the backlog (the user, 2026-12-18). Version 1.1.0, CHANGELOG
  dated and gallery stamps set 2026-12-18; dev-1.1 merged into main and tagged v1.1.0.

Left in the backlog: C2, C3 (larger layout work), C15 (needs references), C16 (no use case), C7, C9,
C11, C12 (new scope), C10 (C18's captions cover Ra/Sa for now).

## References

All drawn 2026-12-11 in one ChemDraw session, ACS Document 1996 (×1.0), in
`reference_renders/chemdraw/` as `<name>.cdxml` and `<name>.svg`:

- F1, `haptic_x1.0`: η²-alkene Pd, η³-allyl Pd, ferrocene, a CpM half-sandwich, (η⁶-benzene)Cr(CO)₃ (measured, §21).
- F1, `aromatic_x1.0`: aromatic circles in benzene, Cp⁻ and naphthalene (one circle per ring), and
  ferrocene and the Cr(CO)₃ complex drawn with circles (measured, §21).
- F3, `bicyclic_x1.0`: norbornane, bicyclo[2.2.2]octane, [3.2.1], [3.3.1], tropane, camphor, quinuclidine; redrawn
  2026-12-15 in the chairs' perspective, with flat norbornane, [2.2.2] and quinuclidine (measured, §23).
- F4, `polymer_2_x1.0`: nested brackets, a graft copolymer, a crosslink between two chains (saved as
  `polymer_2`, renamed 2026-12-14). ChemDraw writes a nested `bracketedgroup` before the outer one's
  attachments, against the 2003 DTD (`REFERENCE_DTD_GAPS`): the writer's order is an F4 decision.
- F5, `atrop_x1.0`: (R)- and (S)-BINOL, BINAP, 2,2′-dimethylbiphenyl.
- F6, `coord_geom_x1.0`: the five coordination geometries (F6 row).
- F8, `chair_2_x1.0`: trans- and cis-decalin, a steroid A/B pair, a spiro chair, a boat.

Order after F1 (2026-12-14): F6, then F2 (uses F6's geometry), F8 and F3 (templates and front
bonds), F5 and F4, then F7 (it records the specimens the others add to the probe). F9 and F10,
added 2026-12-15 after F7, came last; they need no reference. No feature added a probe specimen
(F10's `loop.*` keys come from `derive.py`'s placement rule), so the probe stays at version 2 and
no probe re-saves are needed for 1.1 (F7 status).
