# Lessons

Curated, dated lessons from development sessions.

## 2026-10-24 (M1)

- **ChemDraw's label clip is offset from the drawn glyph.** A hull-plus-margin model leaves
  a systematic left/right asymmetry of about 0.1 pt. Shifting the hull by (−0.05, +0.08) pt
  removes it (worst 0.060 pt, `measure_refs.py --fit-clip`). Identical geometries in one file
  already differ by 0.05 pt, so don't chase residuals below that.
- **Wedges are not triangles.** The sides extrapolate to ±LineWidth/2 at the stereocenter,
  like the hash outline. The narrow end is cut along bisectors with the neighboring *plain*
  bonds; stereo neighbors are ignored. Drawing a point-apex triangle leaves a visible sliver.
- **Stroked miter polylines reproduce ChemDraw's filled bond polygons.** That covers degree-3
  points and ring corners, with no extra fill wedges (< 0.2% of ink pixels differ at 20 px/pt).
- **`measure_refs.measure()` mutates the Doc** (`Shape.owner`). Run `assign()` again only on
  a copy with the owners cleared.
- **Templates are in ChemDraw's SVG frame**, not CDXML's: `load_cdxml` already adds the path
  offset. Scaling a 1.5 Å molfile by the *median* bond (11.51 vs 11.52 at ×0.8) drifted far
  atoms by 0.03 pt. `chem.to_molecule` maps 1.5 Å layouts exactly.
- **RDKit with `sanitize=False` parsing never perceives E/Z.** Call `AssignStereochemistry`
  before CoordGen, or Z-alkenes come out E.
- **`Path("acs1996_x0.8").suffix` is `".8"`.** Don't detect file paths by suffix.
- **CDXML fragment order is not visual order**: labels_x1.0 fragment 1 is –NH₂, not H₂N–.

## 2026-10-24 (M1 follow-up: stereo_x*, clearance_x*, double_bonds_2)

- **Ask for references that sweep the variable.** The first M1 references showed slanted bonds
  into H/I/N as "outliers". Bonds at 12 directions for 7 labels showed they weren't outliers
  of a hull model: the hull model was wrong. ChemDraw measures the glyph's extent along the
  bond within a band around it (§2.1).
- **ChemDraw right-justifies two-letter elements** when the bonds point right (Cl–: the l is
  on the atom). The same test sets the H side. A 4.7 pt "clip error" was a placement error.
- **ChemDraw ties follow the drawn bond direction**, not the screen. My "upper side" guess
  for E-alkenes matched one drawing and failed at 180°.
- **RDKit's molfile writer drops wedges on non-stereocenters.** ChemDraw wedges are drawing
  marks, so `cdxml_to_molfile.with_wedges` writes them into the bond block. `build_mol`
  ignored `WedgeEnd` / `WedgedHashEnd` displays until this was fixed.
- **Thresholds measured on one side only need a bracket.** The hash count step lies between
  D/HashSpacing = 1.997 and 2.05; a cut exactly at 2.0 flipped when the clip model moved by
  0.01 pt.
- **An "off-anchor" label is a rule until shown otherwise.** I excluded double_bonds_2's
  aldehyde O labels as hand-moved; they are ChemDraw's default: a terminal label on an offset
  double bond moves bond_spacing/2 toward the second line. Measure the offset in the bond
  frame (perpendicular 1.30 = s/2 at both orientations) before calling anything manual.
- **Compare unions, not shapes, at joins.** Our butane wedge matched ChemDraw's polygon
  (Hausdorff < 0.01) yet the join showed a gap: ChemDraw's *neighbor* bond starts 1.5 pt
  behind the atom to fill the notch. Look at the zoomed overlay, not just per-shape numbers.

## 2026-10-24 (M2: schemes)

- **LineHeight "auto": the pitch depends on the content.** Plain lines are size + 0.05 (hhea
  ascent + descent = 1 em), but a subscript on the upper line adds 0.775 pt and one on the lower
  line a further 0.15 (×1.0). Two data points per preset fit it; neither ink nor font extents do.
- **Check kerning against an independent source.** `measure_refs` places glyphs inside a run
  with our own kerning, so "the 11 ink width matches kerned Helvetica" was circular. ChemDraw's
  PDF glyph origins (`pdf_char_origins`) settled it: ChemDraw kerns.
- **ChemDraw stores typed formulas as fragments.** K₂CO₃, LiAlH₄ and PCC are one-node fragments
  with a label; treating them as structures broke rows and gaps. They are captions.
- **Align by ring center, not by ink, when every structure has a ring.** Row 1 of scheme_multi
  (OMe on top, OBn below) has ring centers on one line and ink centers 9 pt apart; scheme_basic,
  with ethyl iodide, is ink-centered. Both sit 0.25 above the axis: the center of the arrow's
  bounding box, which ChemDraw's asymmetric head pulls up.
- **Hand placement shows up in the scaled references.** The ×0.8/×0.6 conditions overhang
  their arrows (pad down to −1.4 pt): ChemDraw scaled the text about its anchor. Use ×1.0 × k
  for such values and say so in the preset comment.
- **rdAbbreviations matches aromatic patterns.** On our Kekulé mol it silently found OMe but not
  OBn. Find groups on an aromatic copy, then collapse them on the Kekulé mol.
- **CoordGen's coordMap holds atoms to ~0.005 Å, not exactly.** RDKit's matching depiction is
  exact but lays new atoms out at 1.5 Å; scale the reference to 1.5 Å and back.
- **The conservative stroke bbox is not ink.** `Polyline.bbox` pads miter joins by a full line
  width; scheme gaps measured 0.3 pt wide until the layout used `ink_bbox`. M1 kept `bbox`, so
  approved renders didn't move.
- **Affinity and resvg disagree on how to name a face.** Affinity ignores font-weight and
  font-style and needs "Helvetica Bold" / "Helvetica Oblique" in font-family; resvg matches only
  the family "Helvetica" (the n of n-BuLi vanished from ChemDraw's reference PNG). We write face
  names and `preview.rasterize` maps them back. The PNG review can't catch an import problem:
  test new text styles in Affinity with a one-row-per-encoding file.

## 2026-10-24 (placement defaults)

- **Hand-placed reference positions are not data.** Arrow gaps, conditions offsets, number
  gaps and charge positions in the references were set by eye (arrow gap 10.3–22.0 pt); their
  medians (13.11) looked precise but weren't. Presets now use round defaults on a 0.5 pt grid,
  each preset rounded from its own measurement, with the median kept in the comment
  (`placement:` list). Don't copy artifacts of ChemDraw's drawing either: its 0.25 pt
  structure offset came from the asymmetric arrowhead's bounding box, so with our symmetric
  head structures sit on the axis.

## 2026-10-24 (M3: mechanisms)

- **A one-atom fragment isn't always a formula.** measure_refs read every single-node fragment
  with text as a caption (K₂CO₃), which dropped Br⁻ and Cl· from mech_basic. A formula has a
  `NodeType` (Nickname, Fragment, Unspecified); a lone atom has an `Element` and none.
- **ChemDraw scales the hand-drawn curve but not its head or dots.** The curved arrows' heads
  and strokes are the same at ×1.0/×0.8/×0.6, while the curves scale with the document. Its ×0.8
  dots are the ×0.6 size (0.533), so dot radius, spacing and lone-pair gaps are not k-scaled.
- **Overlays find what tables miss.** The fishhook's stroke ends 0.25 pt beside the half
  head's axis, toward the barb. That showed up as red and blue slivers in the compare overlay
  before any measured number did.
- **seg_seg_dist is not a crossing test.** It is the minimum endpoint-to-segment distance, so
  two crossing segments report a positive distance. Mechanism checks use
  `geometry.segment_distance`, which tests the crossing first.
- **A lone pair can straddle a bond.** With the bond between its dots, no dot touches the bond,
  but the pair still reads as on top of it. The check tests the segment between the two dots too.
- **Pick the arrow's free choices by what it would hit.** Fixed rules (bow away from the
  centroid, the pair facing the bow) still landed heads on C=O and triple bonds. The planner
  builds each candidate (both bows × each lone pair) and keeps the one with the fewest clashes.
  The dot set an arrow leaves is drawn facing its target before the layout runs.
- **The linear-chain rule rules out by-products.** Each step's `from` must start with the
  previous `to`, so HBr from the H abstraction would have to be carried into the Br₂ step.
  Propagation is two specs until M4 layouts. **Closed in M4 (2026-10-25):** `from` starts with
  a prefix of the previous products; the rest stay behind as by-products.

## 2026-10-24 (M3: gallery review)

- **A fixed-point solve can settle on a curl that points backwards.** The tip, stroke end and
  end tangent were iterated together. For C=O → O and O–H → O, it converged (or stalled) on a
  short loop beside the tail whose head pointed back at the bond. `mechanism.solve_end` now
  scans approach directions round the target and bisects the end-tangent condition. Several
  roots can exist, and the planner tries each. A sign change at a jump in the tip distance (a
  dot pushing the tip out) is not a root.
- **Greedy arrow choices box each other in.** Fishhooks meeting between two species share a
  side, and a bond's second arrow takes the other side. So the first arrow's bow decided where
  the third could go, and in the H abstraction that forced it across a methyl. `plan_step` now
  tries every combination of bows and keeps the one with the fewest clashes.
- **Lone pairs stay put; the arrows are decorations.** Lone pairs on target atoms (the user's
  call) put dots exactly where heads land. Moving the pairs out of the way was rejected at
  review: pairs belong in their usual places. Instead the planner may stop the tip 1.5 or
  3.0 pt farther out or flatten the curve (×0.75, ×0.5). A head more than 10° off its atom
  counts as a clash. Pushing the tip past each dot was tried and dropped: it makes the tip
  distance jump, so the end tangent has no exact solution and the head points at the pair
  instead of the atom.
- **Clear the dots, not only the label, and measure the gap to the nearest point.** head_gap
  was measured along the head's line through the box center. A head coming down onto a pair
  stopped between its dots (E2, SN2 ×0.6), and a diagonal approach sat about head_gap / √2
  from the box corner (SN2 ×0.8, ×1.0). The user: "It should end just above."
  `mechanism.clear_along` now keeps head_gap from the box and every dot of the target atom.
  A short bond-to-own-atom arrow often can't then aim exactly at the center: the shape's end
  tangent is fixed relative to its chord. So for labeled targets the head only has to point
  into the ink box past the dots (`aims`). Off a root, the head's own direction moves its
  tip, so the end is re-solved for the fixed tip (a plain fixed-point iteration oscillated
  there). Flipping a bow now ranks behind all shape choices, so the default side wins when
  it is clean.
- **ChemDraw can put a Bézier handle on its end point.** The new C–Br → Br arrow in mech_basic
  has c2 = p3, so the end tangent comes from c1. Both measure_refs and `head_polygon` fall
  back to it.
- **Fishhooks that form a bond meet in the middle, but a plus sign is often there.** They
  point at a spot just past the plus sign on their shared side, rather than at either atom.

## 2026-10-25 (M4: resonance, sequences, rows)

- **Charges belong to the structure's ink.** The σc gap read 12.56 against 7.68 elsewhere
  because `_structures` left out charge bars, and σc's ⊕ faces the arrow. With charges joined
  to their structure every ×1.0 gap is 7.68 (`resonance_summary`).
- **Measure units without placing them twice in y.** Rows depend only on x widths, and a
  species' width doesn't depend on its vertical anchor. So `build_scheme` places once to
  measure, breaks greedily, and places again with the breaks and each row's own ring rule.
  Single-row output stayed byte-identical (all 37 gallery SVGs) through the refactor.
- **A Bézier's control hull is not its ink.** Rows were stacked with curved arrows' control
  points, which reach far past the curve: the first nitration row gap came out ~58 pt instead
  of 34.5. `Path.ink_bbox` solves the cubic's extremes.
- **Plan a step's curved arrows with its reactants' row.** When a step's arrow starts a new
  row, its reactants (and so its curved arrows) stay on the row above. Planning them with the
  arrow's row moved them with the wrong row.
- **Abbreviations must keep the attach atom's map.** `condense` dropped the map number, so
  contributors aligned by atom maps left NO₂ free, and CoordGen put it on the ring after a
  flip. The dummy atom now keeps the map.
- **Adding obstacles can't change a clean plan.** Reaction and ↔ arrows joined the curved-arrow
  planner's obstacles. The planner keeps the lowest score, and new obstacles only raise other
  candidates' scores, so every approved (clash-free) plan stays the same.
- **Ring bonds next to the tail's bond need the far side.** A head on an existing bond sits on
  the tail's side of it; for adjacent ring bonds that side is inside the ring. The planner now
  also tries the far side.
- **Added species belong above an arrow (user review).** HSO₄⁻ floating after the bracket read
  as coming from nowhere. Reactants a mechanism step adds now sit above its arrow, and the
  arrow stays on its reactants' row, so a row may end with an arrow.
- **Don't pin atoms whose neighbors change.** Nitrobenzene copied σc's N position, where C11 was
  sp3, so its C–N bond was off the ring bisector. `chem.stable_core` pins only the largest
  connected group of matched atoms with unchanged neighbor counts.
- **Fallback heads don't hold the planned stop.** Water's O–H → O loop above an arrow can only
  aim (no exact end-tangent root); its tip lands 3.77 pt out, between the 2.5 and 4.0 stops.
  The head-gap test now accepts the whole FARTHER range.
- **A rule from the references can block a fix.** Moving a crowded N⁺ charge to the largest
  gap changed m1_set_x*: ChemDraw keeps N⁺ upper right with bonds at 0° and 180° (45° off
  every corner). The fallback only applies when a bond is within 45° of every corner.


## 2026-10-25 (M5: baseline trials, round r0)

Six fresh agents ran the benchmark prompts (`examples/benchmarks/`) on a frozen copy of the
skill. Validate runs / renders: synthesis 2/2, SN2 5/5, E2 4/4, radical 4/4, carbonyl 7/6,
nitration 21/6. All delivered; nitration at x0.6 after giving up on the default preset. Inbox
triage (each item: fix + test, lesson, or discarded):

- **Unbracketed atoms lost their H in the product comparison** (3 of 6 trials: `C[C:3](C)C`,
  `S(=O)(=O)O`). `canonical` set NoImplicit before folding the implicit H into the explicit
  count. Fixed; `test_unmapped_atoms_keep_their_implicit_h`.
- **The mismatch message didn't say which atom was missing.** It now lists map numbers found
  on one side only, and validate prints paste-ready `suggested:` products. Tests in
  `test_electrons.py`, `test_broken.py`.
- **fontTools parse notes on stderr** looked like the fallback-font warning (4 trials).
  Silenced the fontTools logger; `test_validate_prints_nothing_on_stderr`.
- **Lone pair on an unlabeled carbanion** (C≡N⁻): the message now says
  `add show_carbons: [n]`; `tests/broken/lone_pair_unlabeled_carbon.yaml`. Auto-labeling was
  left for later: it changes renders.
- **Overrides were blind.** render.py prints each curved arrow's bow;
  `test_the_reported_bow_reproduces_the_default`.
- **Nitronium drawn bent** (r0 nitration, x0.8): aligned to HNO3's bent atoms because its
  stable core is 2 atoms and the fallback pinned everything. An alignment that bends an sp
  atom by more than 10° is now dropped for the species' own layout, so `align: false` is no
  longer needed there. Gallery unchanged; `test_an_alignment_that_bends_nitronium_is_dropped`.
- **Validate took 13–21 s on nitration**, which made override loops expensive. The arrow
  planner's `clashes` now skips pairs whose boxes are farther apart than the threshold
  (exact: such a pair can't be closer). 21.7 s → 4.2 s; gallery byte-identical.
- **Switching presets to make rows fit** (nitration): a doc fix. SKILL.md and
  `references/workflow.md` say to keep the user's preset; three rows is expected.
- Discarded as cosmetic defaults, for gallery review later rather than M5: the SN2 C–Br loop
  sits above the bond by default; cramped homolysis fishhooks on Br–Br; an E2 partner facing
  away (documented in workflow.md's common mistakes instead).

## 2026-10-25 (M5: re-trial, round r1)

Same six prompts on the fixed skill. Validate runs / renders (r0 → r1): synthesis 2/2 → 2/1,
SN2 5/5 → 4/4, E2 4/4 → 4/3, radical 4/4 → 3/3, carbonyl 7/6 → 7/6, nitration 21/6 → 7/4. The
nitration trial stayed at acs1996 (three rows), used `--suggest`, and with its one override
removed renders pixel-identical to the approved `m4_nitration_x1.0`. Inbox triage:

- **A suggestion can hide a wrong arrow** (SN2: `lp(1) -> atom(2)` gave `[OH+:1]`, `[CH3-:2]`).
  The mismatch now names such an arrow and says `to: "between(1,2)"`; the suggestion header
  says to fix the arrows if the products look wrong. `test_lp_to_another_atom_points_to_between`.
- **Suggested water drew as HO–H** (E2). An atom holding a mapped H atom now gets its other H as
  atoms: `[O:1]([H:4])[H]`. `test_suggested_water_draws_both_h`.
- **RDKit's valence error named an atom index** (nitration: `[H:17][CH:11]`). It now names the
  species and map number and says to drop the bracket H; RDKit's own log line is blocked.
  `tests/broken/h_written_twice.yaml`.
- Doc fixes: reagents named in the request go over the arrow and no unstated conditions
  (synthesis); `--maps` from the first render (carbonyl); a step whose arrows would cross a
  by-product goes on its own row (radical).
- **O4's lone pair touches the N–O4 bond end in nitric_h** (nitration). Also in the approved
  gallery render; the dots-on-bonds check misses it by a hair. Open for the user: fixing it
  changes an approved image.
- Discarded: hν reads as "hv" at 4 px/pt (the SVG has U+03BD; Helvetica's ν looks like that);
  "arrow crosses the O4 charge" (the crop shows it passes beside it).

## 2026-10-25 (M5: acceptance)

- **Accepted.** In a use session (`~/Claude/struct_svg_gen/`, skill symlinked) the user gave the
  one-sentence nitration prompt and approved the render without editing the spec. Saved as
  `examples/benchmarks/nitration_accepted.yaml`, gallery case `nitration_accepted`.
- **The session reused the approved example.** The accepted spec is
  `examples/m4/m4_nitration_x1.0.yaml` line for line (`_2` names, `align: false` and its comment),
  so it shows the skill finding and adapting its own example, not building the mechanism.
  `references/workflow.md` names that file as the approved result, which invites this. The
  evidence for building from scratch is the r1 trial, which could not read `examples/` (7
  validate runs, 4 renders, same drawing). For a future acceptance of a new mechanism, use a
  prompt with no example in the repo.
- **Inbox: no silyl abbreviations** (same session, `abbreviate: [TMS]`). Added TMS, TES, TBS,
  TIPS to `chem.ABBREVIATIONS`; `test_silyl_abbreviations`. They follow the existing rule: a
  bond leaving to the right is unmeasured, so turn the structure.

## 2026-10-26 (inbox: ring carbanion lone pair vs ⊖)

- **Place dots before the charge on an unlabeled atom.** A ring [CH-] with an arrow from its
  pair had the ⊖ on the outward bisector first; the pair then split the 240° exterior gap and
  landed 60° from the ⊖, touching its bar, and `tail_side` couldn't help (one set only). Now the
  dots take the bisectors and the charge goes beside them, inside the largest bond gap. Scoring
  by clearance alone first put the ⊖ inside the ring (nothing is near there): restrict charge
  directions to the exterior gap. `test_mechanism.py::test_ring_carbanion_pair_on_bisector_charge_beside`.
- **A clean geometry check is not a readable drawing.** The fix moved unlabeled cyanide's pair
  onto the axis, so `tests/broken/lone_pair_unlabeled_carbon.yaml` stopped failing, though
  ⁻:≡N with no C reads badly. validate now flags dots on any unlabeled atom with ≤ 1 bond
  directly (user decision), rather than relying on a dot/bond overlap to catch it.

## 2026-10-26 (arrowheads as SVG markers)

- **Markers are the default; Affinity needs `--affinity`.** Every arrowhead is now a
  `scene.Marker` on its shaft, written as `<marker orient="auto" markerUnits="userSpaceOnUse">`
  in one `<defs>`, so a head follows the curve when it is edited (Inkscape, browsers).
  `Marker.place` returns the leaf the heads used to be, and `head_leaves()` places them, so
  bboxes, `head_polygon`, `clashes` and `layout._arrow_parts` read the same geometry.
- **Probe (user check):** Affinity imports the shafts with no heads at all (both marker unit
  modes, `auto` and `auto-start-reverse`). Inkscape → copy → paste into Affinity brings the heads
  over, but as loose shapes that no longer follow. resvg draws markers like the separate shapes
  (gallery: ≤ 0.26 alpha, no pixel past 0.3 at 4 px/pt).
- **`render.py --affinity`** (`to_svg(affinity=True)`) writes each head as a separate shape after
  its path: byte-identical to the pre-marker output, so the approved gallery PNGs match it
  exactly. compare.py uses it too, since `measure_refs.load_rendered` parses the head paths.
- The resonance start head is a turned-around shape with `orient="auto"` (SVG 1.1), not
  `auto-start-reverse` (SVG 2).

## 2026-10-26 (bold and italic: face names only for Affinity)

- **Face names broke bold and italic in Inkscape and Chrome.** `font-family="Helvetica Bold"`
  (written since 2026-10-24 for Affinity) is no family to Inkscape or Chrome: Inkscape drew a
  wide substitute sans, Chrome drew Times (user report; reproduced with Inkscape's CLI export and
  headless Chrome). Safari and Affinity resolve it; resvg never saw it (`rasterize` maps it
  back), so no test or PNG review caught it.
- **No single encoding serves both.** Probe (one row per encoding): the face name first in the
  family list plus `font-weight` / `font-style` renders correctly in Inkscape and Chrome, but
  Affinity imports it as regular (user check). PostScript names (`Helvetica-Bold`) fail in
  Inkscape. So the default writes the family list with the attributes, and `--affinity` keeps the
  bare face names, alongside its separate arrowhead shapes.
- Editor checks of a new encoding need all three: Inkscape, Chrome and Affinity. Inkscape and
  Chrome can be checked here (`inkscape f.svg --export-type=png`; headless Chrome needs to run
  outside the sandbox); Affinity needs the user.

## 2026-10-26 (inbox: phenol H abstraction by X·)

- **Generic atoms are a drawing label over a real stand-in.** SMILES can't put a radical on
  `*`, so `[*:9]` with `electron(9)` failed. `labels: {9: X}` (spec level, by map number)
  replaces the drawn symbol only. Valence, lone pairs, radicals and the octet checks still use
  the stand-in (`[Cl:9]` for X·, `[H:6][Cl:9]` for HX). Pick a stand-in with the bonds and H
  count the label should show: a `[CH3:9]` stand-in for R would draw RH₃.
- **A resonance bracket may follow a step with by-products.** The first product opens the
  bracket and the rest follow it with "+" (`… ] + HX`). Before, abstraction and resonance had to
  be two specs.
- **Fishhook bookkeeping stays strict, and its message now names the missing arrow.** H
  abstraction takes three fishhooks (`m3_radical_propagation_x1.0`). With two, both odd bonds
  now say `add {type: fishhook, from: "bond(1-2)", to: "between(2,9)"}`.
- **Two fishhooks from a ring double bond.** In phenoxy → o-radical, the fishhooks from
  `bond(3=4)` took opposite sides, so the one to `atom(3)` started inside the ring on the
  double bond's inner line, and no `bow` combination validated. Both fixes are allowed (user
  decision): an inside tail starts `bond_tail_gap` past the inner line (offset double bonds
  only; centered ones keep the gap from the axis), and the second arrow may share the first's
  side, its tail moved `bond_tail_gap` along the bond toward its target. Same-side scores as two
  flips. At one flip it tied with the opposite side's flip and changed
  `m3_radical_propagation_x1.0` on rank alone. Phenol itself needs `orientation: {flip_h: true}`
  so its O–H faces X· (`tests/specs/phenol_x_abstraction.yaml`).

## 2026-10-26 (inbox: acetone aldol condensation)

- **`validate` never looked inside a species.** `check_scheme` compared whole species boxes,
  so a CH₃ label running into an O⁻ in the same molecule passed. `geometry_checks.check_labels`
  now reports a label that overlaps another atom's label or a bond not on its atom, for schemes
  and M1 rows (`tests/broken/label_overlap.yaml`). It is clean on every example and on all 482
  ChemDraw templates.
- **A crowded CH₃ flips to H₃C** (user decision, unmeasured; ChemDraw keeps `h_side`'s rule).
  `Drawer.flip_crowded_labels` keeps the flip only when the other side is clear. A gem-dimethyl
  beside O⁻ at `{flip_h: true, rotate: 180}` is blocked both ways (H₃C would hit the other
  methyl's H₃C), so the fix there is a different `orientation`, and the validator says so.
- **`align` / `orientation` on a step** got pydantic's "extra inputs not permitted". It now says
  they belong on the species.
- **One explicit C–H drew only that H.** `[H:6][CH:5]([H:20])…` showed two of three H's.
  `chem.parse_smiles` now adds a carbon's remaining H's as unmapped atoms when any of its H's is
  written as an atom (SMILES only; molfiles keep their own). The electron bookkeeping already
  treats unmapped H as implicit, so no spec needed changes. `m3_e2_x1.0` gained two C–H bonds,
  and `tests/broken/arrow_crosses_bond.yaml` needed `orientation: {rotate: -60}` on etbr to keep
  its arrow crossing the chain.

## 2026-10-26 (inbox: Lewis structure of CCl₄)

- **A user asked for CCl₄ with shared electrons as dots and no bond lines.** Bonds were always
  lines and internal carbons couldn't be labeled. `lewis:` on a species now draws a Lewis
  structure on a square lattice: every atom labeled, bonds as 1–3 shared-pair columns, or as
  electrons assigned per `formal_charge` / `oxidation_state` (references/scheme-schema.md).
- **"No non-bonded atoms one lattice step apart" can't be a hard rule.** A CH₃ on a three-way
  center (acetic acid, isopropanol) always puts one of its H's next to another branch. The
  layout minimizes such pairs, and the facing sides get no lone pairs, so nothing sits where
  a shared pair would. Four branches with H's (neopentane) don't fit at all and raise an error.
- **`no:` in YAML is `false`.** A species named `no` (nitric oxide) fails with a baffling
  "Input should be a valid string". Use another name (`nitric_oxide`).


## 2026-10-26 (curved arrows: hooks, aim, smoother arc)

- **Chord length alone is the wrong switch between shapes; adjacency is.** Arrows onto a bond
  next to their source (E2's C–H → C–C, a sigma complex's C=C → C–C⁺) were loops only because
  their chords are short, so they curled. They are now hooks built from end tangents: leave
  along the source bond's normal, land along the target bond's normal, circular-arc handles.
- **A C–H → C–C hook has no room on its own side: it goes through the forming π bond and
  back (user choice 2026-10-26).** The tail and the near side of the target sit in the same
  ~110° angle between the bonds, so the head squeezed in beside the tail. A head that merely
  crossed the bond was rejected. Six options were rendered side by side (`build/arrow_review/
  cramped_options.png`, same framing for each). Chosen: through the bond, a large curl
  (handles ≥ 0.9 bond lengths), the head pointing back at the bond turned 30° toward the
  shared atom. Define such a turn geometrically (toward the shared atom), not as a screen
  rotation, or a mirrored drawing gets the other option. Ring C=C → C–C hooks keep the near
  side (since 2026-10-27, inside the ring: see below). Keep both plain sides as fallbacks: phenoxy's C=C → C–O
  needs one, because the radical's fishhook meets it there.
- **Show options with fixed framing.** Crops centered on each arrow's own box made six
  variants look alike; centering every crop on the target bond at one scale made them
  comparable.
- **Bond → own-atom arrows stay loops.** A hook was tried (end tangents chosen, 36 landing
  directions, the shortest clean stroke first). It failed: between a bond's midpoint and its
  own atom there is barely room for the 4.8 pt head. On H–C → C the tip and tail share one
  90° gap between bonds, so the head lay across its own tail. On Br–Br and C=O the clean
  candidates swung wide around the dots. ChemDraw's loop (out and back) fits. What the loops
  needed was the tail at the *drawn* bond's midpoint (a label shortens it) and a stricter aim.
- **"Enters the ink box" is too loose an aim.** Water's O–H → O head clipped the O's box 28°
  off its center and read as pointing at the lower pair; a clean candidate with a 0° miss
  existed at curvature × 0.5 but ranked lower. Labeled targets now also need ≤ 20° from the
  box center. A miss costs 0.5 + miss/360 of a clash. With a flat penalty, ties went by rank
  (nitration ×0.6 jumped from 22° to 48°). With 1 + miss/180, an aiming head that crossed a
  charge beat a clean miss, and validation failed. A miss must cost less than a clash.
- **ChemDraw's arc can't be smoothed to strictly rising curvature with its tangent angles
  kept.** No handle pair does it. Refitting only the handle lengths gives an almost flat
  profile (2% wobble) and removes the head spike. The arc comes out 16% taller per chord.

## 2026-10-27 (curved arrows: ring hooks inside the ring)

- **A hook between two bonds of one ring goes inside the ring (user decision 2026-10-27).**
  Leaving a ring bond along its normal and landing across the next bond is a 120° turn
  (adjacent hexagon edge normals differ by 60°). Bowed away from the centroid, the turn
  wrapped the wrong way round the outside of the vertex, so the σ-complex arrows came out
  squat. Inside, a circular arc fits exactly. The HOOK_REACH minimum (0.35 bond) made the
  handles 1.7× a circle's on that short chord and the arc pointed, so ring hooks use pure
  circular handles. The head doesn't scale (4.8 pt at every preset), so at ×0.6 it hid most of
  a 3.8 pt chord: sliding both ends 0.25 bond away from the shared atom gives the stroke room,
  and looks better at ×1.0 too.

## 2026-10-27 (right-justified abbreviations; horizontal bond clip)

- **ChemDraw reverses a right-justified nickname in display only.** abbrev_x* stores "OMe" in
  the CDXML for both forms; the SVG shows MeO. The reversed texts (MeO₂C, O₂N, F₃C, AcHN; Ph,
  TMS unchanged) had to come from the SVG, and measure_refs now finds a nickname's anchor by
  position (the glyph centered on the atom) rather than by the CDXML text.
- **The last letter is centered, not the attachment element.** For MeO / MeO₂C / O₂N they
  coincide; Ph– and TMS– settle it (h, S on the atom). Same rule as Cl– (§2).
- **Controls caught an old bug.** The left-justified copies, drawn only as controls, showed
  TMS/TES/TBS/TIPS and Ac bonds ending 2.4 / 0.65 pt short of ChemDraw's: the band model
  ignores T's bar and A's foot. Whole-outline clipping for horizontal bonds fits them, and also
  fits the –F exception that had been an xfail since M1. Lesson: draw the "known-good" form next
  to the new one; it was never measured beyond OMe/OBn.
- **A refit can move a fitted value inside its noise.** With the horizontal rule, the outline
  offset refit to −0.01 (was −0.02). One new row (MeO₂C at 150°, ×1.0) sat at −0.102 with the old
  value, so the presets take the refit; three gallery renders moved by 0.013% of pixels.

## 2026-10-27 (equilibrium arrows; large arrowheads)

- **A half head is half of the full head, not a new shape.** Length, inset, shaft end and the
  0.4375 control ratio all carry over, measured from the shaft's center line; only the tip and
  notch move to the inner edge (shaft width / 2). Measuring in the inner-edge frame gave a
  different, misleading ratio (0.53 vs 0.50 for the large head); the center frame gives 0.4375
  for both sizes.
- **ChemDraw's two half heads differ.** The back shaft's back-edge control sits 0.60 nearer its
  center line than the forward shaft's, in every file and both sizes. Only a per-control-point
  comparison found it; overlays at 4 px/pt look identical.
- **Head3D / Tail3D are not the arrow's ends.** A balanced arrow's back tip reaches 0.9 beyond
  Tail3D (the stagger); an unbalanced arrow's long shaft spans them exactly. Our ends are the ink
  extent; compare.ref_arrow converts.
- **The unbalanced ratio is on the butt → notch runs.** ArrowEquilibriumRatio 300: long / short
  = 3.000 after subtracting each head's inset, at every preset and with flat heads, while tip-to-tip
  lengths gave 0.38–0.41.
- **Check every arrow's CDXML head attributes.** arrows_large_x1.0's unbalanced arrows carry
  CenterSize 1500 (flat back) while the rest carry 1313: a settings change that didn't reach every
  arrow. Reading the attributes per arrow caught it before it became a preset value; the user
  re-exported (all 1313), which also moved the large head by ≤ 0.02 pt (9.00 / 2.325 / 7.88 / 7.83):
  re-measure after any re-export, don't keep the old numbers.
- **Inbox 2026-10-27, flipping one ring about its bond** (terminal pyrazine of an oligomer): not
  supported; `orientation` flips whole species and a mirrored SMILES gives the same layout.
  Workaround that worked: a molfile with the ring mirrored across the inter-ring bond (`molfile:`).
  Candidate feature: a per-species `flip_ring: <map number>` that mirrors the ring containing
  that atom across its bond to the rest.

## 2026-10-28 (by-products and reagents in mechanisms: omit and over)

- **Draw a mechanism the way a chemist would** (user feedback on the nitration and a Perkin
  condensation). Every product of every step was drawn, so bisulfate, water and AcOH sat in the
  scheme and were never seen again, and the first step's acid or base sat inline with "+". A
  chemist draws a reagent that only gives or takes a proton above the arrow, omits products that
  leave the story (writing "−H2O" / "−AcOH" / "−AcO⁻" on the arrow when the loss matters) and
  omits the acid or base regenerated in the last step without comment.
- **The bookkeeping still needs those products,** so the spec keeps them: `omit: [names]` leaves
  products of `to` out of the drawing only, and `over: [names]` puts reactants above a mechanism
  step's arrow (the first step's too). The chain runs on drawn products: a later step that names
  an omitted product adds it as a reactant, drawn there for the first time (AcOH over the
  Perkin's last arrow; bisulfate over the nitration's last arrow). Omitted products take no
  occurrence (`name~k`), aren't aligned, and don't get the lone pairs they gain.
- **No automatic "−X" text:** species names aren't formulas, so the author writes it.
- **Not below ⇌, and not for the over-the-arrow reagent's conjugate** (user review of the Perkin,
  same day). "−AcOH" under the first step's equilibrium arrow read as AcOH lost in the reverse
  direction; and it wasn't needed: reagents written over an arrow aren't balanced, so the
  conjugate acid of the acetate above it is omitted silently. A loss goes above ⇌ (or below →
  when a reagent sits above it); the validator notes "−X" text below an equilibrium arrow.
- **Catching the first draft:** `validate.py` prints a non-failing `note:` for each non-first
  product of a mechanism step that is drawn and never used again, in schemes with two or more
  mechanism steps (a one-step SN2 keeps its Br⁻).
- **A reagent above the arrow and a target below the axis** make its curved arrow cross the
  reaction arrow (Perkin: acetate's O⁻ pointing down at the anhydride's lower H). Turning the
  reactant (`flip_v`) so the target faces up fixed both crossings; the validator reports them.

## 2026-10-28 (inbox: cramped curved arrows at a nitro / ring junction)

- **Triaged from issues/inbox.md** (a use session's SNAr Meisenheimer complex, DNFB + methoxide).
  In the resonance step `lp(9) -> between(9,10)` and the next `bond(9=10) -> between(9,14)` the
  arrows on the C(ring)–N(nitro) bond came out very short, and the lone-pair arrow nearly touched
  its dots. Turning one to bow left crossed a ring bond and another arrow, which the validator
  caught. The session kept the default bow there and set `bow: right, curvature: 0.8` on the
  other arrow. It was readable but cramped.
- **No fix yet:** the planner sizes an arrow by its chord, and a lone pair to its own bond, next
  to a ring, leaves no room for a longer arc that stays clear. A planner change would need a rule
  for these arrows; there is no ChemDraw reference with a nitro-group resonance arrow to measure
  one from.
- **For use sessions:** try `curvature` before `bow` on short arrows at a crowded junction, and
  re-run validate.py after each override (crossings are reported). If the arrow stays cramped,
  orient the species (`orientation: {rotate, flip_v}`) so the nitro group points away from
  the ring's other substituents.

## 2026-10-28 (CDXML export, phase 1 spike)

- **Write what ChemDraw writes, then ask ChemDraw.** The reference CDXMLs show ChemDraw's file
  conventions, not what it reads back. The writer copies them (style-spec.md §13), and the gate
  (`scripts/cdxml_spike.py`, Open 20) shows what ChemDraw recomputes on open.
- **ChemDraw's stored label p is not its drawn baseline.** p.y sits half the first glyph's ink
  height below the atom: 3.68 for O at 10 pt, 3.59 for N. ChemDraw draws both at 3.585. The label
  BoundingBox and the fragment box are in that stored frame too. Holding p to ChemDraw's within
  0.1 pt needed this; the drawn baseline alone missed by 0.10–0.11 pt.
- **Right-justified p is the end of the element's advance,** not the mirror of the left case.
  They agree only for one-letter elements (–Cl: +1.11, not +3.61). A one-character label keeps
  Left justification whichever way its bond points.
- **The published DTD is from 2003.** libxml2 can't parse its `AS` enumeration as written, and
  ChemDraw 26 writes two attributes it doesn't declare. Validate the references first, so a
  failure is known to be ours.
- **Font ids and object ids are separate namespaces** in ChemDraw's files (clearance_x1.0 has
  font 21 and bond 21). A uniqueness check over every `id` reports a false duplicate.
- **`Drawer.draw` shared the label TextRuns with `Drawer.labels`.** Translating the drawn group
  moved the Drawer's runs but not its `elem_origin`, so a placed Drawer mixed two frames. It
  now draws copies of the runs; the gallery is unchanged.
- **Gate result (same day, the user's re-saves):** ChemDraw keeps everything we write, and
  draws our files exactly as its own. The one label it changed exposed a bug in our SVG output:
  `h_side` treated alanine's vertical C–OH (off by 1e-4 in the RDKit layout) as pointing right
  and drew HO. A tie now allows 1e-3. ChemDraw also asked to expand a page that was too narrow,
  so the writer now sizes the page in whole pages. Charges don't follow a dragged atom, but they
  don't in ChemDraw's own files either.

## 2026-10-28 (CDXML export, phase 4a: abbreviations, resonance, wrap)

- **Copy ChemDraw's group, don't build it.** A nickname node holds the whole group at real
  coordinates. The writer copies each key's inner fragment from abbrev_x\<k\>
  (`presets/cdxml/<preset>.nicknames.xml`) and turns it rigidly onto the bond: no geometry typed,
  and all 21 keys at three scales match ChemDraw's to 0.02 pt, the 30° row included. Check that
  one template serves both forms before storing two: the right-justified form was the left one
  turned 180° to 0.01 pt.
- **The stored label y is half the ink top of all full-size glyphs, not the first.** NO2 and TMS
  sit 3.68 below the center (the O, the S), though N and T alone give 3.59. The first-glyph rule
  had held only because element labels start with their tallest glyph.
- **ChemDraw's numbers that look like style are sometimes constants or context.** LipSize is 60
  at every scale while the drawn lips scale; the ↔ box pad is 0.18 at ×1.0, 0.67 at ×0.8 and
  ×0.6, and 0.5 on a large-head ↔. Put such keys where the preset tests expect them (`exempt`,
  `approx`), not in `nonlinear`, which requires them to shrink.
- **References carry the user's editing history.** scheme_wrap_x\* steps cite hand-made
  `<group>`s (a species with its number; a formula caption with another caption and the step's
  own arrow), and scheme_multi_x1.0's nicknames carry Z, NeedsClean and ExternalConnectionNum
  from an expand / contract. Compare chemistry and positions; read a cited group as what it holds
  (`compare.cited_ids`).
- **A molfile alias hides the group from RDKit.** Expected SMILES for templates with nickname
  aliases must expand them (`tests/test_cdxml.py` `_expand_aliases`), or the round trip compares
  O=C(O)… with COC(=O)….


## 2026-10-28 (CDXML export, phase 4b: charges and Lewis structures)

- **When ChemDraw has no tool for it, draft and let the user edit.** ChemDraw can't draw Lewis
  structures, so there was nothing to measure. We wrote our own Lewis structures as ChemDraw
  objects (`cdxml_spike.py --lewis-draft`); the user kept them, and the reference now approves
  our positions (a test checks they still match). For anything ChemDraw's tools do place
  (circled signs, radicals), the draft left the object out so the user's tool placed it:
  otherwise we would have measured our own numbers back.
- **The user saved the reference over the draft.** Copy it into `reference_renders/` at once;
  the draft writer now refuses to overwrite.
- **A symbol's CDXML box sets its drawn size.** ChemDraw draws Electron dots at radius dx / 9 and
  sizes signs and rings from dx. The user's CH₂ dots came out larger at ×0.8 / ×0.6 because new
  symbols get 0.75 × LabelSize. `cdxml.*_box_dx` is drawn geometry after all.
- **Binding a symbol changes the chemistry.** ChemDraw turns an Electron bound to a node into a
  radical, and a Plus bound to a node into a charge. Display-only electrons and signs (Lewis
  bond electrons, oxidation states, "+3", the sign of "2+") must be free symbols, or RDKit reads
  back a different molecule.
- **Typing a charge into a label is fragile.** ChemDraw parsed "Fe2+" but not "O2−" (U+2212),
  and the O atom lost its element.
- **The user's by-eye placements aim at a rule, not at numbers.** They put every Lewis sign at
  the upper right. The lattice puts every bond 45° from each corner, so our 60° corner test had
  scattered the signs around.
- **ChemDraw binds symbols by distance, not by `<represent>`.** On open it attaches each sign,
  dot and pair to the nearest atom and recomputes that atom's charge and radical. So a sign has
  to sit nearest its own atom, which is also how a reader pairs them. Anything display-only
  must not be a symbol: digits and oxidation states became text, odd Lewis electrons ovals. The
  first gate showed this; a file that RDKit reads correctly before ChemDraw opens it proves
  nothing.

## 2026-10-29 (inbox: short curved arrows in tight spots, and E2 on a chair)

- **Triaged from issues/inbox.md, two items with one cause.** The Meisenheimer middle
  contributor's `lp(C⁻) -> between(C, N)` came out as a bare arrowhead. This is the 2026-10-28
  nitro junction again. An E2 on a chair (`bond(3-4) -> between(2,3)`) could not ship: its
  pass-through crossed the C3–C4 ring bond. The planner sized every hook from its chord and
  searched only ±20° around one landing. A chord of a few pt left it no candidate that both
  showed a stroke and found open space.
- **A threshold has to catch something.** The planned 1.5 head lengths of visible stroke caught
  none of the bad arrows (they showed 1.51–1.72), and at 1.75 the planner found a variant at
  1.77 that looked just as bad. Survey every arrow's number first (stroke shown, apex), then
  pick a value from the gap. The user chose 2.0. The approved ring hooks at ×0.6 (1.82) are
  exempt: RING_SLIDE is their own stroke rule.
- **Equal handles on a near-zero chord give a needle.** When the exit and the landing are
  nearly antiparallel, the loop is a thin teardrop. They must open at least 60°
  (EXCURSION_OPEN). The reach, 0.65 bond lengths off the chord, was picked from renders at
  0.5, 0.65 and 0.8.
- **Rank fallbacks after flips, not only after picks.** The excursion with the default bow first
  beat the user-approved pass-through, which needed the flipped bow. Excursions now add
  EXCURSION_RANK to the flip count, so every default candidate, flipped or not, comes first.
- **The first fix was legal but not natural** (user review of the gallery). The chair
  pass-through, which now validated, looped back on itself through two bonds. A chemist draws one
  arc of about 120° from the C–H across the ring bond onto the near side of C2–C3. That arc now
  comes first. Its tip slides out along C2–C3, where the angle to the ring bond opens, and only
  the stroke may cross the ring bond, not the head. The Meisenheimer loop showed a stroke, but
  its tail left the pair at an angle. A small arc that leaves straight off the pair, with its tip
  slid along C–N toward N, reads better. These slid arcs come before the open-space loops, and a
  lone pair's loop keeps the pair's direction. Show the whole drawing, not only the number the
  rule was written for.
- **Arrow order is part of the layout.** In the SNAr example the excursion took the space the
  N=O → O⁻ arrow needed, and no override cleared it. Listing the N=O arrow first did. The ×0.6
  copy was left out: at that size every candidate in the bracket clashes.


## 2026-10-29 (scheme alignment: pin or orient)

- **Triaged from issues/inbox.md: 7,7-dichloronorcarane drawn tilted.** `chem.prepare` picked
  the carbene over cyclohexene as the reference: correspondence counted only the shared maps (3
  vs 2), so cyclohexene's unmapped CH2s didn't count. With no unchanged core of 3 atoms,
  `stable_core` pinned every pair and the product took the carbene's bent Cl–C–Cl. Fixed three
  ways: the map-seeded MCS counts unmapped atoms; the reference is the one with the largest
  stable core; and a pinned layout that distorts the product is replaced by its own layout,
  turned the way the shared atoms point in the reference (orient mode, `chem.orient_to`).
  `test_norcarane_aligns_to_cyclohexene`, `test_orient_mode`.
- **Pinning every pair isn't always wrong.** Dropping that fallback outright turned the
  cyanohydrin alkoxide lopsided: acetone's O and methyls carry over to a tetrahedral center
  unchanged. It stays as a second try after the core, kept only if no sp atom bends, no bond
  strays > 15 % from the median and no acyclic 2- or 3-bond atom has a gap under 105°
  (`chem.crowded_atoms`, which is what the trigonal-from-tetrahedral cases fail).
- **Positions don't always carry over; orientation does.** The same pin-everything fallback is
  why the trichloromethyl anion, the tBu radical and nitronium needed `align: false`; they
  don't now. A pinned layout that bends an sp atom or stretches a bond (> 15 % off the median)
  also falls back to orient mode.
- **Not every workaround should go.** Perkin's tetrahedral intermediate, oriented to the
  alkoxide, turned the next intermediate with it and crossed its curved arrows; it keeps
  `align: false`. Check the downstream species, not just the one that changed.
- **A faithful orientation can still look lopsided.** The row-1 dichlorocarbene, oriented to
  the anion it came from, keeps one C–Cl vertical (the leaving Cl was the third arm); the snap
  only looks within 30° of the fitted angle, so it doesn't swing to the symmetric V.

## 2026-10-30 (catalytic cycles, Pd complexes)

- **CoordGen ignores a coordMap around metals.** Square-planar Pd came out with bonds 0.88 to
  1.13 × the median and 47–107° apart, and pinning didn't help. `chem._square_planar` lays out
  each ligand alone and puts it on a 90° arm (`@SP1`–`@SP3` choose cis / trans; chelates are
  left to CoordGen); `auto_rotation` turns a cross by quarter turns only. Inbox 2026-10-30.
- **ChemDraw centers a two-letter symbol between opposite bonds.** A Pd–P bond clipped by the
  "d" read as a dot. ChemDraw centers the whole symbol (Pd, Si) when a vertical or horizontal
  bond has another 165–195° from it (metals_x\*; the horizontal case from the user), and keeps
  the bonds 14.4 pt: lengthening them was wrong. `draw_mol.centered_label`. Inbox 2026-10-30.
- **Step labels need more room from each other than from structures.** At 4 pt two cycle labels
  side by side read as one line; `cycle.label_pair_clear` is one caption em.

## 2026-10-30 (inbox: overlaid alignment, phosphine labels, NH justification)

- **A pinned layout can be clean by every other test and still lay one group over another.**
  `chem.prepare` now rejects a pin that `overlaid_atoms` flags (atoms within
  `OVERLAID_PER_BOND` × median bond, or crossing bonds): 3-bromo-3-ethylpentane's core,
  pinned for its tolyl product, laid the tolyl across an ethyl; it is oriented instead. The Suzuki `trans` no longer needs
  `align: false` (the square-planar layout fixed that one). Inbox 2026-10-30.
- **rdAbbreviations misses a group attached by a dative bond.** `condense` searches a copy with
  dative bonds made single; the drawn bond stays dative. PPh₃ (metals_x\*) and PMe₃ (by analogy)
  are abbreviations now.
- **A label typed into a structure is `NodeType="Unspecified"`** with ChemDraw's expansion
  inside (metals_x\* PPh₃), not Fragment / Nickname; `measure_refs` reads it as a nickname. Only
  its right-justified form has the connection point on the bond axis (ChemDraw left one Left
  form's pointing up), so `cdxml_headers.py` takes that form turned 180°.
- **ChemDraw puts an NH's H above when both ring bonds leave downward** (proline, on re-saving
  our CDXML). Our rule is left / right only; left as is until a reference shows the rule
  (style-spec.md Open 27). Inbox 2026-10-30.
- **Abbreviating the Suzuki cycle's PMe3 changed its layout, not just its labels.** CoordGen lays
  the dummy atoms out differently: Pd(0)'s P–Pd–P bent to 120° (it had been linear only by
  CoordGen's choice), and II and III pinned to that bend lost their cross. Rule (user decision,
  2026-10-30): a two-coordinate d-block metal with two separate ligands is drawn straight
  (`_square_planar`, `_ARM_STEP`). Pinning ignores both the arms and `@SP`, so `prepare`
  rejects a pin that leaves a metal off its arms or in the wrong order (`off_arm_metals`), or
  that RDKit can't hold (`AlignmentError`: a ligand's P pinned as a cross). Without `@SP` the
  cross order is CoordGen's and came out cis: the example now writes `@SP2`.
- **Orient mode could find no rotation for a cross**: `auto_rotation(near=…)` tried turns within
  30° of the fit, but a cross allows only quarter turns. The window is 45° for a cross or a line.
- **RDKit reads a CDXML `Unspecified` nickname node as a bare C**, ChemDraw's own (metals_x\*
  PPh₃) included; it expands Fragment and Nickname nodes. The cycle round-trip test compares
  PMe₃ that way.

## 2026-10-30 (NH with H above or below, nh_x*)

- **ChemDraw's H-above rule is about the open direction, not the room beside N.** At 60°, 108°
  and 120° bond angles the switch is at the same place: H above / below within 15° of vertical,
  beside from 30°. A room-beside rule (the largest gap) fails on aziridine. `draw_mol.vertical_h`.
- **One sweep reference measured a second thing.** nh_x*'s 24 pyrrolidine turns put bonds 6°
  and 9° off the axes, which no earlier reference had: ChemDraw's bond ends there are up to 0.6 pt
  shorter than our clip. The user judged that a ChemDraw error, not to be copied (Open 28):
  a reference can be wrong where it misbehaves under rotation.
- **A CDXML H-above label keeps the text `NH`** with `LabelAlignment="Above"` and
  `LineStarts="2 4"` (Below: `"2 3"`), p on the first (H) line; copy these, don't derive them.

## 2026-11-01 (inbox: crowded ligand labels, clip-fit drift, triflate scheme)

- **The inbox's "reject a pin whose labels overlap" was the wrong fix.** Its case (oxadd pinned to
  a Pd(0) turned 90°) overlaps the same way in orient mode: a PMe₃ on a vertical bond is
  left-justified, so its text runs right into a phenyl beside Pd. `Drawer.flip_crowded_labels`
  now sets a terminal abbreviation on a bond within `ABBREV_FLIP_DEG` (15°) of vertical the other
  way (Me₃P) when that side is clear, as it already did for CH₃ (unmeasured).
  `tests/test_rules.py::test_crowded_abbreviation_flips_on_a_vertical_bond`.
- **`--fit-clip` drifted because newer references joined its default set**, not because the model
  changed: nh_x\* (Open 28), metals_x\* (Open 25) and one chair_x1.0 end cut at a crossing. Without
  them (`measure_refs.CLIP_FIT_EXCLUDE`) the 2026-10-27 parameters come back exactly (n=783). A
  refit with metals_x\* does not close Open 25.
- **A rejected pin reorients the whole product** (oop triflate scheme): the quaterphenyl triflate
  pinned to 5 would lay its new rings over 5's CF₃, so `overlaid_atoms` rejected it, rightly, and
  orient mode drew its triflate another way. Kept as is (user decision); an OTf label (Open 29)
  removes the collision there.
- **Consecutive arrows need drawn intermediates.** A repeated three-step sequence goes on one
  arrow with numbered `stages` (the ACS convention); not a missing feature (user decision).
- **The Read tool can refuse `<repo>` files** under `permissions.blockReadsOutsideWorkingDirectories`,
  through the project's symlink too. SKILL.md says to read them with `cat` / `sed`.

## 2026-11-05 (inbox: curved arrows from reagents over the reaction arrow)

- **Triaged from issues/inbox.md** (a use session's long proton-shuttle mechanism; reproduced with
  a Fischer esterification, tests/specs/fischer_over_x1.0.yaml, because the session's spec wasn't
  in the report). `crosses arrow-step-N` turned out to be two things.
- **A false alarm:** `check_mechanism` tested the reaction arrow's bounding box, as tall as the
  head along the whole shaft, so an arrow passing 1.7 pt from a thin tail counted as crossing,
  while the planner, on the real lines, saw no clash. The check now uses `layout.arrow_parts` too.
- **A real crossing, accepted** (user decision): with the reagent above the arrow and the target
  below the axis, the arrow has no other route. Flipping needs `align: false` on every later
  species and made the drawing worse; a reagent below the arrow was offered and declined. An arrow
  to or from a reagent over its own reaction arrow may now cross it. The planner still counts it
  as a clash, so it avoids the crossing when it can. Other arrows are still reported.
- **The bigger problem was the nucleophile** (user review): MeOH over the arrow attacked the carbonyl
  carbon by going over the top and down through C=O. The clean route, from the right between the
  O-H and the reaction arrow, needs curvature near 0.1, and `SOFTER` stopped at 0.25.
  `FLATTER` runs only when every other candidate clashes, so clean drawings don't change.
- **Passing the clash test isn't enough for a flat arc.** The first version grazed MeOH's methyl
  line at 0.12 pt and read as touching (seen only at 16 px/pt), so these arcs must keep
  margin_width from bonds and reaction arrows. It also took the top lone pair (`ranked` favors
  the bow side), starting the arrow above the O; with no real bow, they take the pair facing the target.

## 2026-11-05 (curved arrows set by their end directions)

- **An exit is a separate choice from a head's aim.** `solve_end` makes heads aim, but nothing
  controlled the exit: long arcs left their pair a median 31° off square, 13 of 33 by over 60°. A
  cubic set by both end directions fixes that where room allows, as a C or an S.
- **Clash-free isn't enough for a new shape.** The first pass ran S arrows through reaction plus signs:
  `clashes` doesn't check plus signs, and today's arcs only miss them because they bulge around. It
  also preferred near-straight lines, which don't read as curved arrows. Tangent arrows now avoid plus
  signs and bonds and must turn at least 35°. Arcs are still not checked against plus signs.
- **Estimates from a filter script run high.** The planning estimate was 19 of 22 bad exits fixable; the
  planner, with plus signs and the fishhook side rule, at first fixed 7 of 17 (the counts' bases differ too).
- **Replace only bad exits** (user review): making every long arrow tangent turned good SN2 and E2 arcs
  into flat-topped curves.
- **Clearance has to cover labels too** (user review, 2026-11-06): the first clearance check, on bonds only, let Perkin
  step 2 pass 0.33 pt from an H. Labels now get 2 × margin_width. Doubling it from bonds or plus signs as well
  added nothing there and lost the carbonyl addition S the user had just approved, so those keep 1 ×.
- **A square exit can point straight at an obstacle** (user review, 2026-11-06): benzene's and cyclohexene's normals aim at
  the plus sign, so those arrows fell back to arcs 65-74° off. Near-square exits (up to 30°) and longer handles
  (0.6) fix them and put Perkin step 3 on the bottom lone pair.
- **Longer handles need a limit.** Unchecked, they replaced fischer_over's reviewed flat arc with a loop around the
  carbonyl, and its accepted arrow crossing with a swing around the reaction arrow. Stroke length ÷ chord can't
  separate the first from Perkin step 3 (1.56 and 1.55), so clean flat arcs stay and a limit of 1.6 stops the second.
- **A printed `bow` must round-trip.** On a tangent arrow `bow` is the side it leaves toward, and a `bow`
  override steers the curve instead of forcing an arc, so `render.py`'s `bow` changes nothing when passed back.
- **A fixture must keep its chemistry right** (user review, 2026-11-06): to get an S fishhook I aimed a forming bond's arrows at
  `atom(2)`, and the arrows no longer showed the C-Br bond forming. The S was blocked by my own rule that meeting fishhooks stay Cs,
  which was stricter than sharing a side needs. With the rule relaxed (they land from the shared side, a C bows to it),
  `m3_radical_propagation` step 1 is an S with correct targets, and its exit improves from about 83° to about 30° off square.
- **ChemDraw keeps an S** (gate, phase 3, 2026-11-06, ChemDraw 26.1): re-saves of m3_carbonyl_addition and m3_radical_propagation
  return every CurvePoints value and ArrowheadHead unchanged, so a 2e⁻ S and a fishhook S export as they are. Drawn head tips are
  within 0.014 pt of ours.
- **A bracket's lip is not a style value** (new-style probe, 2026-11-06, ChemDraw 26.1): the drawn lip is 0.0726 x the bar's height at
  LipSize 60, in the references (resonance_x*: 55.17 -> 4.007, 44.14 -> 3.212, 33.11 -> 2.417) and in re-saves of our own files (m4_resonance
  53.59 -> 3.894, m4_nitration 44.62 -> 3.246). `bracket.lip_length` stays a default in proportion to the bond, and the probe doesn't measure it.
  ChemDraw otherwise redraws our CDXML's specimens as its own: on the gate re-saves the probe's methods give the committed x1.0 values
  (hash, wedge, signs, rings, HeadSize 1500 heads, equilibrium offsets, fishhooks).
- **Applying a style to a drawing** (probe at the x0.8 settings, 2026-11-06, ChemDraw 26.1): bonds, labels, arrows, dots and curved arrows all
  follow, and HeadSize 1500 stays on the arrow that has it. It drops the captions' bold and italics and re-places charge signs and radical
  dots, none of which the probe measures. It also rewrites every sign's box to 0.075 x LabelSize^2, circled ones included (4.8 at 8 pt), where
  a circled sign drawn fresh has 0.75 x LabelSize (6.0). Sizes follow the box alone: bars 0.6 + 4/9 x dx (exact over five boxes), rings 0.25 + 4/9 x dx
  (within 0.03 pt), so the ring at x0.8 is 2.39 in the probe and 2.89 drawn fresh. A generated preset takes the fresh size, from those rules.
- **At 10 pt two rules look like one** (presentation probe: LineWidth 2.16, LabelSize 18, bond 28.35, 2026-11-06, ChemDraw 26.1): applying the style left
  signs at box 24.3 (0.075 x 18²), lone pairs 13.3 and ChemDraw adding H's to O, Br and Cl (`BrH`). Redrawn with the tools they are 13.5 and 6.75
  (0.75 x and 0.375 x LabelSize). "Don't tidy the probe" had held at x0.8, where the error is small; it failed here, so signs and dots are now redrawn.
- **Fixed numbers fitted to LineWidth 0.6 hide as constants.** The sign rules' 0.6 and 0.25 are 1 x and 0.4 x LineWidth (bars 8.16, ring 6.864), which only a second line width
  could show. The same held for detection: `_small_bars` and the arrow searches had fixed windows in pt and found nothing at 2.16, and now grow with the file's settings.
  Also, dot radius is the radical's box / 9 on 7.5, 4.8 and 13.5 (0.833, 0.533, 1.5): the step between x1.0 and x0.8 comes from the box.
- **A curved arrow's head depends on the tool** (presentation style, 2026-11-07, ChemDraw 26.1): the arc tool writes an `<arrow>` with HeadSize 800,
  ArrowheadCenterSize 700, ArrowheadWidth 200 (17.2 x 4.4 half width x 15.1 at LineWidth 2.16; curved_arrows_presentation_x1.0); the Bézier tool writes a
  `<curve>` with no size and draws 8 x 2.5 x 6.75 x LineWidth (17.28 x 5.40 x 14.58, the probe's and mech_basic_x*'s 4.81 x 1.50 x 4.06). HeadSize,
  HeadCenterSize and HeadWidth on a `<curve>` are in the DTD but ChemDraw ignores them (user check of m3_sn2 and m3_radical_initiation with them set on one
  arrow each: every head the same). So a `<curve>` can't take the arc tool's narrower head.

## 2026-11-25 (polymers, polymer_x1.0)

- **The reference showed a different random copolymer than planned.** The plan put x and y under each
  unit; polymer_x1.0 has one ratio ("70:30") centered under the brackets. The reference wins (CLAUDE.md),
  so `ratio:` replaced per-unit labels.
- **ChemDraw's polymer brackets are "Multiple Group", not SRU**, with RepeatCount 1 and the subscript in a
  `parameterizedBracketLabel` objecttag marked Visible="no" that ChemDraw still draws. A "10" is both
  RepeatCount 10 and the label. Objecttag ids are 1 and 2 in every bracket, so the id-uniqueness check skips them.
- **A wavy bond is a node, not a bond style:** an ExternalConnectionPoint with ExternalConnectionType Wavy, the
  bond to it plain, the squiggle drawn across its end. RDKit reads that node back as a carbon.
- **"Stretch every crossing bond" was wrong.** In the reference only bonds whose bracket would otherwise hit the
  pendant are 2 x (28.8 at 15°, rise kept); the others stay 14.4 with the bracket at the midpoint. The rule
  is a clearance test (`min_gap_x`), with the by-eye gaps rounded (2.97 kept -> 2.5).
- **CoordGen's coordMap doesn't hold a zigzag** (it returned 1.0 Å bonds and moved the pins); RDKit's own
  depictor with `coordMap` holds it exactly at 1.5 Å. Pinning the backbone was what put PMMA's ester below
  the chain; CoordGen alone laid it along the chain, into the bracket.
- **A by-eye reference still has exact parts.** The lip (0.0726 x bar), the stretch (2.000 x), the wave
  (0.972 / 0.50 / 17.0) and the subscript size (0.75 x LabelSize) are ChemDraw's; only placements were rounded.
- **`*` is R to the electron bookkeeping.** Valence 0 left a chain end with a −1 formal charge after a
  fishhook step; `Model.charge` now gives `*` no charge.


## 2026-11-25: polymer pendants on the 30° grid

User review of the first m7 renders: RDKit's depictor round a pinned backbone (coordMap) gives the
pendants' esters skewed angles, and turning a branch rigidly (the upright rule) keeps them. Pendants
and end groups are now placed by rule (polymer._tree_layout: 120° zigzag, larger branch continuing,
fourth bond between parent and main, sp straight, rings rigid), with RDKit's layout only as the clash
fallback. Chain-end species (~~CH₂–CH(Ph)•) take the same layout, as the reference draws them, so a
propagation scheme's reactants hang their Ph down like the product's.


## 2026-11-25: a real probe measures fresh symbols, not the references'

The x0.6 probe (`reference_renders/probes/style_probe_x0.6.cdxml`, signs and dots deleted and redrawn
in ChemDraw) gave charge and electron boxes of 4.5 and dots 2.25 apart (r 0.5), i.e. 0.75 x LabelSize,
the size ChemDraw gives a symbol the user adds (style-spec.md §13.4). The committed acs1996_x0.6 copies
the references' symbols (m1_set_x0.6, mech_basic_x0.6, resonance_x0.6: 2.7 / 4.8 / 2.40), and
charges_lewis_x0.6 holds both sizes side by side, so the same settings don't fix a symbol's size. The
x0.8 probe matched only because its symbols were 4.8 (fresh ones would be 6.0). User decision: keep
the ACS presets as they are; `test_real_probe_hold_out` compares everything but the symbol sizes
(`FRESH_SYMBOL_KEYS`), and its rule checks still hold the fresh symbols to each other.


## 2026-11-25: CoordGen skews XMe₃; Si centered at any angle (inbox 2026-11-17)

In the Sonogashira cycle every Si(CH₃)₃ came out of CoordGen skewed: bond in at 210°, methyls at
330°, 60° and 120° (tBu the same). No two Si bonds were opposite, so `centered_label` didn't fire
and the S, not "Si", sat on the atom: the "i" hung about 1 pt to one side (3.4 pt in the
right-justified `transm`). User decisions: lay out every acyclic four-coordinate center with
three terminal heavy atoms as a chicken foot (`chem._chicken_feet`: 120° / 180° / 240° from the bond
in), and center a two-letter symbol whenever two of its bonds are 165–195° apart, at any
orientation (`CENTER_AXIS_DEG` dropped). Both unmeasured. Crosses (`_square_planar`'s metals, which
can have three terminal ligands too) and centers with a drawn H (isobutane, chloroform in the
mechanism examples) are left alone. The drawn-out H₂SO₄ in m4_nitration (an H atom on one O, so
S has three terminal O's and one bond in) became a chicken foot while the bisulfate beside it (four
terminal O's) kept CoordGen's cross: the user preferred the cross there and kept the rule, with a
per-species override (`chicken_foot: false`) set on that H₂SO₄ (examples, nitration_accepted).

## 2026-11-25: explicit atoms between polymer blocks; long end groups

Inbox (RAFT adduct Pm–S–C(Z)–S–Pn): the use session faked the S–C(Z)–S linker as a block labeled `x` and
dropped its brackets in a project script; block junctions then put `block_gap` between `]` and `[` on bonds
with no second bracket. Now `bracket: false` units take the end-group bracket rule. Two things were not
obvious:
- The adduct's junction bonds are still `crossing_stretch` x long: PMMA's ester ink reaches past the bond's
  midpoint, exactly as on homopolymer PMMA's right bond. Reviewing it, the user found every PMMA-type pair
  lopsided (2.74 pt from the ink at the midpoint bracket, `gap_x` 6.0 at the stretched one); the stretched
  side now takes the other bracket's gap (style-spec.md §17). Only a linker next to a unit whose ink clears the
  midpoint (polyethylene) keeps them at bond length (tests/test_polymer.py).
- Extending the backbone into an end group along the longest chain tied at C(q)(Me)(CO₂Me)–S–C(=S)Me: the
  ester and the S chain have the same length and branch size, and the ester won (first neighbor). The tie now
  goes away from a carbonyl carbon, so esters stay pendants as in PMMA. Known leftover: a C(=S)Z end two
  vertices after an ester whose OMe points toward the tail puts =S straight down beside the OMe label (the
  clash check sees atoms, not labels); `bond_lengths: {"13-14": 1.9}` on the S–C(=S) bond clears it (1.6
  still touches).

## 2026-11-25 (M5: round r2, skill bloat check)

Question: has a month of features (CDXML, Lewis, chairs, cycles, abbreviations, polymers) made the
skill harder to use? r1's six prompts plus nine new ones (one per new feature, three combinations:
`examples/benchmarks/prompts.yaml`), on a frozen HEAD 8f31bff. Validate runs / renders (r1 → r2):
synthesis 2/1 → 1/1, SN2 4/4 → 3/3, carbonyl 7/6 → 6/5, radical 3/3 → 5/5, nitration 7/4 → 6/4,
E2 4/3 → 16/5. New: lewis 1/1, chair 2/2, suzuki_cycle 2/2, polymers 1/1, protection 1/1,
polymerization 1/1, acetate_resonance 2/2, metf_sn2 3/2, e2_chair 7/6. All 15 delivered.

- **No sign of bloat in the simple cases.** The six old prompts held or improved, except E2
  (and e2_chair), where the agent fought an arrow that was drawn as intended (below).
- **Copied examples are weak tests.** synthesis, polymers, polymerization and suzuki_cycle are
  nearly copies of the SKILL.md / schema examples, which the agents said themselves. Future
  prompts should differ from every doc example.
- **The pass-through hook read as a defect** (e2, e2_chair, nitration). The C–H → C–C hook passes
  through the forming π bond on purpose (style-spec.md §4, user choice 2026-10-26), so the
  validator accepts it. Nothing in the use-session docs said so; workflow.md now does, with two
  more common mistakes the trials hit: choosing which H is mapped, and dropping the bracket H count.
- **`--crops` skipped specs without steps** (lewis, polymers, polymerization): only schemes and
  cycles got crops. Single species now get their atoms and polymer bracket corners
  (`render.species_crop_boxes`); `test_crops_cover_single_species`.
- **A silent cis/trans slip on a chair** (chair): the wrong SMILES stereo validated and drew.
  render.py now prints each chair's `axial: …; equatorial: …` (`chair.summary`);
  `test_render_prints_each_chairs_axial_and_equatorial_groups`.
- **"drawn and never used again" on reused species** (radical): a later use is a clone
  `name~k`, which the note didn't match. Fixed; `test_a_product_reused_by_name_on_a_later_row_is_not_noted`.
- Doc fixes: SKILL.md's override example now targets the arrow that needs it (SN2's C–Br arrow,
  index 1); the schema's chair example drops `start: 2`, which crowded E2's arrows.
- SKILL.md restructured: per-feature bullets became a Features table (feature, minimal key,
  schema section), so a new feature adds a row rather than a paragraph; feature combinations go in
  `references/feature-matrix.md` (probed 2026-11-25: nearly all pairs work; Lewis is refused
  everywhere but alone).
- Open, for the user (each changes approved renders or needs a design choice):
  - lone pairs differ between related structures: a product or second resonance contributor shows
    none on an atom whose lone pairs were drawn in the reactant (SN2's methanol O, acetate's =O,
    Br· after homolysis);
  - `abbreviate: [OTf]` fails on the free triflate anion; `[Tf]` draws ⁻:Ö–Tf;
  - cycle tails crowding a step label and each other aren't reported (suzuki_cycle);
  - a curved arrow 1 pt above the reaction arrow passes (carbonyl);
  - geometry messages name bonds by internal ids (`bond:3,5`), not map numbers (e2);
  - an aligned product may turn an acyclic CH₂–O bond (protection);
  - Lewis layouts on the square lattice (nitrate as a T) are by design, not reported as a limit.

## 2026-11-25 (M5: round r3, after the r2 fixes)

Same 15 prompts on the working tree with the r2 fixes and the restructured SKILL.md (Features
table, feature-matrix.md). Validate runs / renders (r2 → r3): synthesis 1/1 → 1/1, SN2 3/3 → 4/2,
E2 16/5 → 2/2, carbonyl 6/5 → 4/4, radical 5/5 → 6/6, nitration 6/4 → 1/1, lewis 1/1 → 2/2,
chair 2/2 → 1/1, suzuki_cycle 2/2 → 2/1, polymers 1/1 → 1/1, protection 1/1 → 1/1,
polymerization 1/1 → 1/1, acetate_resonance 2/2 → 2/2, metf_sn2 3/2 → 3/2, e2_chair 7/6 → 3/3.
Totals 57/41 → 34/30. All 15 delivered.

- **The pass-through note worked**: E2 and e2_chair stopped fighting the hook (16 → 2, 7 → 3
  validate runs). Nitration's 1/1 is partly copying: workflow.md works through that very request.
- **The chair summary worked**: the chair trial checked cis from `axial: O …` on its first run.
- **Agents found the Features table and feature-matrix.md** (chair, polymerization, metf_sn2 cite
  them); nothing was harder to find than in r2.
- Doc fixes from r3: `rotate` is counter-clockwise (SKILL.md; 2 trials guessed wrong), `flip_h` is
  allowed on Lewis species, and a merged heteroatom (the O of OTf) can be an arrow end.
- Still open (added to r2's list): SN2's C–Br arrow needs `bow: right` in every trial since r1 (the
  default changes an approved render); the omit note fires on a radical chain's regenerated Br·;
  `coefficients` invites italic `*n*`, but the measured ChemDraw style is roman; small cycle items
  (short Pd–Br stubs, an out tail near its arc's head); polystyrene's Br end bond crosses its
  bracket shallower than the left bond.

User decisions on the r2/r3 open items (2026-11-25): lone pairs stay per species (which pairs are
shown often changes along a long scheme, so no carrying over); SN2's C–Br arrow keeps its default
bow; a coefficient's letters are italic like the bracket subscript (ChemDraw's reference sets it
roman; the m7_scheme gallery case changes); the triflate anion and the smaller items went to issues/inbox.md.

## 2026-11-30 (scheme spacing: round ×1.0 values, scaled presets derived)

The scheme spacing defaults were each the 0.5 pt grid value nearest a by-eye ChemDraw placement
(13, 16, 6.5, 34.5, ...), and each scaled preset was rounded from its own measurement, so the
numbers were hard to reproduce. User decision: the user chooses round ×1.0 values and the other
presets get k × ×1.0 on the 0.5 pt grid (presentation_x1.0 too, via new_preset.py's ×1.969).
arrow_gap 13 → 10, plus_gap 16 → 10, number_gap 6.5 → 5, row_gap 34.5 → 25,
conditions_below_baseline 11.5 → 12.5; conditions_above_baseline stays 5.5 and multistep_indent 3.0.
The measured medians stay in the preset comments and style-spec.md §3 as provenance.

- **Equal visible conditions gaps**: the keys are baseline-based, so equal numbers give unequal
  gaps. Above: axis → baseline = shaft half-width 0.3 + G. Below: 0.3 + G + cap height (7.17 at
  10 pt Helvetica). With G ≈ 5: 5.5 / 12.5, visible 5.2 / 5.03 (was 5.2 / 4.03 with 11.5).
- **A '+' that fishhooks meet at keeps the wide gap** (`scheme.meeting_plus_gap`, 16 / 13 / 9.5).
  At plus_gap 10 the Br· electron of m3_radical_propagation sat 7.5 pt from the '+' ink, and the
  head alone is 4.1–4.8 pt: no S fits (the best bent at ~1 pt radius), and the planner fell back
  to a loop. Aiming the head at the '+' center instead of past its corner didn't make room.
  The S returns at 16 and stays an S only from there; the gap applies only where a fishhook's
  between(a, b) spans the '+'.

## 2026-11-30 (cycle tails: join spacing, inbox r2/r3 suzuki_cycle)

- **`_tail_clash` didn't compare joins.** In r2's transmetalation step the "base" tail clashed
  at its default join, and a retry put it at 0.52 of the arc, 8.3 pt from the leaving tail's join:
  the two tails met the arc at nearly one point, and nothing was reported. New key
  `cycle.tail_join_clear` (12.0 at ×1.0, half of `tail_room`; user decision): two joins on one
  step closer than this along the arc, or an entering join downstream of a leaving one, count as a
  clash, so the retries avoid them (r2 now: leaving tail at 0.66, 14.6 pt from "base"). The closest
  joins in the gallery were 14.7 pt apart, so it didn't change.
- **A tail near a step label is bounded by `label_gap`, not `label_clear`.** r2's boronic tail is
  6.2 pt from "transmetalation", its default spacing: a label's ink sits at least `label_gap`
  (6 pt) inside the circle and the tail is outside it. User decision: keep `label_clear` 4 pt.
- **A leaving tail's head near its arc's head is by design.** r3's biaryl tail head is 32.6 pt
  from the reductive-elimination arc's head; the approved Suzuki gallery case has 32.3 pt and the
  enamine cases 21–24 pt. Discarded.
- **`_TRIES`'s join shift moved toward the arc's middle first**, not away as its comment said
  (`away_mid * dj` with dj = −0.06 first). Fixed: dj is positive away from the middle and the
  tries go 0, +0.06, −0.06, +0.12, −0.12. The last one (toward) is new: r2's "base" tail
  is only clear at 0.12 toward the middle (0.52), which the old order reached by accident.

## 2026-11-30 (inbox: omit note on radical carriers)

- **The omit note skips radical products.** r2/r3 radical bromination got `br_c is drawn and
  never used again; omit it` for the Br· regenerated in propagation (and r3 for initiation's
  second Br·). In a chain mechanism the carrier is the point. `validate.notes` now skips a
  product with any unpaired electron. Not the inbox's alternative "matches a species consumed
  earlier": that would also silence the note on a regenerated catalyst (nitration's
  `sulfuric_2`), which a chemist does omit.

## 2026-11-30 (inbox: short Pd–Br / Pd–PMe₃ bonds, r3 suzuki_cycle)

- **The short stubs between two labels are ChemDraw's own.** r3's II and III have a vertical
  Pd–Br and Pd–PMe₃ of 4.12 pt drawn (bond 14.4; ends 5.11 below Pd, 5.17 above P / Br) and
  horizontal Me₃P–Pd–PMe₃ of 3.04 / 3.24 pt. ligands_x1.0 draws the same crosses (filled bond
  rectangles in its SVG): Me₃P–Pd 2.99, Pd–PMe₃ 3.18, Pd up to PMe₃ 3.98, Pd down to PMe₃ or Br
  3.81 (`compare.py ligands_x1.0`: Pd down 5.353, Br / P above 5.239). ChemDraw keeps the bond
  length and lets both clips eat it; ours is within 0.06 pt horizontally and 0.31 pt *longer*
  down from Pd (Open 25). No layout change: lengthening bonds between two labels would depart
  from the reference. Discarded as by design.

## 2026-11-30 (inbox: polymer end bond at 15°, r3 polymers)

- **A stretched crossing bond at about 15° is by design.** r3 drew PS with NC–CMe₂ and Br ends
  (`N#CC(C)(C)*`, `*CC(*)c1ccccc1`, `Br*`) and found the CH–Br bond across ']' shallower (~15°)
  than the 30° zigzag bond across '['. polymer_x1.0 draws the same molecule the same way: left
  crossing bond 1.0 x at 30°, right 1.999 x at 15.0° (`measure_refs.py --polymer`; all 8
  stretched bonds in the reference are 2 x at ±15°). The phenyl leaves no room at the midpoint, so
  the bond doubles and its slope halves. Discarded; `test_crossing_bonds_kept_or_stretched_as_polymer_x1_0`
  now also runs on `ps_ends` (the r3 spec, in m7_polymers_x1.0).
- **Ours is 14.5°, not 15.0°.** We keep the zigzag's rise (L/2 over 2L: asin 0.25); ChemDraw's
  bonds are at 15.0° (to 0.1°), 0.25 pt more rise at the far end, likely the 15° angle snap when
  the user drew them. Left as it is (the backbone stays level after the bracket); style-spec.md §17
  now gives both angles instead of "rise kept (15°)".

## 2026-11-30 (inbox: two-step cycles)

- **A cycle can have two steps.** A chemically fueled activation / deactivation cycle (acid →
  anhydride with EDC, back with H₂O) failed the schema's `min_length=3`. Nothing in `cycle.py`
  needed three: with two, the species sit at 12 and 6 o'clock (each box is symmetric about the
  vertical, so the equal-free-arc solve puts the second at exactly −90°), the two arcs run down
  either side (each under 180°, so the CDXML arc tool stays ≤ 180), and tails, labels and the
  CDXML `<step>`s work unchanged. `cycle.steps` now takes ≥ 2; `examples/m6/m6_fueled_cycle_x1.0.yaml`
  is a new m6 example and gallery case (no center text: the user found "fuel" there odd, as no
  fuel enters at the center; `test_two_step_cycle` adds one to test the label gap).
- **Labels keep `label_pair_clear` from the center text, not `label_clear`.** With two steps both
  labels sit level with the center text: "deactivation fuel activation" at 4 pt gaps read as one
  line, the same reason `label_pair_clear` was raised to one caption em (2026-10-30). Text beside
  text now gets `label_pair_clear`; the gallery's centers were already 22 pt or more from a label,
  so nothing there moved.
- **A dotted SMILES species stacks its fragments.** The inbox's `acids: CC(=O)O.CC(=O)O` drew
  two acetic acids one above the other at 12 o'clock; that is the species layout, not the cycle.
  Left as is; one acid as the species reads better (the example does that).

## 2026-11-30 (inbox: curved arrow skimming a reaction arrow)

- **"Doesn't cross" isn't "clear".** r2 carbonyl_addition's step 2 arrow (alkoxide lone pair to
  the H of water over the arrow) bowed right and passed 0.05 pt of ink above the reaction arrow's
  tail. Both the planner's `clashes` and `check_mechanism` only tested for touching, and the
  validator's over-reagent exemption (2026-11-05) would have passed a crossing anyway. Reproduced
  as tests/specs/cyanohydrin_over_x1.0.yaml.
- **Reaction and resonance arrows now keep margin_width** (the measured MarginWidth, the clearance
  `stroke_clear` already used for FLATTER arcs). `layout.arrow_parts` marks its Parts
  `reaction_arrow`; `clashes` counts a stroke or head within margin_width of their lines as a
  clash, so the planner takes the other bow (here: left, 16.6 pt clear). `check_mechanism`
  reports `passes N pt from arrow-step-K` for a near miss, over-reagent arrows included: the
  exemption covers a real crossing (a target below the axis), not a skim.
- **fischer_over's forced step-4 arc** (the box-vs-lines test) passed 1.33 pt from the tail;
  the planner now flips it. The test rebuilds the old arc with the near-miss off and checks
  it is reported as a pass, not a crossing. No gallery case or M5 r2/r3 spec changed.

## 2026-11-30 (inbox: aligned product turned CH₂–O, r2/r3 protection)

- **An abbreviation kept its attachment atom out of the alignment.** Diol `1`'s CH₂–OH pointed
  up-right; the silyl ether `2`, pinned to it, drew CH₂–OTBS straight down. `compose` makes O–TBS
  one labeled atom, the MCS keys labels apart from elements, so the OH's O and the OTBS label
  were never matched and CoordGen placed the label afresh. `chem.correspondence` now pairs a
  terminal atom left off a matched atom with the other side's terminal atom when one of them is a
  label attached through that element (O ↔ OTBS, O ↔ OTf, OTBS ↔ OTf), one candidate per side.
- **A terminal atom that gains or loses neighbors keeps its place.** Written out (no
  `abbreviate`), the O goes from 1 to 2 neighbors and `stable_core` dropped it, with the same
  result. `chem.terminal_extension` adds matched atoms that are terminal on either side and
  bonded to the core; `prepare` pins that first and falls back to the plain core if a check fails.
  `test_aligned_product_keeps_acyclic_ch2_o` (both forms).
- Gallery: no visible change; nine PNGs differ by ≤ 37 pixels (under the test's threshold) and
  four CDXML snapshots by 0.01 pt roundings (m2_equilibrium_x1.0, m3_carbonyl_addition_x1.0,
  m3_proton_transfer_x1.0, m4_nitration_x1.0), all from `terminal_extension` (with it off they
  match): there CoordGen had already put the newly pinned terminal atoms where the reference has them.

## 2026-11-30 (inbox: nitrate as a T on the Lewis lattice, r3 lewis; tabled)

- **Tabled by the user** as part of a broader effort to widen the geometries Lewis structures can
  take. Findings for then: the square lattice was a user choice (2026-10-26), and the approved
  charges_lewis_x* reference has the T-nitrate twice. A 120° AX3 rule took about 40 lines in
  `chem.lewis_layout`: lone pairs, shared dots, charges and CDXML already handle any angle. It
  reads clearly better in the lines form, but in the dot form the shared pairs on 30° bonds
  become rhombus clusters. Open questions: whether ChemDraw keeps a diagonal two-dot `LonePair`
  (needs a phase-4b re-save), `lewis_facing`'s exact-step test, and bent AX2E centers (nitrite,
  ozone, SO₂), which are drawn straight today.

## 2026-12-01 (Lewis geometries beyond the square lattice; resolves the 2026-11-30 item)

- **VSEPR shapes, chosen from electron domains** (bonds + lone pairs + 1 for any unpaired
  electrons, from `chem.nonbonding`, so a singlet carbene's pair counts once), are the default
  (`lewis: {geometry: vsepr}`); `geometry: lattice` is the earlier layout, kept bit for bit, and
  the approved charges_lewis_x* draft pins it. Every direction stays on a 30° grid, so `rotate`
  in multiples of 90 and the flips keep it there.
- **Fit the shape to the drawn bonds, not the layout's record.** draw_mol finds the lone-pair
  directions by fitting the shape's bond domains to the atom's actual bond directions (12 turns ×
  mirror). Orientation changes after layout then need no bookkeeping.
- **Root orientation is a look, not geometry.** Turning the root only turns the whole molecule
  (no change in cost), so only the template's own orientation is tried; permutations cover the
  rest. The template orientation decides the look: a trigonal root's multiple bond up (user
  2026-12-01: formaldehyde's C=O), but a trigonal atom with a pair (flat ammonia) keeps its first
  bond right, as approved.
- **Narrow labels crowd 60° pairs.** I₃⁻'s equatorial pairs at 30° and 330° on the thin "I" came
  out 1.6 pt apart (check wants `dot_spacing`, 3.75): clashing sets now move out together.
- **Outer pairs turn with an off-axis bond** (user choice B over fixed sides from renders): with
  fixed sides, F's 60° apart round SF₆ / XeF₄ face each other's pairs.
- **The charge turns with the pairs** (user review 2026-12-01): a lattice corner is really "between
  two domains", so off the lattice the sign takes that bisector, preferring the outside of the
  structure (away from the atom's bonds; user: nitrate's O⁻ between the pairs farther from N), then
  up, then right. A sign beside the label needs its distance measured on its ink, not its center:
  the center-distance rule left a bar 15° off horizontal crowding the O.
- **Follow-up:** interhalogens (ClF₃, BrF₅, IF₇) fail RDKit's valence check before layout; they
  need a valence override to draw (shapes already allow 5- and 6-domain centers with 2 pairs).

## 2026-12-01 (layout edits: flip_about and wedge_on)

- **The 2026-10-27 `flip_ring` candidate shipped as `flip_about: ["m-n"]`.** It names a bond, not a
  ring, so it also turns over an acyclic side group; the smaller side of the (acyclic) bond moves.
- **Local edits run on the RDKit mol, before to_molecule** (chem.prepare), not on the drawn
  Molecule as `bond_lengths` does: a product aligned to a flipped reactant then takes the flipped
  positions (done on the drawing, the ring flipped back across the arrow), and wedges are worked
  out again from the chiral tags, so a mirrored part can't carry a wrong wedge. A molfile's stored
  wedges become chiral tags first (`_wedges_to_tags`).
- **`wedge_on: ["c-n"]` picks the wedged bond** (inbox 2026-12-01, penicillin thiazolidine: ring
  C2's mark on the ring C2–NH bond). The spec never states wedge or hash: RDKit judges it (both
  tried; the one whose rebuilt stereo gives the same canonical SMILES wins). The other centers'
  marks must stay in place while judging, or a pair of related centers (cis / trans ring
  substituents) is undefined and neither kind matches.

## 2026-12-01 (inbox: cycle start position, several species at one position)

- **`cycle.start_at`** (top | left | bottom | right | degrees counter-clockwise from 3 o'clock)
  replaces a use session's patch of `solve_thetas` (θ0 was hard-coded at 90°). Default top, so
  every existing cycle is unchanged.
- **A list in a cycle step's `from` / `to`** puts several species at one position with "+"
  between (EDC-fueled anhydride: two different acids). Replaces the molfile workaround (two
  acids in one molfile with an unbonded stand-in atom labeled "+" via top-level `labels:`), so
  two sub-requests are dropped: a molfile alias naming a text abbreviation stays refused, and a
  disconnected SMILES gets no vertical stacking (write the pieces as separate species in a list).
- **Row or column by position**: a row (the scheme's plus rule) nearer 12 / 6 o'clock, a column
  nearer 3 / 9, judged at the equal-box angles (θ0 + 2πk/n) so the choice doesn't feed back into
  the solver. The user had asked for the acids stacked at 9 o'clock. On review the user also wanted
  a row there as an option: `cycle.stack: auto | row | column` (one setting for every list position).
- **`cycle.clear` stays 9** (user decision 2026-12-01). The use session raised the gap between
  facing species to 50 pt so the anhydride didn't read as part of the "acid + acid" row; with a
  real "+" position the row reads as one unit. Revisit if it comes back.
- **Alignment**: a species after a list position aligns to the best match among its species
  (`reference_for` gives "a|b", as for a scheme product with several reactants).

## 2026-12-02 (C3: hypervalent halogens in Lewis structures; resolves the 2026-12-01 follow-up)

- **RDKit allows Cl and Br one bond (I 1/3/5), and its periodic table can't be changed from
  Python.** A Lewis SMILES that fails sanitisation now gets a second try (`chem._sanitize_hypervalent`):
  halogen centers with more than one bond and a closed shell (7 − charge − bond orders even, ≥ 0)
  become dummy atoms on a copy, which is checked strictly (so a 5-valent C still fails), then the
  real mol is sanitised without the properties step. Only `lewis:` species take this path; a
  drawn ClF₃ still fails, so a typo like `CCl(C)C` is never silently accepted.
- **IF₇ needed a 7-domain shape.** No 30° grid holds seven directions 60° apart (and the layout
  rejects atoms nearer than 0.6 bond lengths, so 30° neighbors are out): `pbp` spreads them
  evenly, 360/7° apart, the first up. A 2D drawing can't tell axial from equatorial; wedges were
  left out to keep it simple.
- **ICl₄⁻'s sign landed on its top pair** at x1.0: the first bisector (60°, between the pair and
  the bond at 30°) only slides the sign along the pair as it moves out. A sign whose ink still
  touches a dot now searches every bisector (it goes right, between the two right bonds).

## 2026-12-03 (style probes with the Phase C specimens)

- **A fit over a handful of lines can pick the wrong rule family.** ts_x1.0's five dashed lines gave "the
  odd count whose segment is nearest t" with t in 3.42–4.13, and its interval formula mixed up segment
  space and count space. The probe's sweep (C···C at 0.5–2.5 x the bond in 0.1 steps) rules out every
  segment rule; the count is the odd number nearest span / t, t = 1.3 x HashSpacing, at four styles.
  A sweep across lengths settles in one save what scattered specimens can't.
- **Dashes look like charge bars.** A dash is a short filled bar as thin as a minus; the probe's charge
  search took nine of the centered partial doubles' dashes for minus signs (bar length 3.2 instead of
  3.93). `chemdraw_refs.core.assign` now claims every dashed bond's ink first, off-axis lines included.
- **Measurement windows fitted to LineWidth 0.6 fail at 2.16** (the TS and retro summaries found no
  dashes, chevron or mark bars at presentation): scale them with the line width, as `_line_scale` does.
- **Stroke widths in ChemDraw's SVG aren't only the settings.** The probe's ⇒ chevron and cross bars come
  out 0.40 / 0.566 where arrows_retro_x1.0 (same settings and attributes) has 0.45 / 0.636; the files
  differ only in Magnification (250 vs 666). Sizes along and across the arrow are unaffected. Keep
  references saved at high zoom for stroke widths. (Not pursued: hundredths of a point, user decision 2026-12-03.)
- **Not every ChemDraw difference is a rule.** The centered partial double's dashed side looked like an
  open measurement; the user confirmed it is the drawer's choice in ChemDraw (either side, or centered).
  Ask whether a variation is a rule or a preference before asking for more references.
- **A hydrogen bond places a double bond but isn't a substituent for the label.** m1_hbond's acceptor O
  moved 1.3 pt in ChemDraw: the C=O became a side double because of the H-bond ring, and the O, terminal
  apart from the H-bond, centered between the lines as acetaldehyde's does. Matching it was one line in
  our terminal-label rule, but the user preferred the O on its atom (2026-12-03): where ChemDraw re-lays
  something on opening, our SVG may keep the better-looking form. Show the before/after first.

## 2026-12-03 (inbox: show_h for stereocenter H's)

- **`show_h: [ids]` adds an atom's implicit H's with Chem.AddHs(onlyOnAtoms)** after parsing (every
  path: chem.show_hs from spec._parsed, from_smiles, from_molfile), so the chirality is RDKit's and
  not a hand-edited SMILES's: moving the H of `[C@@H:2]` past ring-closure digits changes the neighbor
  order, and a wrong @ / @@ inverts the center with the same formula. A use session had fallen back
  to ad-hoc RDKit in `python -c` (a permission prompt).
- **WedgeMolBonds already prefers the new C–H bond** for the center's mark, so `show_h` needs no
  `wedge_on`; the H's stay unmapped (a mapped H, written by hand, is still the way to name one).

## 2026-12-04 (M5: round r4, on 1.0.0rc1)

Release plan D2. The 15 r3 prompts plus six new ones (retro_salt, no_reaction, ts_proton, heck_cycle,
imidazole_cycle, inversion: salts, `wedge_on`, cycle `start_at` and list positions, ⇒ / no-reaction
arrows, highlighting, transition states), on a frozen c99de78. Validate runs / renders (r3 → r4):
synthesis 1/1 → 2/2, SN2 4/2 → 3/2, E2 2/2 → 2/2, carbonyl 4/4 → 4/2, radical 6/6 → 4/4, nitration
1/1 → 1/1, lewis 2/2 → 1/1, chair 1/1 → 3/3, suzuki_cycle 2/1 → 1/1, polymers 1/1 → 1/1, protection
1/1 → 2/1, polymerization 1/1 → 1/1, acetate_resonance 2/2 → 2/2, metf_sn2 3/2 → 2/2, e2_chair 3/3 → 3/1.
Totals 34/30 → 32/26. New: retro_salt 1/1, no_reaction 4/3, ts_proton 4/4, heck_cycle 2/2,
imidazole_cycle 2/2, inversion 2/2. All 21 delivered.

- **Two bugs found and fixed before or during the round.** Writing retro_salt's reference: `salt: {atom: n}`
  on procaine's chain N drew R₂N·HCl across a bond, and validate passed it (now an error,
  `tests/broken/salt_atom_bond_blocks.yaml`; replaced in D4 by the ion pair, below). carbonyl_addition: an arrow on a map an unmapped rough
  intermediate lacks was a `KeyError` traceback in `electrons.check_step`
  (`tests/broken/arrow_map_missing_from_unmapped_reactant.yaml`).
- **The new features were found and used from the docs alone**: every new prompt delivered in ≤ 4 / 4;
  retro_salt read the new salt rule and used the whole-structure form at once.
- Copying still inflates nitration, polymers and polymerization (agents say so).
- Inbox items and their triage (D4, the user's decisions on the review renders):
  - **Fixed** (each with a regression test; commits fb6d989, e03ae1c):
    - A highlighted metal's explicit hydride stays black: an explicit H on a metal is a ligand.
    - A reactant whose arrow atoms face away from its partner is mirrored on its own (metf_sn2, e2
      arched over the whole species); any `orientation` turns it off. "It will almost always be better
      to orient the group that needs to interact with the arrow towards it."
    - A stereocentre's mark goes on its acyclic bond to a heteroatom (inversion); ChemDraw's m1_set
      reference does the same for alanine.
    - A small product whose one end group changed (EtBr → EtN₃, no_reaction) aligns with the new group
      in the old one's place; it was drawn mirrored.
    - imidazole_cycle: the ester enters on an `in:` tail, as the phenolate and acetic acid leave; the
      reference spec and prompt were wrong, not the layout.
    - `salt: {atom}` on an N with no free end: the user wants the salt at the protonated site wherever
      possible, and "HCl·" beside procaine read as bonded to the ethyl end. A hydrohalide is drawn as
      its ion pair (NH⁺ with the H in the open gap, a free Cl⁻ beside it), as it is drawn by hand. Other
      salts go beside the structure on the N's side.
    - The radical-step "omit it" note no longer fires on HBr (a chain step's product is the point).
  - **Declined:** auto-orienting a ring vertically to avoid a wrap. Not an easy fix, and a row that
    starts with an arrow reads as a continuation.
  - **Discarded:** e2_chair's hooked arrow (good enough, and easy to tweak); TS dashes reading as minus
    signs (not a concern; the default keeps the carboxylate aligned); lone pairs per species, the SN2
    bow, the suzuki base question (agent preferences, no wrong drawing).

## 2026-12-04 (D3: install-path trials, chat zip and plugin, 1.0.0rc1)

retro_salt, heck_cycle and inversion, each run by a fresh agent through the claude.ai chat zip and
through the plugin (`claude --plugin-dir build/plugin/…` in an empty project). All six delivered on
the first render with no validate problems; the outputs are in `issues/d3/` (local).

- Both retro_salt agents wrote `salt: {atom: 1, text: HCl}` on procaine's N and got the new ion pair
  (NH⁺ with a free Cl⁻); the chat agent explained the CDXML form from the schema text.
- Both inversion agents got the stereo right ((R) → (R) → (S)) and the new default marks on C–O / C–N.
- heck_cycle: Pd blue in every complex, the hydride H black (the ligand rule), tails for PhI, the
  acrylate, the product and Et₃N / Et₃NH⁺ I⁻. The chat agent drew the acrylate and product as structures.
- Chat friction, all reported in the replies' notes for the author: the Helvetica fallback warning
  (expected in chat; discarded), a one-line long cycle label and a vertical Pd–I bond that reads as
  two strokes. Neither drew wrong; both went to release-1.0.md "After 1.0". No plugin inbox entries.

## 2026-12-07 (inbox triage: penicillin amine, wedge_on and show_h)

From sheehan_penicillin_v (`struct_svg_gen`), the amine with CO2t-Bu abbreviated:

- **Fixed:** `wedge_on: ["2-4", "3-5"]` was refused as "atom 2 is not a stereocenter". With the label,
  RDKit's default marks for both centers sat on exactly the two named bonds, and `_wedge_on` dropped
  every mark on a named bond before judging, so each center was judged with the other unmarked and
  neither could match the SMILES. A center waiting its turn now keeps its old mark; a real
  stereocenter that still fails gets its own message. Tests: `test_wedge_on_the_bonds_that_already_carry_the_marks`,
  `test_wedge_on_penicillin_amine_with_its_ester_abbreviated`.
- **Hint, no layout change (user decision):** `show_h: [2, 3]` put ring C2's H on C3's CO2t-Bu label.
  CoordGen puts the H on the bisector of C2's one free gap (C3 at 204°, NH at 12°), and the label hangs
  in that gap; turning the H toward the NH clears the ester but crowds the NH label, so no spot is
  clean. validate already flagged the overlap (since a0cdb7b); a clash of a drawn H now adds
  "leave it out of show_h; the center's wedge or hash already shows its stereo". Test:
  `tests/broken/show_h_on_label.yaml`.

## 2026-12-07 (inbox triage: bridged cages, front on a molfile)

From reserpine_woodward_retro (`struct_svg_gen`), reserpic acid lactone:

- **Bridged ring systems from SMILES: hint, no layout (user decision).** CoordGen drew the
  bicyclo[3.2.1] lactone flat inside ring E with the OMe on ring bonds; RDKit's own depictor and
  both ring-template modes do no better. Of eight cages, norbornane, bicyclo[2.2.2]octane,
  quinuclidine and adamantane come out fine; camphor (C1 on C3), cocaine (a stub N–C), morphine
  (atoms overlaid, bonds crossing) and the lactone fail validate. A SMILES species with a bridged
  system (`chem.bridged_atoms`: two SSSR rings sharing ≥ 3 atoms) and any geometry problem other
  than a crossing now gets a line saying to draw it as a molfile, the bridge in perspective, with
  `front:`. A crossing alone doesn't count: adamantane's is CoordGen's perspective drawing. A
  bridged layout of our own went to release-1.0.md "After 1.0". Tests: `tests/test_bridged.py`,
  `tests/broken/bridged_smiles_cage.yaml`.
- **`front:` takes atom ids.** The molfile the use session drew (bridge across the hashed C17–OMe
  bond, as the user asked) failed validate with "bonds 30 and 33 cross", and `front:` resolved only
  map numbers, which a hand-written molfile lacks, so the crossing couldn't be accepted. `front`
  now resolves map number, else 1-based index (as `show_h` and labels do), and the crossing message
  names both bonds' atoms and the `front:` entry. Tests: `tests/specs/reserpine_lactone_x0.8.yaml`
  (the session's molfile), `tests/broken/bonds_cross_front_hint.yaml`.

## 2026-12-07 (inbox triage: show_h on a pinned ring fusion)

From reserpine_woodward_retro (`struct_svg_gen`), the cis-decalin enone with `show_h: [15, 20]`:

- **Fixed:** the enone on its own (CoordGen) draws both fusion H's outside, and so do most
  references it aligns to; the use session's scheme wasn't kept, so the bug was reproduced by
  searching references. Aligned to a quinone Diels–Alder adduct (`O=C1C=C[C@@H:20]2CC=CC[C@@H:15]2C1=O`),
  pin mode holds the fusion atoms' ring bonds and CoordGen puts their new H's inside the rings;
  validate said OK. After a pinned alignment, `chem._outward_hs` moves a terminal H that lies inside
  a ring through its own atom to the widest gap between the atom's other bonds that isn't inside one
  of its rings (wedges are worked out afterwards, so the stereo holds). Only the pin path needed it:
  CoordGen's own layouts already put the H outside. Test: `test_show_h_on_a_pinned_ring_fusion_points_out`.

## 2026-12-09 (inbox triage: stub P–Pd bond on a σ-allyl Pd cation)

From tsuji_trost_cycle (`struct_svg_gen`), `[*:1]/C=C/C[Pd+](<-PPh3)<-PPh3`:

- **Fixed:** auto rotation ranks turns by bond angles only (chem.auto_rotation) and knows nothing of
  label widths, so its first choice put a PPh₃ 30° below a "Pd⁺" and left 0.71 pt of the 14.4 pt
  bond. Now `chem.auto_rotations` lists every turn in that order, and with a `stubs` callback
  (`spec.stub_counter`: builds the drawn molecule and counts `Drawer.stub_bonds`) the first turn
  drawing no stub wins, else the one with fewest (the first turn usually passes, so the callback
  runs once per species). The same applies to orient_to's turns
  within 30° of the fit. In the cycle the cation was pinned to the square-planar Pd(II) and drew a
  1.24 pt stub; a pinned layout with a stub now gives way to orient mode when that draws none,
  else it stays pinned. An explicit `rotate` is untouched (validate still reports it), so
  `tests/broken/bond_clipped_to_stub.yaml` now gives `rotate: 0`. No gallery case changed.
  Test: `tests/test_stub_rotation.py`.


## 2026-12-09 (pre-1.1 refactor on dev-1.1: golden baseline, stages 1–2)

- **Golden baseline.** The gallery's pixel tolerance is too loose for a refactor that should change
  nothing, so `scripts/golden.py` writes every spec's SVG, CDXML and validate.py output, every
  reference render and every cdxml_gate phase to `build/golden/<label>/` and compares them byte for
  byte. Two runs on one commit are identical, so any difference is real. In the sandbox,
  `ProcessPoolExecutor` fails on its `sysconf` check; `multiprocessing.Pool` works.
- **Stage 1 (geometry vocabulary).** The duplicates were replaced only where the arithmetic is the
  same operation for operation: `a + (-b)` equals `a - b` and `math.radians(-d)` equals
  `-math.radians(d)` in IEEE, so `ts.rotate_about(p, d, c)` is `geometry.rotate(p, -d, c)` and
  `spec._box_gap`'s `sqrt(dx² + dy²)` could become `math.hypot`. The golden check stayed
  identical. Inline `atan2` calls were replaced by `direction_deg` only where the expression was
  already `degrees(atan2(-(q.y - p.y), q.x - p.x))`. The ones in radians (sort keys) stay, because
  `degrees` can merge two keys that differ.
- The two flood fills are not the same walk: `chem.side_of` (RDKit) blocks only the bond's own
  edge, so in a ring it reaches `other`, while `chem.molecule_side_of` never enters `block`. Both
  are kept, each with its docstring.
- **Stage 2 (module boundaries).** A local closure in `layout._place` was already called `plus`,
  so importing `row.plus` by name shadowed it and broke every scheme. Layout now uses
  `row_rules.plus`. A cycle build no longer imports layout, mechanism or electrons:
  `check_labels` lives in `label_checks.py`, the obstacle extraction in `parts.py`, and
  `check_cycle` moved to `geometry_checks`. `tests/test_module_boundaries.py` fails when a module
  imports another module's `_name`. Method-level private access (`sign._layout`,
  `d._charge_ink_gap`) is outside what its AST walk sees, so those were made public by hand.
- `chat_skill.py --check` builds from git's file list, so a new module fails every example until
  it is `git add`ed.
- **Stage 3 (species.py).** The schema's `_formulas` validator parses species (`formula_mols`),
  so parsing stays in `spec.py` (`parse_species`, `parsed_species`, `mark_*`). Moving it would
  make `spec` and `species` import each other. `species.py` holds what follows parsing: layout,
  alignment and the display decorators, which now run from one ordered `DISPLAY_STEPS` table
  instead of a nested call. Each step takes `(spec, name, mol)`; `relabel` and `with_front` were
  given that signature. The ion pair's placement search is `draw_mol.ion_spot`, beside
  `salt_blocked`; `species.ion_pair` only builds the N–H and the X⁻.
- **Stage 4 (Drawer split).** Charges and dots became mixins (`charges.ChargePlacement`,
  `dots.DotPlacement`) rather than separate objects, because the tests and checks call their
  methods on a `Drawer` (`d.charge_center`, `d.dot_sets`, `d._ranked_charge_spot`). Code was cut
  as whole line ranges by a script, so no expression changed. One shared rule each:
  `geometry.angular_gaps` and `Drawer.bond_angles` (three copies of the gap scan),
  `BondGeometry.hbond_line` (two copies of the hydrogen-bond stroke).
  The `polymer`↔`draw_mol` cycle went away only once polymer's drawing helpers
  (`draw_marks`, `wavy_ends`, `bracket_lip`, `subscript_line`, `ratio_line`, `label_runs`, now
  `subscript_runs`) moved into `decorations.py`. With them left in `polymer`,
  `draw_mol → decorations → polymer → draw_mol` would still be a cycle.
  `Drawer.drawing(name)` returns a `Drawing` (group, decorations, colour joins), and
  `Drawer.draw(name)` stays as its group. `cdxml_writer` draws each species once more, in
  molecule coordinates. It does not reuse `Placed`'s group, because the layout has already moved
  that group.
  The writer now dispatches on `Decoration.cdxml_kind`, so the old list of group-id suffixes is
  gone. A decoration kind the writer doesn't know raises `CdxmlUnsupported`. `polymer._ink` and
  `species.stub_counter` already built only the labels (the Drawer draws nothing until it is
  asked to), so they needed no lighter API.
- **Stage 5 (records follow their groups).** Each layout item has one `translate` that moves
  its group and its records together: `Placed`, `StepLayout`, the new `ResonanceArrow`,
  `ResonanceLayout`, `MechArrow`, and the cycle's `ArcLayout` and `TailLayout`. A scheme `Row`
  keeps its items, and stacking rows calls `Row.translate`, which replaced
  `_shift_row_records`. Every leaf belongs to exactly one item, so no leaf moves twice. A
  `ResonanceLayout` moves only its brackets, because its arrows are row items of their own,
  drawn between the contributors.
  A float addition is the same however it is grouped, if each leaf and record gets one `+ d`.
  So the golden check stayed identical without any special care.
  `richtext.Line` reads `x0` and `baseline` from its first run, with `rise` holding that run's
  subscript drop. The layouts keep `Line`s for numbers, cycle labels, center text and tail
  text, and the writer takes caption text from their `parts` instead of parsing the spec again.
  Ink boxes taken from the layout's groups and moved by the SVG offset gave the same 2-decimal
  output as drawing them again at the offset. Each record has an `ink` field: records read from
  a reference (tests, `compare.py`) have no drawing, so the writer still draws those itself.
  The equilibrium stagger and the `<arrow>` box stay in the writer, not on `StepLayout`.
  They are ChemDraw's conventions (Tail3D/Head3D, the BoundingBox computed from the head
  attributes), not our ink. `compare.py` also builds `CdxArrow`s from references by reversing
  the stagger.
- **Stage 6 (long functions).** `layout._place` became `RowPlacer`: the closures' shared cursor
  (`x`, `row`, `units`) is now on the object, and a step's arrow and conditions are their own
  method (`put_arrow`). The closure `unit` was renamed `start`, because it hid
  `geometry.unit`, which the module imports. `cdxml_writer._Writer.fragment` now calls
  `atoms` (`nickname_node`, `atom_node`), `bonds` and `decorations`. The ids and Z values are
  handed out in the same order as before, which the golden check confirms. Each extracted piece
  kept its expressions word for word, so nothing in the floating-point output could change.

## 2026-12-10 (inbox triage: protonated methanol with one mapped H)

- **`[CH3:5][OH+:3][H:4]` drew "OH" plus an H atom whose bond ran into the label** (validate:
  "atom:3 label overlaps atom:4 label"). C and H:4 both lean down, so `h_side`'s tie put the
  label's H on the right, over the H:4 bond; `vertical_h` (H on top) is for neutral NH only.
  Rather than another side rule, `chem.parse_smiles`'s 2026-10-26 fill (a carbon with one H
  atom gets all its H's as atoms) now covers every atom, which is the use session's workaround
  and what `electrons.py` already did for suggested products. A heteroatom then has no H in its
  label once one of its H's is drawn. Water written `[H:5][OH:4]` draws as H–O–H, H₃O⁺ written
  `[H:13][OH2+:10]` as three O–H bonds (m3_silver_sn1, m4_nitration, the Fischer and cyanohydrin
  test specs). `test_passing_near_an_arrows_tail_is_not_a_crossing` turns h3 by 100° so its arc
  passes the arrow tail as before.

## 2026-12-10 (user report: a lone-pair arrow leaving its pair sideways)

- **Seen in a use session (screenshot, no spec):** MeOH over an equilibrium arrow takes the O⁺–H
  proton of a protonated hemiacetal. Every SOFTER arc clashed, so the planner took a clean FLATTER
  arc from MeOH's lower pair, running flat between MeOH and the reaction arrow. It left the pair
  about 80° off square, so it didn't read as coming from those electrons. Reproduced as
  tests/specs/hemiacetal_over_x1.0.yaml (an orientation sweep found it at rotate 120°–210°).
- **Cause:** `tangent_pass` kept every clean FLATTER arc (2026-11-05: "its route is the point"),
  whatever its exit. Now one stays only if it leaves within `TANGENT_OFF` (30°) of square; otherwise
  the tangent pass runs as for any bad exit. Here that gives an S from the upper pair.
- **fischer_over step 2,** the case FLATTER was made for, changes too: a tangent arrow from the
  upper pair, over the top and down onto the carbonyl C, and step 2's C=O → O arrow flips sides.
  Shown to the user beside the alternatives (FLATTER rule for lone pairs only with a stricter S
  test; leave the rule alone); the user chose the plain rule (option 1). No other golden output
  changed (golden.py over 705 files). The test that pinned the flat route is now
  `test_reagent_over_the_arrow_reaches_a_carbonyl_carbon_square_from_its_pair`.
- **Not changed:** a target below the arrow's axis still lets the arc cross the reaction arrow
  (the 2026-11-05 fallback); the sweep's other orientations do that.

## 2026-12-10 (user report: fischer_over step 3 leaves its lone pair 75° off square)

- **Seen:** H₂O over the step 3 arrow onto the O⁺–H below the tetrahedral intermediate: an arc from
  the right pair, 75° off square, crossing the reaction arrow; the O–H → O⁺ loop passed 0.10 pt from
  O⁺'s pair. The user's ChemDraw fix (issues/fisher_s3.cdxml) is one cubic, an S from the top pair
  down between the OH label and the arrow's tail, handles 1.01 × chord at the tail and 0.25 at the head.
- **Why the planner missed it:** every curve left of the arrow either crossed OH or bent under
  `TANGENT_MIN_RADIUS` (0.3 × bond_length; the user's own S bends at 0.18), and tangent handles were
  equal (at most 0.6). With unequal handles alone the planner found a clean C round the arrowhead
  (route "A", first chosen), but the user wanted the S: it is what the fix was for.
- **Changes:** unequal handle pairs after the equal ones; `TANGENT_MIN_RADIUS` 0.17; `around_far_end`
  ranks a clean curve round a reaction arrow's far end last. Ranking all clean curves by stroke length
  was tried first and rejected: 22 specs re-routed, arcs straightened (carbonyl_addition, sn2_inversion),
  m7_propagation garbled. The kink limit alone moved three fishhooks slightly (radical_propagation,
  m7_propagation, phenol's X·), approved.
- **Dot clearance:** margin_width (1.6 pt), approved in planning, made things worse once rendered:
  fischer's loop had no clean route and crossed the H label, and nine specs re-routed (arrows pass
  1.0–1.5 pt from their *target* atom's dots: m4_carbene's fishhook became a stub). 0.4 × margin_width
  (`DOT_CLEAR`) changes only fischer. Lesson: a clearance approved on one case needs a golden run
  before it becomes a rule.
- **New check:** `check_mechanism` reports a lone-pair arrow leaving more than `TANGENT_OFF` off square
  (no real spec trips it; tests/broken/lp_without_lone_pair.yaml adds the line, from its bad source).
- **Open:** phenol_x_abstraction's resonance step: the user wants both π-bond fishhooks inside the
  ring, the C=O one crossing the C4–C7 ring bond, and maybe O's radical drawn below O (done: next entry
  but one).

## 2026-12-10 (user review: arrows from a π bond, fishhooks meeting)

- **Seen:** m7_propagation's styrene fishhook to the forming bond left its C=C from the main line's
  side; the user reads the second line (not joined to other bonds) as the π bond, and arrows should
  leave from it (phenoxy's ring C=C too, where both fishhooks should be inside the ring).
- **Change:** `Planner.pi_side`: a bond source drawn as an offset double bond prefers the second
  line's side, costing like two flips on the other side (as a bond's second arrow on its first one's
  side did); both arrows of one π bond may take it (the second tail still slides along the bond).
  bf3, perkin, snar ×2 and resonance_wrong_arrow changed (approved). m7 didn't: the arrow was held by
  the rule that fishhooks meeting share a side.
- **Meeting side:** the user dropped that rule ("no particular reason"). Without a plus sign the
  fishhooks aim at the forming bond's midpoint, so they still meet; at a plus sign each head stops
  past the plus on its own bow side, so m3_radical_propagation's ended above and below it and no longer
  read as one bond. Aiming both at the first one's point made them wrap round the plus. Kept: a shared
  side at a plus sign only (`Planner.meeting` returns None without one).

## 2026-12-10 (user review: phenoxy's fishhooks inside the ring)

- **Seen:** phenoxy → o-radical: the C3=C4 → C4–O fishhook went round outside the ring under C4, because
  from inside the ring every route to C4–O crossed a ring bond (a clash), and O's radical sat on top,
  where the fishhook from it landed. The user: both π-bond fishhooks inside the ring, the C=O one
  crossing the vertical ring bond, the radical maybe below O.
- **Changes:** `Planner.over_ring`: a hook from a ring bond onto an exocyclic bond whose tail is inside
  the ring tries first to cross the shared atom's other ring bond (`swept` with the tail: the sweep may
  pass 180°) and land on the target's side facing it, leaving turned `OVER_TURN` (45°; 20–60° rendered,
  little difference). `layout._clear_of_ring_partner`: a radical whose fishhook meets such a hook faces
  the other side of the forming bond. `tail_side` on a radical now places it.
- **Caught by golden:** without the ring test the E2 chair's C–H → C–C hook took the new route too (its
  tail sits between C–H and a ring bond); and dropping lines parallel to the source or target bond
  (to skip a ring C=C's inner line) also dropped a chair ring bond parallel to the target. Only phenol
  changes now.

## 2026-12-11 (curved-arrow planner rebuilt: one curve model, one clearance rule, one cost)

- **Why:** `mechanism.py` had grown to seven shape families (arc, loop, five hooks, slid arcs,
  excursions, flatter arcs, tangent curves), four clearance standards and a score built from magic
  offsets, each added for one example. Every new case broke an old one.
- **Model:** every arrow is `controls(tail, t0, end, t1, h0, h1)`; `Planner.candidates` generates
  landings × exits × handles, hooks included, and a named `Candidate` cost picks one (ChemDraw's arc
  first; a step more for any other curve; exit, energy, length, overturn, side, crossings). One
  `clearance()` serves the planner and `check_mechanism`. Overrides `shape` / `curvature` became
  `approach` / `bulge`. The pure geometry is `arrow_fit.py`; the planner stays in `mechanism.py`.
- **Each user decision became a cost, not a case:** the E2 pass-through is what's left when a head
  landing beside its own tail costs `W_CRAMPED`; the chair arc and phenoxy's route are the ring-bond
  crossing (`W_CROSS_OTHER`, only the shared atom's ring bonds); ring hooks inside the ring are the
  free slide (`W_SLIDE`). Hooks had to pay for off-square exits too: free, the E2 hook left along
  its own bond.
- **Review rounds (2026-12-11):** loops curled past ChemDraw's 168° (`LOOP_TURN`, `W_OVERTURN`); deep
  arcs where a shallow S would do (`W_LENGTH`); the carbene's two arrows should both start from the
  ring's inner π line. Starting there forced the long nitration and cyclopropanation arrows back
  through their own bond; the user's rule: an arrow may cross its own bond, but it must start out
  pointing away from it, so it is rare (a hard rule on the exit plus `W_CROSS_OWN` above `W_TAIL_SIDE`).
- **Known shortfalls kept:** snar ×0.8 2.2 passes 1.14 pt from a charge (the other side collides with
  hook 2.3); carbene 3.1 passes 1.7 pt from an H label (as before). `tests/test_arrow_properties.py`
  lists them; a fix fails it until the line goes.
- **Numbers vs the old planner (`scripts/arrow_report.py`):** kinks 7 → 0, detours 4 → 0, arrows
  with validator problems 3 → 2; pytest 41 → 52 s, the new property test most of the difference.
- **Speed:** the joint search re-checks clearance for every branch; `clearance(first=True)`, cached
  polylines, a `blocked` flag and a translation-invariant `plan_step` cache kept it in budget.

## 2026-12-14 (gate phase 16: interacting cycles)

- **A text label isn't text to ChemDraw.** A `{text: "PPh3"}` label is drawn as written on either side,
  but ChemDraw reads "PPh3" as a fragment and reverses it when right-justified (Ph3P–Pd). A text entry
  whose text is a formula needs `reversed:` when it can sit left of its atom.
- **ChemDraw doesn't reverse every formula.** A right-justified C6H13 fragment stays C6H13, while CO2Et
  becomes EtO2C. Our token reversal gave H13C6 (style-spec.md Open 39). Resolved by a typed probe
  (alkyl_left_x1.0): ChemDraw reads CnH2n+1 formulas as nicknames, which it doesn't reverse; CH3 is no
  nickname and reverses. Ask for a typed probe when a re-save disagrees with a rule: the re-save shows
  one label, the probe shows the class.
- **Align the frames before judging an overlay.** ChemDraw's SVG page has its own margin (photoredox:
  2, 1 pt from ours); unaligned, every text looked moved. Rewritten `<t p>` values (Ru(bpy)₃: 0.78) can
  leave the drawn text where it was.

## 2026-12-16 (pre-1.1 consolidation, docs/refactor-1.1.md: stages 1–2)

- **Stage 1 (shared helpers).** Golden (`pre-cleanup`, 871 files) stayed identical. Merged, each
  the same operation for operation: `richtext.stacked_lines` / `lines_box` (cycle's and loop's
  conditions blocks), `geometry.unit` (bicyclic's and chair's `_unit`: both `hypot` then divide),
  `geometry.unit_vec` (moved from cycle), `geometry.screen_dir(deg)` (bicyclic `_dir`,
  coordination `_unit`) and `screen_dir_rad(a)` (cycles `_unit`), `chem.idx_by_map(mol)` (twelve
  inline dicts and ts `_by_map`), `chem.atom_name` (haptic's and ts's `_name`),
  `chem.has_atom_prop` (under `atrop.has_axes` / `haptic.is_haptic`), `geometry.point_box_dist`
  (charges' two `box_dist` closures and dots' one: the same `max(x0 - x, 0, x - x1)` rule) and
  `spec.map_pairs` (Highlight, TransitionState and Species pairs).
- **Kept:** `arc_point` is `center + r·screen_dir_rad`, but its `0 + 1·cos` form isn't worth a
  rewrite. `chem._atom_name` (Lewis: "C (map 3)", "atom 4 in the SMILES") and `chair._name`
  ("C (map 3)", "atom 4") write other text than `atom_name` ("C:3"), and their messages reach
  validate output, so merging them would change it. `spec.py`'s map → atom dict (atoms, not
  indices) and `species.py`'s on a `Molecule` aren't the RDKit dict.
- **Stage 2 (one pinned depiction, prop constants).** `chem.prefer_coordgen(flag)` sets RDKit's
  CoordGen preference for a block and puts the old value back; `chem.pinned_layout(mol, coord_map)`
  is a copy laid out by RDKit's own depictor with the coordMap held exactly. chair's version is now
  `chair.pinned_pt_layout` (pt, y down → coordMap, then `chem.pinned_layout`), and polymer's two
  inline copies call `chem.pinned_layout(chem.dative_as_single(mol), cmap)`. Golden stayed identical.
- **A latent order dependence, now explicit.** `layout_2d` and `coordination._sub_layout` used to
  switch CoordGen on for the rest of the process. `cdxml_writer.generated_nickname`'s
  `Compute2DCoords` read that leftover flag, and the flag changes its result (tested on
  `CC(C)(C)O[*:1]`), so a nickname template depended on whether a species had been laid out
  earlier in the process. Now both functions restore the flag, and the nickname, like
  `align_coords`' `GenerateDepictionMatching2DStructure` (no difference in a quick test), asks
  for CoordGen itself: `with prefer_coordgen(True)`, which is what they got in practice.
- `"_hapticMetal"`, `"_aromCircle"` and `"_coordShape"` are chem.py's `HAPTIC_METAL`,
  `AROMATIC_CIRCLE` and `COORD_SHAPE`, in its prop block. haptic and coordination import them
  from chem now (stage 1 gave both a top-level chem import, so chem can't import them back),
  and coordination's `SHAPE` and haptic's `AROMATIC` are gone.

## 2026-12-16 (pre-1.1 consolidation, docs/refactor-1.1.md: stages 3–5)

- **Stage 3 (one cycles layout).** A `cycle:` spec is now a `CyclesLayout` too: `cycles.single`
  (`CyclesLayout.of(build_cycle(...))`) holds its one cycle under the key `""`, with no meshes and
  the cycle's own root, so its group ids stay `cycle-…`. `Figure` keeps one `cycles` field
  (`Figure.cycle` is a property: `cycles.single`). `geometry_checks.check_cycle` and
  `cdxml_writer.cycle_records` are gone: `check_cycles` names a cycle `cycle` for the key `""` and
  `cycle <name>` otherwise (the same text as before), and `cycles_records` gives the same records
  (a single cycle's `species` / `numbers` are the cycle's own). render.py's two report blocks and
  validate's two branches are one each. Golden stayed identical.
- **Stage 4 (Figure as the only dispatcher).** `figure.figure_kind(spec)` is the one place that
  decides the kind, and `figure.KINDS` holds one `Kind` per kind: build, root, species, CDXML
  records, geometry problems, crop boxes and render.py's report lines. `Figure` has `layout`,
  `records`, `problems`, `crop_boxes` and `report`; `layout_figure(spec, path)` lays out a spec
  that is already loaded (validate.py loads it first, to report schema errors). render.py's crop
  helpers moved to the new `crop_boxes.py`; its report lines come from `Figure.report` in the old
  order (a scheme's curved arrows, then chairs; for cycles, chairs, then cycles and meshes).
  validate's `_checked_layout` keeps its order and prefixes (electrons, then `chemistry/layout:`,
  or `chemistry:` for M1 species), but M1 now goes through `m1_placed` and checks each placed
  group instead of a fresh `Drawer.draw`: golden shows the same validate output. The layout's
  geometry checks are now inside the same `try` as the layout, so a check that raises is a problem
  line, not a traceback. Golden stayed identical, and render.py's stderr, SVG, PNG and crops
  matched the previous commit on 15 specs (cycles, interacting cycles, schemes, M1, chairs, a loop).
- **Stage 5 (Prepared flags named for what they mean).** `Prepared.haptic` and `Prepared.ts` are
  one `own_layout` (haptic, coordination, transition state: its own layout, aligned to nothing,
  nothing aligns to it), and `Prepared.chair_ring` is `geometric_stereo` (a chair's ring, a cage's
  flat atoms), as is `to_molecule`'s `flat` parameter (`_stereo` keeps `flat`). species.py's three
  `sp.transition_state is not None or sp.haptic or sp.coordination` tests are one
  `species.own_layout(sp)`. Chairs and cages stay out of `own_layout`: `scheme_prepared` keeps a chair
  among a product's candidates (no `_faces_away` flip, an `orientation` refused), and folding them in
  would change that.
- **One behaviour change, kept.** Folding `ts` in reaches `scheme_prepared`, which used to filter
  only haptic candidates. A species with `align_to:` a transition state and an `orientation` was
  refused ("aligned to ts", though `_layout` never aligned to it); now it is laid out on its own and
  oriented, as `align_to:` a haptic complex already was. Without an orientation its drawing is the
  same (checked on an E2 variant). No example or test spec uses it (golden identical);
  `test_ts.py::test_align_to_a_ts_leaves_the_species_its_own_layout`, CHANGELOG line.

## 2026-12-16 (pre-1.1 consolidation, docs/refactor-1.1.md: stages 6–7)

- **Stage 6 (feature table: parse and spec checks).** New `features.py`: one `Feature` per species
  feature (polymer, chain_end, haptic, aromatic_circles, coordination, transition_state, chair,
  bicyclic, atrop), in chem._layout's order, with `on(sp)`, `source`, `mark` and `resonance`.
  `spec.parse_species` reads the species with `features.source` (polymer, transition state; else
  the SMILES or molfile) and marks it with `features.mark`, in the order it had (haptic,
  aromatic_circles, coordination, atrop). spec.py's eight resonance `if`s are one
  `features.resonance_refusal`. Golden stayed identical.
- **Kept out of the table's order:** the resonance refusals keep their old order
  (`RESONANCE_ORDER`: transition_state first, polymer last, bracket and loop between), not the
  table's. Some species carry two of them (coordination with aromatic_circles, chair with bracket,
  polymer with loop), and the first refusal is the message. chain_ends stay marked after the
  triplets, outside the mark loop, as before. `tests/test_features.py` pins both orders.
- **Stage 7 (feature table: layout).** `chem.LayoutOptions` (rotate, flips, chicken_foot, stubs,
  registry, abbreviate, preset, chair, bicyclic) replaces `prepare` / `_layout`'s positional
  parameters and the per-feature `haptic_params`, `coord_params`, `ChairSpec.templates` and
  `BicyclicSpec`: a feature reads its section from `preset`, and `ChairSpec` holds the spec's
  options only; `bicyclic` is the view or None. `prepare(mol, name, bond_length, opts, *, from_file,
  refs, flips, wedge_on)`. `_layout`'s seven feature branches moved to features.py verbatim as each
  `Feature.layout` (the first that returns a Prepared wins; `_layout` sets its `own_layout` from
  the table), `chem._bicyclic` is `features.bicyclic_layout`, atrop's turn on the default layout
  is `Feature.relayout`, and `to_molecule`'s haptic and atrop finishes are `Feature.finish`.
  `species.own_layout` is `features.own_layout` (the table's flag); `species.bicyclic_spec` is
  `features.bicyclic_view`. Golden stayed identical. chem._layout has no feature test left; species.py
  keeps eight (`with_geometry`'s ts and polymer finishes, which the plan leaves where they are, and
  M1's path test, which stage 8 removes).
- **A test-only difference:** test_bicyclic's `BicyclicSpec(P)` passed no chair templates, so a
  cage's chair ring took none. With `preset=` it gets the preset's, as every spec always did.
  The tests pass unchanged.

## 2026-12-16 (pre-1.1 consolidation, docs/refactor-1.1.md: stage 8)

- **Stage 8a (one species path).** `species.molecules` (M1) lays out every non-Lewis species with
  `parse_species` + `chem.prepare`, as `scheme_prepared` does (no refs); both take their options from
  one `species._layout_options`. The M1 branch on features (polymer, TS, haptic, coordination, atrop,
  chain ends) and the separate SMILES and molfile branches are gone. `orientation.rotate` passes
  through as given: `_layout` already reads None as "auto" for a SMILES and as 0 for a molfile, and
  every feature layout reads None as "auto". `chem.from_smiles` / `from_molfile` stay (placed.py's loop,
  compare.py, many tests) as thin wrappers over `prepare`; Lewis stays in `from_smiles`, a different
  layout. Golden stayed identical, so nothing in the M1 branch differed from prepare after all
  (parse_species's triplet and chain-end marks included: a plain SMILES has neither). species.py's
  remaining feature tests are `with_geometry`'s ts and polymer finishes, `_past_ts` and
  `_for_display`'s bridged-atom hint, which read the spec rather than choose a layout.
- **Stage 8b (polymer.py split).** polymer.py (1415 lines) is three modules, whole line ranges moved by
  script: `polymer.py` (197: assemble and its helpers, `segs`, `is_polymer`), `polymer_layout.py` (520:
  `layout`, `chain_layout`, `_tree_layout`, `orient`, `CHAIN_STRETCH`) and `polymer_marks.py` (727:
  `finish`, `BracketPair` / `RepeatMarks` / `PolymerMarks` and their placement, `stretch_bond`). An AST
  scan of cross-references found one seam crossing: assembly's `_repeat_atoms` used the layout's
  `_branch`, which moved to polymer.py as public `branch` (layout imports it); the marks use neither
  of the others. Each module has its own docstring (the old one split by topic) and only the imports
  it uses. Callers: features (layout, chain_layout), species and ts (finish, stretch_bond),
  decorations (BracketPair, PolymerMarks), the polymer tests and style-spec's code pointers.
  Golden stayed identical.

## 2026-12-16 (M5: round r5, on the split docs)

The 21 r4 prompts plus six trial-only prompts for features added since r4 (bicyclic, atrop,
coordination, haptic, cycle_branch, comb_polymer; `build/m5_trials/r5/new_prompts.yaml`, no reference
specs yet), on a frozen a7575b5: the first round on `references/schema/`. Validate runs / renders
(r4 → r5): synthesis 2/2 → 1/1, SN2 3/2 → 1/1, E2 2/2 → 2/2, carbonyl 4/2 → 2/1, radical 4/4 → 2/2,
nitration 1/1 → 2/2, lewis 1/1 → 1/1, chair 3/3 → 1/1, suzuki_cycle 1/1 → 2/2, polymers 1/1 → 1/1,
protection 2/1 → 1/1, polymerization 1/1 → 1/1, acetate_resonance 2/2 → 2/2, metf_sn2 2/2 → 1/1,
e2_chair 3/1 → 3/2, retro_salt 1/1 → 1/1, no_reaction 4/3 → 1/1, ts_proton 4/4 → 3/4, heck_cycle
2/2 → 1/1, imidazole_cycle 2/2 → 1/1, inversion 2/2 → 1/1. Totals 47/40 → 31/30. New: bicyclic 1/2,
atrop 1/1, haptic 2/2, cycle_branch 2/2, coordination 7/6, comb_polymer ~17/3 (a text-label fallback,
not the nested repeat asked for). 26 of 27 delivered as asked.

- **Navigation worked:** every agent went SKILL.md → the feature's file (one to five files, mostly
  one or two); none read `src/` or `docs/`, none grepped a large file. No validator message came from
  misreading a key. Copying still inflates synthesis, sn2, polymers, polymerization, chair and
  nitration (agents say so).
- **Doc gaps the round found** (to fix): octahedral slots don't say which are trans
  (coordination.md); `@SP` cis/trans is only in species.md, not pointed to from cycles.md; salt.md
  doesn't say to prefer the salt at the protonated site (retro_salt chose the whole-structure form);
  `orientation` on an added reactant over the arrow; `show_carbons: terminal` for small hydrocarbons
  (ethene drawn as a bare "="); a later step's added reactant drawn over the arrow is in rows.md only;
  a text item beside a species in `in:`; `bracket` with `haptic`; transition-state.md's "the line is
  horizontal" holds for the SN2-type carbon, not a transferred H (ts_proton tilted 27°): check.
- **Checker gaps:** en N–C bonds through an NH₂ label's H₂ (coordination) and the E2 chair arrow
  crossing a ring bond (e2_chair) pass `validate.py`.
- **Feature gaps:** captions on side-by-side species (atrop: "(Ra)", "(Sa)") and row labels
  (radical: "Initiation"); `coordination` with `haptic` (Zeise's anion square planar); a graft on a
  methacrylate ester refused, and a graft can't end in OMe (comb_polymer); a free PPh₃ (not on a metal)
  can't be abbreviated; no R/S or exo/endo readback in `validate.py` (inversion, bicyclic checked with
  RDKit themselves).
- Inbox items (`build/m5_trials/r5/repo/issues/inbox.md`, eight) await triage with the user.
- **Fixed (same day):** the doc gaps above (salt.md now names the plain ·HCl as the usual drug-salt form;
  cycles.md already pointed to species.md for `@SP`, now says what it sets). transition-state.md was
  wrong: only a center with other bonds is turned horizontal (`ts.finish`); a transferred H keeps
  RDKit's direction. The en check: `validate.py` now reports a bond that leaves an atom through its own
  label's H (`tests/broken/bond_through_own_h.yaml`; per text run, so a bond passing under the H
  toward the subscript isn't counted). The e2_chair "gap" is discarded: crossing the shared atom's
  ring bond is the intended E2 hook (user decision 2026-10-29, the same drawing as
  `m3_e2_chair`); mechanisms.md now says so.
- **Triage with the user (same day):** fixed: graft on a methacrylate (RDKit returned the pinned
  backbone turned; `chem._hold` fits it back), graft end groups (`end:`), a free PPh₃ label, an R/S and
  E/Z readback in validate. Backlog: coordination with haptic (C17), captions (C18) and row labels
  (C19), the short Mn–CO hash (C14: ChemDraw's measured dash count for the visible length; the leg is
  what's short). Br·'s lone pairs differing step to step: a mechanisms.md line (`show_lone_pairs`).
  Fishhooks meeting at a "+": they end past it, as decided 2026-12-10; validate now reports a head that
  touches a "+" (a stroke may still pass over one). Rejected by the user after review: moving a Lewis
  sign between turned pairs out past them (nitrate's O⁻; it also flipped ICl₄⁻'s sign to the left), so
  the sign stays level with the pairs. Discarded: the TS δ− "touching" a dash (it clears it by ~2.5 pt,
  the rule's 1 pt is met).

## 2026-12-17 (release 1.1 stage 3: DoublePosition)

- **ChemDraw's DoublePosition Left / Right are y-up.** The CDXML is y-down, but `Left` of B → E drew Zeise's
  second line below the bond for B left of E (phase 22 re-save 2, `reference_renders/resaves/phase22_2/`), the
  opposite of the page-sense "right of B → E" that style-spec.md §19 uses for Order 1.5's default. Our first
  guess had it the other way and the gate caught it. Lesson: a CDXML side or handedness token needs a re-save
  before it is trusted, however natural the reading.

## 2026-12-17 (release 1.1 stage 4: dropped, the clip under P's bowl)

- **The inbox's "Pd–Cl clipped short" was ChemDraw behaviour the user had already declined.** In the phase
  22 re-save of (dppe)PdCl₂ (×1.25), ChemDraw draws the Pd–Cl at 240° up under the P's bowl (9.80 pt of line)
  and the one at 300° to the normal clip (6.11), so the two bonds come out unequal. Ours are equal (6.18 / 6.04;
  2.58 / 2.45 at ×1.0), and that is the look the user wants (decision of 2026-12-12, `draw_mol.clip_distance`:
  "ChemDraw draws it into the gap; ours doesn't"). The decision covers a bond coming in under the bowl from any
  angle, not only the gap between P and d. In this case the band clip (§2.1) already stops the 240° bond
  short of the bowl: with `HULL_GAP_MIN` switched off the SVG is byte-identical. Stage 4's proposed per-glyph
  notch would have undone the decision, and also moved the clip on F, T and Y, which match their references.
  Discarded (user, 2026-12-17). Lesson: before planning a "fix" from a gate difference, search lessons.md,
  style-spec.md and the code's docstrings for a decision on the same spot.

## 2026-12-18 (consolidation pass 2, after release 1.1 stages 2–10)

Stages 2–10 (long bonds, captions, row labels, multi-line cycle labels, coordination with haptic) brought
back two patterns the 12-16 consolidation had removed: text stacked a different way in each feature, and
graph walks copied into each new module. chem.py had also reached 2,436 lines. The fix was four stages,
each checked against golden `pre-1.1-pass2` (written on 3245019), which stayed identical after every stage.

- **Stage 1 (richtext.Block).** One type for lines that move and measure as one (`runs`, `ink()`,
  `shift()`, `group(id)`). It subclasses `list`, so the tests and the CDXML writer, which index and
  iterate the old lists, didn't change. `stacked_lines` is `layout_block` centered (the same arithmetic:
  `0.0 - a/2` is `-a/2`). Captions, row labels, cycle labels, branch conditions and loop text build one,
  and `placed.Tag` delegates to its lines' Block. The cycle label's one-line special case
  (`layout_line` vs `layout_block`) went: the re-centering on the box gave the same bytes.
- **Stage 2 (one tag placer).** `row.place_tags` puts numbers and captions under their species for M1,
  scheme rows and cycles (a cycle species is a row of one: its own bottom). `CdxText.block` holds the rule
  "one line Left, as 1.0 wrote it; several centered" for captions and cycle labels.
- **Stage 3 (graph.py).** `reach(start, neighbors, ok)` and `merge_overlapping(sets)` replace nine copies:
  chem.side_of / molecule_side_of, stretch._side / ring_bonds / ring_systems, polymer_marks._side,
  polymer_layout._ring_systems, bicyclic._ring_systems' components, and the three identical RDKit
  walks (coordination._without_metal, haptic._branch, polymer.branch), which are now
  `chem.reached_without`. The caller passes its own neighbour order, so every set is built in the same
  insertion order as before. This matters because set iteration order can reach atom order downstream.
  `merge_overlapping` merges the given sets in place rather than copying them, so even a colliding pair
  of small ints keeps its table layout. `stretch.ring_bonds` lost its early exit. atrop._side is a
  geometric side test, not a walk, so it stays.
- **Stage 4 (chem.py split).** `lewis.py` (the Lewis section with ELECTRONEGATIVITY and
  LEWIS_SEARCH_LIMIT) and `align.py` (`_mcs_copy` through `terminal_extension`, with MCS_TIMEOUT and
  ALIGN_TOL) moved by line range, cut at markers, not line numbers. Neither needs a private chem name.
  chem imports them inside `from_smiles` and `_layout`. `_outward_hs` became public `outward_hs`.
  The planned `orient.py` (the coordinates section) was not done: about 25 modules import from it,
  and it calls the layout checks (`overlaid_atoms` from `chicken_feet`), which `prepare` uses too.
  Moving it would mean lazy imports in both directions. The tolerance constants and the layout checks
  stay in chem with `prepare`. chem.py is 1,841 lines.
- Then, with the user's OK: `lewis._atom_name` ("C (map 3)", "atom 4 in the SMILES") and `chair._name`
  ("C (map 3)") merged into `chem.atom_name` ("C:3", "C (atom 4)"). Golden: only the error text of four
  broken specs (chair_fused, lewis_degree5, lewis_ring, lewis_shape_misfit) changed.

## 2026-12-18 (M5: round r6, on the 1.1 release candidate)

Release 1.1 stage 11. r5's six trial-only prompts plus three for 1.1's text features (captions, C18;
row_labels, C19; cycle_labels, C4; `build/m5_trials/r6/new_prompts.yaml`, no reference specs), on a frozen
c9dd7d4. Validate runs / renders (r5 → r6): bicyclic 1/2 → 1/1, atrop 1/1 → 1/1, coordination 7/6 → 3/3, haptic
2/2 → 1/1, cycle_branch 2/2 → 1/1, comb_polymer ~17/3 → 2/1 (now the nested repeat asked for). New: captions 1/1,
row_labels 8/5 (one crash), cycle_labels 1/1. All 9 delivered as asked.

- **The 1.1 text features worked from the docs on first use**: numbers with yields under them, "Initiation" /
  "Propagation" row labels, a long cycle label on two lines, (Ra) / (Sa) captions.
- Copying: haptic (coordination.md now gives Zeise's anion) and comb_polymer (polymer.md's `poegma`) are near
  doc examples since r5's fixes.
- **Fixed, each with a regression test:**
  - A `bow` override leaving a curved arrow no curve (row_labels: a radical's fishhook forced off its dot's side)
    was a TypeError in `mechanism.plan_step`; it is a validator message (`tests/broken/bow_override_no_curve.yaml`).
  - `abbreviate: [OMe]` on a graft's `end:` O–CH₃ was refused as a graft with no free end: the collapsed label
    dropped the end mark (`chem._keep_seg`; `test_graft_end_group_abbreviated_on_its_first_atom`).
  - **Flexible chelates** (coordination; the user, after reviewing cis- and trans-[CoCl₂(en)₂]⁺): every chelate
    was placed as a rigid ring at r = d / (2 sin(θ/2)), right for bpy (Ru(bpy)₃, all 60° pairs) but for en it gave
    one en Co–N 2.0 (a 60° pair) and the other 1.155 (120°) in the cis complex, and packed the trans one. An
    acyclic backbone on a wedged shape now has its donors a bond length out, as the monodentates, and an arc
    backbone (`coordination._flex_chelate`). And `auto` long bonds now also step for two labels on one atom's
    neighbours within `long_bonds.label_gap` (0.07 bond lengths): the cis NH₂ labels overlapped at 1.25. Gallery
    unchanged (no flexible chelate on a wedged shape there; the tightest approved labels, Fe(CO)₅'s, are 2.01 pt).
    Stress check: Co(en)₃ with every en on a 60° pair still meets its own H₂ (as before; validate reports it, a
    slot choice), Mo(CO)₄(dppe) on the front wedges crowds the CO labels with phenyls (2 overlaps before, 4 now;
    reported), Ni(dppe)Cl₂ improves.
- Doc gaps, fixed the same day: `OEt` in the formula list (schemes.md); the plain key `P(t-Bu)3` beside its markup;
  a charged metal with anionic ligands (species.md: the net charge on the metal, the anions bonded); exo / endo
  SMILES (bicyclic.md: start from a known compound, check the drawing and the `stereo:` line; formula.md: map atoms
  to read it by the name's locants); `@SP1` / `@SP2` / `@SP3` as which neighbour is trans to the first (species.md,
  checked by rendering F[Pt@SPn](Cl)(Br)I).
- Feature gaps: no axial (Ra / Sa) readback in validate, and the `stereo:` line numbers atoms RDKit's way;
  no way to write "2 RO·" in a mechanism (a second initiation step went on its own row); the row_labels step-4
  fishhook loops under the chain (a radical's dot below a zigzag vertex: the known dot-direction limit).
- Short but uncrowded bonds (Stille's Ph₃P–Pd, Zeise's Pt–Cl) are above the 0.18 bar: kept.

## 2026-12-18 (M5: round r7, fifteen new prompts before 1.1)

Fifteen prompts not used in r0–r6 and not copies of a doc example (`build/m5_trials/r7/new_prompts.yaml`, no
reference specs), on a frozen 0ee5c90 with r6's brief. Validate runs / renders: ibuprofen_retro, chair_flip, fac_mer
1/1; benzocaine 2/2; sandwich 3/2, polymers2 3/2, ferricyanide 3/2, aldol 3/2, lewis_azide 3/3; fischer_label 4/3,
wilkinson 4/5; grignard 5/4, sn1_ts 5/5; bromonium 6/5; diels_alder 12/5 (a hand-built molfile). All 15 delivered;
nine were resumed after a usage limit. Inbox: 12 entries in the frozen copy's `issues/inbox.md`, triaged here.

- **The user's review of the renders** (three fixes, commit fbb13f4):
  - Diels–Alder adduct: a [2.2.1] / [2.2.2] cage with a fused ring is now found (`bicyclic.find`, a core
    bicycle plus rings each sharing one bridge bond) and drawn on the flat view: hexagon, the bridge's two
    wedges meeting in the middle, the fused ring on a hexagon edge, exo wedged and endo hashed (the user chose
    this over a perspective cage, which needs a reference for the fused ring's geometry).
  - Aldol: the step after a resonance bracket may cross a bar but keeps `margin_width` off its lips and corners;
    the planner sees those ends as obstacles (the arrow passed 0.46 pt from the `]` corner).
  - Cp₂TiCl₂: Cp labels on a tetrahedral Ti with `rotate: 30` give symmetric Ti–Cp bonds (the agent's 45 did
    not); haptic.md and the refusal message give that fallback.
- **Fixed, each with a regression test:**
  - A wedge from a metal to an unlabeled C≡N carbon: the nitrile's edge, straight on, met the wedge's side back
    near the metal and the polygon folded over the Fe label. A corner short of the wide end by more than the
    wide end's width is no corner, so the end is flat (`test_wedge_to_a_nitrile_carbon_ends_flat`).
  - Isotopes were dropped by the electron model, so any [18O] mechanism failed and the suggestion removed the
    label; the model keeps them. The mass number is not drawn (no reference: its placement would be a guess),
    so validate.py notes that and suggests a highlight.
  - A spec group's `reversed:` was ignored inside a merged label (OMgBr → MgBrO); token reversal now uses it.
  - The "add show_carbons" hint was given for an internal carbanion, which show_carbons refuses (enolate
    α-carbon); it is limited to end carbons, and workflow.md / mechanisms.md say an internal one stays
    unlabeled.
- **Not bugs:** the aldol carbanion's − (1.04 pt from the bond, the 1.0 pt clearance rule) and azide's "2−" (the
  superscript spot, 1.7 pt clear) read as crowded but follow the rules; the user approved both renders. The
  `[OH:1] is 1` text in a validator message is a fixed example (species.py).
- Doc gaps fixed: SKILL.md says an oriented product needs `align: false`; schemes.md lists CO2Et and shows a spec
  group with `reversed:` (MgBr); bracket.md gives the "3 K⁺" counter-ion route.
- Left to the backlog (docs/backlog.md, r7): isotope mass numbers, a perspective cage with a fused ring, bent
  metallocenes, square pyramidal, `lewis` in resonance, square-planar XeF₄, one-partial-bond TS flattening, a
  mapped polymer head `*`, and the layout items: S-shaped or cramped default arrows (bromonium, diels_alder,
  sn1_ts, fischer_label), `long_bonds: auto` leaving Rh–PPh₃ stubs, PPh₃ / Ph₃P direction on vertical slots,
  an η² alkene on a hash slot overlapping the metal label, the PS-*b*-PMMA junction bond.

## 2026-12-18 (crosslinked block copolymers; inbox: MA-b-EA with MBAm)

- `crosslink` took homo and random chains only: a scope limit from F4 (the reference has random chains), not a
  technical one. Block chains now line up in columns from the link's column outward (style-spec.md §17.2).
- **ChemDraw groups brackets by connectivity.** The first CDXML gave each column a four-bracket group (as the
  random chains' one); ChemDraw's re-save (gate phase 20, round 3) kept the groups of the DVB and MBAm columns
  and split every other column's into one per chain. A four-bracket group holds two chains' atoms only where they
  are joined through the link; the writer now shares just that column's group.
- User review of the MBAm render: a link atom at the end of an open chain needs its own vertex (120° about the
  straight link, the end mirroring the start, the CH2 between bent to fit), the linking group centered between
  the chains (its two bonds as long), and a bracket's lips kept clear of it. The first clearance rule moved a
  bracket back less than its own test's reach, so a label kept counting as a hit; the move and the test now use
  the same distance.
- Left to the backlog: two or more crosslinks between the chains (C20). The long block-junction bond is r7's.
