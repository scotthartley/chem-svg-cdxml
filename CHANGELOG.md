# Changelog

User-visible changes to chem-svg-cdxml. Each release is a `## <version> (<YYYY-MM-DD>)` section;
changes not yet released go under "Unreleased". The release workflow refuses a tag whose version
has no dated section here (`scripts/check_changelog.py`).

## Unreleased

- README: 1.1's features (captions, row labels, long bonds, η² ligands on coordination slots, the stereo
  line) and new example images (interacting cycles, row labels, perspective structures, metal complexes, an
  off-cycle branch, a propagation loop).

## 1.1.0 (2026-12-18)

- Polymers: a `crosslink` joins block copolymers too (it took homo and random chains only). Two block chains with
  as many blocks, linked block to block, get their brackets lined up in columns; in the CDXML the link's column is
  one bracketed group of four brackets, as for random chains (`examples/m7/m7_crosslink_block_x1.0.yaml`). A link atom at the end of an open chain (methylenebisacrylamide's
  second C=O) is drawn as a vertex at 120° with the link straight down, mirroring the chain's start; the linking
  group is centered between the two chains, its bonds to them equally long; and a bracket stops short of it where
  its lip would meet it.
- Wedges: the wide end at a carbon with a double bond (a wedge onto an anhydride or ester C=O) is one straight cut
  across its single bond, as ChemDraw draws it; the C=O used to give it a second corner, a fishtail.
- Coordination: a wedge from a metal to an unlabeled nitrile carbon (K₃[Fe(CN)₆]) ends flat at the carbon; it
  was a polygon folded back over the metal's label.
- Mechanisms: an isotope-labelled atom ([18O]) keeps its mass number through the arrows, so a labelled
  mechanism validates; validate.py notes that the mass number itself is not drawn yet and how to mark the atom.
- Abbreviations: a spec group with its own `reversed:` keeps it inside a merged label drawn right-justified
  (OMgBr reads BrMgO, not MgBrO).
- Mechanisms: the "add show_carbons" hint for dots on an unlabeled carbon is given only for an end carbon
  (show_carbons refuses an internal one); the docs say an internal carbanion stays unlabeled.
- Docs: orienting a product needs `align: false`; CO2Et and spec-defined groups (MgBr); counter-ions with a
  count (3 K⁺).
- Bridged bicyclics: a [2.2.1] or [2.2.2] cage with a ring fused onto it (a Diels–Alder adduct of furan or
  cyclopentadiene with maleic anhydride) is drawn on the flat view: the hexagon, the bridge as two wedges meeting
  in the middle, the fused ring on a hexagon edge, wedged when exo and hashed when endo. It used to fall back to
  RDKit's layout.
- Mechanisms: the curved arrows of the step after a resonance bracket keep clear of the bracket's ends (its lips
  and corners) and cross a bar only through its middle; an arrow could pass half a point from a corner.
- Haptic: Cp₂TiCl₂ and other bent metallocenes, which are refused, now have a documented fallback (Cp labels on a
  tetrahedral metal, turned 30° so the two Cp bonds are symmetric), and the error message points to it.
- Coordination: a flexible chelate (en, dppe, acac) on a tetrahedral, trigonal-bipyramidal or octahedral metal
  has its donors as far out as the metal's other ligands, its backbone fitted between them, so every bond off the
  metal is alike. Before, it was placed as a rigid ring: in cis-[CoCl₂(en)₂]⁺ one en came out with Co–N bonds twice
  as long as the other's. Rigid chelates (bpy, phen) and square-planar chelates are drawn as before.
- Long bonds: two labels on one metal that come within about 1 pt of each other count as crowded too, so `auto`
  takes the next step (cis-[CoCl₂(en)₂]⁺'s NH₂ labels overlapped at 1.25).
- A `bow` override that leaves a curved arrow no way out is a validator message; it was a traceback in validate.py
  and render.py.
- Polymers: `abbreviate: [OMe]` on a graft's `end:` O–CH₃ draws OMe; it was refused as a graft with no free end.
- Docs: which neighbour each of `@SP1` / `@SP2` / `@SP3` puts trans; how to write a charged complex with anionic
  ligands; writing exo / endo SMILES; mapping atoms to read the `stereo:` line by the name's locants; `OEt` and the
  plain `P(t-Bu)3` key in the abbreviation lists.
- Docs: each feature's exclusions are stated once, in its `references/schema/` file (the feature matrix keeps
  the contexts grid); the SN2 starter spec lives in mechanisms.md only; SKILL.md's Features table splits the
  species row into labels, charges, wedges and metal complexes, and names `show_lone_pairs` and `triplet`.
- Error messages name an atom one way everywhere: "O:1" by its map number, else "C (atom 4)" (Lewis and
  chair messages used to write "O (map 1)" and "atom 4 in the SMILES").
- `coordination` works with `haptic`: an η² or η³ ligand takes one slot of the shape, named by any of its atoms,
  so Zeise's anion [PtCl₃(η²-C₂H₄)]⁻ is drawn square planar (before, the two were refused together and the
  chlorides drawn as legs under the metal). η⁵ / η⁶ rings keep haptic's piano stool and sandwich.
- CDXML: text on several lines (conditions, cycle labels, captions, row labels) keeps its line spacing in
  ChemDraw (a fixed line height); before, ChemDraw spaced some two-line labels up to 0.5 pt wider.
- Captions under species (`captions:`): regular text after the bold compound number ("(*R*_a)", a yield, a list for
  several lines), in species sets, schemes, mechanisms, resonance rows and cycles. `numbers:` now works without
  `steps`, and a cycle's tail species get their number and caption (before, a number there was not drawn).
- Row labels: `label:` on the first step or a `new_row` step draws "Initiation", "Propagation" … left of its row,
  the labels sharing one margin.
- Text markup: `**…**` is bold (a compound number cited in conditions, a cycle label or a caption).
- Cycles: a step `label` can be a list of lines, stacked and centered like a scheme's conditions
  (`label: [alkene coordination, migratory insertion]`); a long label on two lines keeps the circle smaller.
- Lone small species: sulfate, perchlorate, BF₄⁻ and the like are drawn as a cross with their bonds on the axes,
  and a molecule that is one five-, seven- or three-membered ring (Cp⁻, tropylium, a cyclopropylidene) stands vertex up
  with a flat bottom edge, a charged or radical atom on top; before, both came out at odd tilts.
- CDXML: a double bond drawn where ChemDraw would not place it on its own (an η² alkene's second line away from
  its metal, as in Zeise's salt) keeps its side in ChemDraw (DoublePosition); before, ChemDraw centred it onto
  the η line.
- validate.py: a Cu(II) complex with dative ligands (Cu(NH₃)ₙ²⁺) no longer comes out one charge apart on the
  two sides of a curved-arrow step or a resonance pair (its odd d electron was dropped).
- Long bonds: a bond between two labels clipped to a short dash (Cu–NH₃, Pd–Cl, Mn–CO) is drawn 1.25× or 1.5×
  long, with every bond off the same atom alike and a chelate ring scaled whole; a turn of the layout is tried
  first. New species key `long_bonds: auto | off | 1.25 | 1.5`. Haptic legs and wedged coordination ligands
  now use it (an uncrowded leg is a bond length; the dppe chelate and Cu(NH₃)₄ are drawn longer).
- validate.py reports a curved arrow whose head touches a "+" (its stroke may still pass over one).
- Abbreviations: a free phosphine (PPh₃, PCy₃, …) with `abbreviate: [PPh3]` is drawn as one label.
- Polymers: a graft can end in an end group (`repeats: [{atoms, end}]`, e.g. –(CH₂CH₂O)ₘ–CH₃); a graft on a
  methacrylate (a methyl beside it on the backbone atom) is no longer refused.
- validate.py prints a `stereo: <name>: C2 R, C3=C4 E` line per species with stereo (RDKit's CIP labels; `?` where
  the SMILES leaves a centre unspecified), to check against the compound's name.
- validate.py reports a bond that leaves an atom through its own label's H count (an en NH₂ whose N–C bond
  starts at the "H₂" in an octahedral complex).
- Docs: which octahedral slots are trans; a transferred H's partial-bond line isn't turned horizontal; a
  later mechanism step's added reactants need no `over:` and keep their own `orientation`; `show_carbons` for
  ethene; `show_lone_pairs` across resonance contributors; `bracket` with `haptic` and `coordination`.
- Conditions and labels: `_{…}` subscripts several characters (`*k*_{act}`); `_x` still takes one.
- Docs reorganized for use sessions: the spec schema is split into `references/schema/`, one file per feature
  (`scheme-schema.md` is gone), and SKILL.md names the file for each feature. The development docs
  (`style-spec.md`, `lessons.md`, `renderer-spike.md`) moved to `docs/`; error messages no longer cite them.
- A species with `align_to:` a transition state takes its own `orientation:`, as with `align_to:` a haptic or
  coordination complex: nothing aligns to these. It used to be refused as "aligned to" the transition state.
- Propagation loops: `loop: {text: ["M", "*k*_p"]}` on a species draws the small circular arrow of a step that gives
  it back (a RAFT or radical chain's Pn• + M → Pn+1•), over its radical, with its text outside (`smiles:` draws the monomer's structure there in place of "M"); `side` and
  `direction` place and turn it. Its ink counts as the species', so rows and cycles make room for it. In the CDXML it
  is an arc arrow with a caption. New example m7_raft_main (the RAFT main equilibrium).
- Off-cycle branches: `cycle.branches` draws a chain of straight steps off a catalytic cycle, on the line from the
  circle's center through one species: a precatalyst activated into the cycle (Pd(OAc)2 → Pd(0)L2, arrows pointing
  in) or a resting state or deactivation leaving it (arrows pointing out), with conditions beside each arrow. `angle`
  swings a branch off the radial; a crowded branch turns up to 30° or lengthens its arrows by itself, and is reported
  if it still crowds. In the CDXML each branch arrow is a straight arrow with its own step. New example
  m6_heck_precat_cycle.
- Your own styles: `new_preset.py build` records the style probe's version in the preset (`probe_version`). When a
  later release adds a probe specimen that measures a value your preset carried over from ACS, rendering and
  validating with it print a warning naming those values; README "Adding a style" says how to re-save the probe
  and rebuild. A probe saved before the current version is refused with that advice.
- A carbon between two double bonds drawn in line (an isocyanate's N=C=O, CO2, an allene's middle carbon) is
  drawn with its C label: without one, the two bonds read as one long double bond.
- Polymers with several polymeric segments: a unit's `repeats: [{atoms: [...]}]` draws a repeat inside it, nested in
  the unit's brackets (a polyurethane's –(OCH2CH2)m– segment) or, off the backbone, as a graft hanging below it with
  its brackets across the branch; `crosslink: {polymer, bond}` joins a second chain drawn below the first. Inner
  repeats take ChemDraw's round brackets (parentheses; `shape: square` for square ones). The CDXML nests the inner
  bracketed groups, and crosslinked chains with one subscript share a group of four brackets. New example
  m7_polymers_2.
- Atropisomers: `axial: [{axis: "1-2", config: Ra}]` (Ra / Sa or P / M) draws a biaryl as ChemDraw does, each half
  marked as a ring seen in perspective (a bold edge with a wedge on each side, the bold double's second line kept),
  the marks put where RDKit reads the requested configuration, so they follow flips, turns and alignment. BINOL-type
  halves are drawn mirror images with the axis vertical (`ortho: anti` for the biphenyl look); BINOL phosphoric
  acids and molecules with two axes work too. New example m1_atrop.
- Bridged bicyclic cages: a SMILES species with a bicyclo[2.2.1], [2.2.2], [3.2.1] or [3.3.1] cage (camphor,
  tropanes, cocaine, quinuclidine, DABCO) is drawn on ChemDraw's templates in the chairs' perspective, the bond in
  front at the crossing whole; the drawing shows the SMILES stereo (exo / endo, the enantiomer). `bicyclic: flat`
  draws norbornane and bicyclo[2.2.2]octane flat (norbornane's bridge as two wedges); `bicyclic: false` keeps
  RDKit's layout. New example m1_bicyclic.
- A bond passing behind a nearer atom's label stops short of it on both sides (quinuclidine's N).
- A sharp corner between two bonds (under about 29°) is drawn to its point, as ChemDraw draws it, instead of cut
  off (SVG `stroke-miterlimit`); the CDXML fragment box includes it.
- Chairs: `chair: true` draws a fused pair of six-membered rings (trans- and cis-decalin, steroid rings
  A/B) as two chairs and a spiro pair as a chair with a pentagon or a second chair; `rings:` picks the
  pair. `chair: {boat: true}` draws a boat. New example m1_chair_2.
- Alkyl formulas C2H5, C3H7 … (CnH2n+1, n ≥ 2) stay in order when the bond leaves to the right (C6H13–Ph,
  not H13C6–Ph), as ChemDraw shows them; CH3 and other formulas still reverse (H3C–, EtO2C–).
- Interacting catalytic cycles: `cycles:` (named cycles) with `links: [{mesh: [a, b]}]` draws two or more
  cycles whose meshed steps are one event (Sonogashira's transmetalation, a photoredox SET), the meshed arcs
  touching; the cycles may turn opposite ways or the same way, `arrange: row | column`. A species made in one
  cycle and used in another is drawn as a tail of each. New examples m6_sonogashira_cycles, m6_photoredox_cycles.
- Rich text: `^` sets a charge on a whole label as a superscript (`Ru(bpy)3^2+`).
- Catalytic cycles: arrow ends and tails are spaced from the drawn structure (its convex outline), not its
  bounding box, so a structure met at an empty corner of its box no longer sits far from its arrow; the circle's
  size is unchanged. A cycle whose tails can't fit lengthens its arrows.
- Haptic complexes: `haptic: [{metal, atoms | ring}]` on a species draws η² alkenes (a line from the C=C),
  η³ allyls (an arc and a line) and η⁵ / η⁶ rings in perspective with an ellipse (ferrocene, CpML₃,
  (arene)Cr(CO)₃), the ligand written as its own SMILES fragment. Half-sandwich legs form a piano stool; the
  η line is cut where it passes behind a ring. CDXML: ChemDraw's multi-attachment η bonds, oval graphics and
  arcs. New examples m1_haptic, m6_tsuji_trost_cycle.
- Aromatic circles: `aromatic_circles: true` on a species draws each aromatic ring with a circle instead of
  alternating double bonds (example m1_aromatic). Not in steps with curved arrows or resonance.
- Coordination geometry: `coordination: [{metal, shape, ligands}]` on a species draws a metal's ligands at
  fixed directions: linear, T-shaped, square planar, tetrahedral, trigonal bipyramidal and octahedral, with
  wedges and hashes from the metal. The ligand order picks cis / trans and Δ / Λ; chelates such as bpy and dppe
  take two cis slots. New example m1_coordination.
- A hashed bond that starts at a label (a metal) starts its hash lines at the label, as ChemDraw does: short
  hashed bonds such as Pd(PPh₃)₄'s get their first, short line back, and piano-stool legs one more line.
- CDXML: a CO ligand on the left of its metal (drawn "OC") now opens in ChemDraw as "OC"; before, ChemDraw
  showed "CO", with the bond reaching the O.
- A bond from a metal label no longer ends in the gap between its letters (Pd's right-hand leg under the P).
- An O, N or other heteroatom with one H written as an atom (`[CH3:5][OH+:3][H:4]`, `[H:5][OH:4]`) now
  draws all its H's as bonds, as a carbon already did: before, the rest stayed in the label ("OH"), and the
  drawn H's bond could run into it. Water written with one mapped H draws as H–O–H.
- A curved arrow from a reagent over its reaction arrow no longer leaves its lone pair sideways to squeeze
  flat between the reagent and the arrow: when no ordinary arc is clean, it now leaves the pair square, as
  an S or C from the pair on the other side.
- A curved arrow from a reagent over its reaction arrow onto a species before it now passes between the
  arrow's tail and that species (an S, as ChemDraw users draw it) instead of swinging round the arrowhead
  or crossing the arrow. Tangent arrows can have a long tail handle and a short head handle, and may bend
  a little more tightly.
- Curved arrows keep at least 0.64 pt (×1.0) from lone pairs and radicals other than the ones they leave;
  a loop that grazed a pair goes round it.
- Curved arrows from a double bond drawn with an offset second line start beside that line (the π bond),
  inside the ring for a ring C=C; two fishhooks from one π bond may both start there.
- Fishhooks that meet where a bond forms may come from either side (they had to share one); at a plus
  sign they still share a side, so both heads end at the same spot.
- validate.py reports an arrow that leaves its lone pair more than 30° off square, or passes too close to
  a lone pair or radical.
- A fishhook from a ring C=C onto an exocyclic bond (phenoxy's C=C → C–O) now leaves inside the ring and
  crosses the ring bond to reach it; the radical whose fishhook meets it is drawn on the other side of the
  forming bond (below O in phenoxy), so the two come in from opposite sides.
- `tail_side` on a radical's arrow now moves the radical to that side (if free); before, it only picked
  among the drawn radicals.
- Curved arrows are planned anew: every arrow, hooks included, is one curve chosen among candidates by one
  cost, and one clearance rule judges the planner's choice and validate.py's report alike. Many arrows
  change shape: fewer kinks and detours, shallow S curves where a deep arc used to swing wide, loops that
  turn no tighter than ChemDraw's, and both arrows of a ring π bond starting from its inner line.
- An arrow from a bond always starts out pointing away from it; it crosses its own double bond only by
  doubling back, which the planner avoids where it can.
- **Breaking:** the arrow overrides `shape` and `curvature` are replaced by `approach: top|right|bottom|left`
  (the side of the target the head comes in from) and `bulge: 0.1-2` (the handle lengths × this; smaller is
  flatter). A spec that still uses the old keys fails validation with a message naming the new ones. A
  `bow` override that matches the default now draws exactly the default arrow.

## 1.0.4 (2026-12-09)

- A species aligned to one that differs only in bond orders along a chain (an iminium and its enamine)
  now keeps all its atoms where the reference had them: before, the match stopped at the changed bonds and
  the far side was laid out afresh, sometimes turned over (a proline enamine's CO2H on the other side,
  with a wedge in place of a hash).
- Species drawn side by side (a spec without `steps`) sit farther apart, at the pitch a '+' between
  them would give, so neighbouring Lewis structures no longer read as one drawing; `layout:
  {species_gap: <pt>}` sets the gap. Each is centered on its atom positions, so charge labels above
  one structure no longer drop it below its neighbours' atom rows.
- A neutral donor whose groups compose into one label (PhNH2 on Pd: `<-Nc1ccccc1` with
  `abbreviate: [Ph]`) no longer fails with "Explicit valence for atom # 0 N, 4": the label keeps its
  dative bond to the metal, in the SVG and in the CDXML nickname.
- A structure turned automatically no longer clips a bond between two labels to a stub (σ-allyl
  Pd⁺(PPh3)2: a 0.7 pt P–Pd line): the next-best turn without one is taken, and a product aligned to a
  reactant is turned instead of pinned when pinning leaves a stub. An explicit `rotate` is kept as given.
- A random copolymer whose neighboring units' side-group labels collided across the slashed bond
  (poly(acrylamide-*co*-acrylic acid): NH2 on HO) now mirrors those side groups so the labels point outward.

## 1.0.3 (2026-12-07)

- A structure with rings stacked across its middle (2-chloro-3-phenylpyrazine or 3,3'-diphenyl-2,2'-bipyrazine
  drawn upright, 4-methylbiphenyl at its automatic tilt) is centered on the arrow, not hung from one of its rings,
  which a tie left to rounding noise (in a row where every structure has a ring; also resonance rows and cycles).

## 1.0.2 (2026-12-07)

- `bond_lengths` on a polymer's bond between units (a random copolymer's slashed bond) or to an end
  group keeps the bond's rise, so the units stay level, and the length sticks: it used to be reset to
  `crossing_stretch` with the extra rise kept. No project preset is needed to lengthen that bond.
- A label on a bond that is vertical up to layout noise (a rotated SMILES layout) keeps its first
  glyph on the atom: `Nu` above a vertical bond no longer hangs 3.6 pt to the left, and a vertical
  benzyl radical reads ĊH2, not H2Ċ.
- `front:` takes atom ids (map number, else 1-based index), so a molfile without map numbers can
  name a bond to draw in front; validate's crossing message names both bonds' atoms and the
  `front:` entry that accepts a crossing drawn on purpose.
- validate: a SMILES species with a bridged ring system that comes out scrambled (camphor, cocaine,
  morphine, reserpine's lactone) says to draw it as a molfile, the bridge in perspective.
- `wedge_on` no longer refuses two stereocenters whose default marks sit on exactly the bonds it
  names (a penicillin amine with CO2t-Bu abbreviated was reported as "not a stereocenter"); when no
  mark on the named bond works for a real stereocenter, the error now says so instead.
- validate: a label clash of a drawn H (`show_h`) suggests leaving it out; its center's wedge or
  hash already shows the stereo.
- A hashed bond into an unlabeled atom with other bonds (a CO2H or ester carbon, a ring or chain
  carbon) stops one hash spacing short of the atom, as ChemDraw draws it; its last hash no longer
  sits on the atom's other bonds (measured in the new hash_end_x* references).
- A ring-fusion H drawn with `show_h` on a species aligned to another one no longer lands inside a
  ring; it goes to the open side of its atom.

## 1.0.1 (2026-12-04)

- The chat skill and the plugin no longer end a reply with a problem report for the skill's
  author; Claude says in a sentence when a drawing needed a workaround or something is left undone.

## 1.0.0 (2026-12-04)

The first stable release. It gathers the work of milestones M1–M7 (0.1.0–0.5.0).

### Stability

- A spec that works on 1.0 keeps working on every 1.x release (README "Compatibility";
  `references/scheme-schema.md`).
- Optional `schema: 1` at the top of a spec; a spec that needs a newer schema is refused with an
  error that says so.
- Renamed keys keep working until 2.0, with a `deprecated:` warning from `validate.py`.
- Public Python API for scripts: `build_figure`, `Figure` (`.root`, `.cdxml`), `to_svg`,
  `rasterize` and `load_spec`, imported from `chem_svg_cdxml` (`references/extending.md`).
  Everything else is internal.

### Drawing

- **Structures (M1)** from SMILES in four styles: ChemDraw's ACS Document 1996 at 100 %, 80 % and
  60 %, and a presentation style for slides. Bond lengths, line widths, double-bond spacing and
  label clearance match ChemDraw within 0.1 pt.
- **Labels:** heteroatom labels with H counts and charges, NH with its H beside, above or below;
  abbreviations (groups, formulas, ligands, your own definitions) that reverse when the bond
  leaves to the right; free anions (TfO⁻, AcO⁻, …) as one label; generic atoms (X, R, Z).
- **Salts:** "·HCl" and similar after a structure or inside an amine's label, or a hydrohalide on
  a tertiary amine N as its ion pair (R₃N⁺–H with a free Cl⁻); display only.
- **Charges:** plain or circled signs, multiple charges (2+), display texts (+3), oxidation states;
  bracketed ions ([NH₄]⁺, [SO₄]²⁻) with the overall charge at the ']'.
- **Lewis structures** of small acyclic molecules: bonds as lines, shared pairs or assigned
  electrons, with VSEPR shapes (up to seven domains: interhalogens such as ClF₃ and IF₇).
- **Chairs:** single six-membered rings as chairs, axial/equatorial from the SMILES stereo;
  ChemDraw-style gaps where bonds cross.
- **Schemes (M2):** reaction, equilibrium, retrosynthetic (⇒), no-reaction and multistep arrows, conditions with sub- and
  superscripts, plus signs, bold compound numbers, aligned products, rows wrapped to a width
  (conditions too wide for the row wrap too).
- **Transition states:** partial and hydrogen bonds, δ+ / δ− and [ ]‡, as ChemDraw draws them.
- **Highlighting:** coloured atoms, bonds and curved arrows (Okabe–Ito palette, CSS names, hex).
- **Mechanisms (M3):** two-electron and fishhook curved arrows, lone pairs, radicals, carbenes and
  nitrenes (singlet or triplet), with electron bookkeeping checked by `validate.py`.
- **Resonance (M4):** structures in brackets joined by ↔ arrows, in multi-row mechanisms.
- **Catalytic cycles (M6):** species around a circle joined by arc arrows, with tails for
  reagents and products, step labels, center text, two-step cycles, any start position and
  several species at one position.
- **Polymers (M7):** repeat units in brackets with a subscript, end groups or bare ends, random
  and block copolymers, wavy chain ends and "n monomer" coefficients.
- **Layout edits:** `flip_about`, `wedge_on` and `show_h` species options; curved-arrow overrides (bow side,
  curvature, shape).

### Output

- Editable SVG with real Helvetica text and named groups; arrowheads as markers, or as separate
  shapes with `--affinity`.
- **CDXML export** of every spec kind (species, schemes, mechanisms, abbreviations, resonance,
  charges and Lewis structures, chairs, cycles, polymers, salts, ⇒ and no-reaction arrows,
  highlighting, transition states, bracketed ions), each checked against ChemDraw
  re-saves.
- PNG previews through resvg, and zoomed crops (`render.py --crops`) for inspection.

### Workflow and installation

- Natural-language workflow (M5): Claude writes a YAML spec, validates it (schema, chemistry,
  electron bookkeeping, overlaps, and each species' molecular formula, checked against an optional
  `formula:`), renders it and reviews the image; benchmark prompts in `examples/benchmarks/`.
- Install as a **claude.ai chat skill** (zip on each GitHub release), as a **Claude Code plugin**
  (this repo's marketplace) or linked into a project folder from a clone.
- New styles from one ChemDraw file (`scripts/new_preset.py`); project-local presets,
  abbreviation files and molfiles.

### Changes since 0.5.0

- A small product whose one end group replaced another (CH₃CH₂Br → CH₃CH₂N₃) aligns to its reactant,
  the new group where the old one was; it was laid out on its own, often mirrored.
- A stereocenter's wedge or hash goes on its acyclic bond to a heteroatom or label when it has one
  (C–OH, C–NH₂, as ChemDraw draws alanine), so a series such as alcohol → mesylate → azide marks the same
  bond; `wedge_on` still decides. Changes m1_smiles (alanine).
- Mechanisms: a reactant without `orientation` whose curved-arrow atoms face away from their partner
  in the row is mirrored to face it (the arrow arched over the whole species). Any `orientation` keeps
  the layout as written. Changes m4_snar and m4_cyclopropanation.
- validate.py's "drawn and never used again; omit it" note skips every product of a step that makes a
  radical (HBr in a radical chain's propagation step); it fired on HBr.
- `render.py --crops` removes the spec's crops from an earlier render in the same folder.
- Docs: SKILL.md's example puts BnBr over the arrow, as its rule says; `numbers:` needs `steps`;
  `rotate` replaces the automatic angle and flips come after it; a no-reaction step's `to` is the product
  that does not form; `[OTBS]` and `[TBS]` both work; Lewis charges need no option; a transition state's
  `formula:` has no charge; a catalytic cycle's list position is only for species that all come back
  (a used-up substrate enters on an `in:` tail).
- A highlighted d-block metal leaves its hydride H black: an explicit H on a metal is a ligand, not
  the metal's own H (a highlighted carbon still colours its drawn H's).
- validate.py: a curved arrow on a map number its step's reactants lack (an unmapped rough intermediate)
  is the usual "no atom with map number" problem; it was a traceback.
- `salt: {atom: n}` on an atom whose label has no free end (a tertiary amine N in a chain, a ring NH)
  no longer draws R₂N·HCl across a bond (chain N) or fails (ring NH). A hydrohalide (HCl, HBr, HI, HF)
  on a tertiary amine N is drawn as its ion pair: N⁺ with an explicit N–H bond into its open gap,
  and a free Cl⁻ beside it. Any other salt goes beside the structure on that atom's side,
  on its baseline.
- CDXML: a random copolymer's slash says it has no arrowheads. ChemDraw had drawn it as an arrow when
  its curve default was an arrowhead.
- `show_h` with `molfile` is an error (the H landed at the molfile's origin, and its wedge stayed
  on another bond): draw the H atom in the molfile.
- A highlighted atom colours its unmapped H atoms too (`show_h`, `[H]`), as it colours the H's in
  its label.
- New examples `m1_show_h` (ring-fusion, chair, aldehyde and highlighted H's) and `m3_sn2_inversion`
  (the wedge on a shown H turning into a hash); the feature matrix has rows for `show_h`,
  `flip_about` and `wedge_on`.
- A preset built before a release added preset sections (your own style from `new_preset.py`, 0.5
  or earlier: no `retro`, `no_reaction` or `ts`) loads instead of failing: the missing values are
  derived from acs1996 by `new_preset.py`'s rules, and render.py and validate.py print a warning
  naming how many values were filled, by section, and saying to rebuild the preset from a new style probe.
- The canvas fits the drawing's exact ink: a curved arrow's curve, not its control points, and
  bond ends without the miter pad. Mechanisms lose up to ~20 pt of empty space at the top or side
  (m3_silver_sn1, m4_cyclopropanation); other drawings shrink by under 0.5 pt at an edge. The
  CDXML moves with the SVG, and render.py's printed size is this box.
- `render.py --maps` writes `<stem>_maps.png` for species-only specs and catalytic cycles too
  (it wrote nothing for them).
- `render.py --crops` on a catalytic cycle also crops its species' charged or dotted atoms, δ
  labels, TS bonds and polymer brackets, and render.py prints a cycle's chairs (axial / equatorial).
- `render.py --cdxml` is gone: the CDXML is written by default (`--no-cdxml` skips it).
- The chat zip and the plugin ship the examples whose molfiles sit beside them (`m3_bf3`,
  `m6_sensitizer_cycle`): the feature matrix's examples for molfiles in mechanisms, resonance and cycles.
- Docs: SKILL.md says how to read one schema section and points to the feature matrix's example
  specs; the matrix and README Limits list the `flip_about`, `wedge_on` and `show_h` exclusions.
- `show_h: [ids]` draws an atom's implicit H's as H atoms, a stereocenter's with its wedge or hash
  (`smiles: "CO[C@H:1]1[C@@H:2]..."`, `show_h: [1, 2]`). The stereo is kept as written, where a
  hand edit to `[C@@:2]1([H])` could invert the center. Not with `lewis` or `polymer`.
- `bracket:` draws a species in square brackets with its overall charge at the ']' top right
  ([NH4]⁺, [SO4]²⁻, cyclopentadienide), bond-line or Lewis: by default the SMILES's net charge
  (`bracket: {charge: "3+"}` overrides it), drawn as atom charges are (2− digits, ⊕ with circled
  charges); the atoms' own charges are hidden unless `atom_charges: true`. In the CDXML the
  brackets are a bracketed group and the charge a free text.
- Without system Helvetica, text is measured and previewed with the system Arial when it is
  installed (Windows, Linux with the Microsoft core fonts) before the bundled TeX Gyre Heros, and
  the SVG's font list asks for Arial second (`Helvetica, Arial, 'TeX Gyre Heros', …`), so a viewer
  on Windows draws the font the layout was measured with.
- A generic label's apostrophe is drawn as a prime: `labels: {6: "R'"}` shows R′ (U+2032) in the
  SVG and the CDXML label text. Without system Helvetica, the bundled `fonts/prime-fallback.ttf`
  supplies the glyph Heros lacks.
- Validate flags a bond clipped to a stub between two labels (under 10% of its length shows, like
  Cu–Br at 30° between `Cu` and `Br`) and suggests a rotation or a molfile.
- A `charge_labels` text on a crowded 4-coordinate centre (chromate's Cr, CrCl4) sits over the
  symbol beside the upper bond, instead of nearer an O or level with a neighboring Cl.
- A SMILES with both mapped and unmapped atoms (`C[C:1](C)(C)[Br:2]`) no longer gives two atoms the
  same id: an unmapped atom whose number is taken by a map gets the next free one. Validate no longer
  confuses the two atoms' bonds (a false "label overlaps bond").
- The style probe (`new_preset.py probe`) adds ⇒, both no-reaction arrows, the SN2 and E2 transition
  states, and a sweep of dashed, partial double and hydrogen bonds at several lengths
  (`presets/probe/dash_sweep.yaml`).
- Transition states draw ChemDraw's dash count (the odd count nearest the span / 1.3 x HashSpacing, measured
  at x1.0, x0.8, x0.6 and presentation): x0.8, x0.6 and presentation take their own dash lengths and
  hydrogen-bond dashes, and presentation its hydrogen-bond width (2.6). A partial double with no substituents
  is drawn as ChemDraw draws it, solid on the axis and dashed beside it, not centered.
- CDXML: a lone HO⁻ or H2O (no bonds, drawn H first) is stored as ChemDraw stores its own (the text
  as drawn, left-justified, the atom on the H), so ChemDraw keeps it as HO⁻ instead of OH⁻.
- Schemes: a species that is one label without bonds (H2O, Br−, HO−) sits on the same baseline as
  its neighbours; its subscripts and charges no longer shift it up or down.
- `validate.py` prints each species' molecular formula (a polymer's repeat unit), and an optional
  `formula:` on a species (`C9H8O4`, `C2H3O2-`, `CH5N·HCl`) is checked against its SMILES or molfile:
  a mismatch names the species, both formulas and the elements that differ. Refused on species with
  generic atoms (X, R, `*`) and on copolymers.
- Lewis structures draw hypervalent halogen centers: interhalogens and polyhalide ions (ClF₃
  T-shaped, BrF₅ square pyramidal, IF₇ with a new 7-domain shape `pbp`, ICl₄⁻), each with its lone
  pairs. A Lewis center's charge sign that would sit on a lone pair takes another gap.
- Highlighting: `highlight: {atoms: [maps], bonds: ["m-n"], color}` on a species, or spec-wide for
  every species with those atoms, and `color:` on a curved arrow. Colours are the Okabe–Ito palette by
  name (default vermillion), a CSS colour name (`red`) or `'#RRGGBB'`. A coloured atom is coloured whole (label, H's, charge,
  dots); a bond with all its lines. The CDXML adds the colours to its colour table (style-spec.md §18).
- Retrosynthetic and no-reaction arrows: `arrow_type: retro` draws ⇒ (from the target to its
  precursors), `no_reaction` → crossed out and `no_reaction_hash` → with two slashes, measured from
  ChemDraw's own tools (style-spec.md §3.8) and exported to CDXML as ChemDraw's arrows; the
  conditions clear the ⇒ shafts and the mark. Not on mechanism steps or in cycles.
- Transition states: `transition_state:` on a species draws partial bonds dashed (a double bond listed
  there solid + dashed), hydrogen bonds dotted, δ+ / δ− labels and the structure in [ ]‡, as ChemDraw
  draws them (ts_x1.0, style-spec.md §19), in a scheme step or on its own. The CDXML uses ChemDraw's
  own bond kinds and bracketed group. Refused in mechanisms, resonance and cycles.
- README "Limits" and SKILL.md "Known limits" list every combination that raises an error and the
  per-species exclusions of `references/feature-matrix.md` (a test keeps README in step with it).
- Charges: a multi-character sign (a `charge_labels` text such as +1 or +2, or
  2+ on a labeled atom) is set as a superscript, snug against the element symbol: top right
  first, then just over the symbol, then top left, then below, whichever is clear of bonds and
  labels and nearer its own symbol than any other label; a bond straight up no longer sends it to
  the lower right (Mn=O, O–Ag). A
  plain or circled sign that would land on an H run or another label moves to the first clear
  spot of the same ranking (style-spec.md §2.2). `validate.py` reports a charge drawn over a label
  or another atom's bond, and a digit charge nearer another atom's label than its own.
- `hν` in conditions, cycle labels and tails is set italic without markup, in the SVG and the
  CDXML (`\hν` keeps it upright).
- A product whose mapped atom only loses a neighbor and keeps its other two bonds at a bent angle
  keeps the reactant's atom positions (diphenyldiazomethane to diphenylcarbene).
- Curved arrows: `electron(n)` onto a bond of n is a hook that leaves along its dot, like `lp(n)`;
  an arrow whose stroke grazes the label of an atom it leaves counts as a clash, and `validate.py`
  reports it.
- Cycles: a tail may give both `species` and `text` (`{species: carbene, text: N2}`): one arrow to
  the structure + the text.
- New errors for combinations that can't be drawn right: a `chair` or `polymer` species as a
  resonance contributor, and a `polymer` species in a step with curved arrows (use a SMILES
  species with `chain_ends`, as `examples/m7/m7_propagation_x1.0.yaml`).
- `kekule` pairs that leave another aromatic ring without its double bonds are an error; that
  ring was drawn saturated (a phenyl as a cyclohexyl).
- Fixed: `triplet: [k]` named the unmapped atom at index k instead of the atom mapped k when both
  existed ("has 0 unpaired electrons").
- Fixed: a molfile with R atoms failed the electron check of a mechanism or resonance step.
- Fixed: a d-block metal at an arrow head (Ag⁺ taking bromide) was drawn with its d electrons as
  lone pairs, and an odd-electron metal ion ([Cu+2]) with a radical dot.
- New examples covering every species feature in every context (`references/feature-matrix.md`):
  `m1_kekule`, `m2_rows`, `m3_silver_sn1`, `m3_bf3`, `m4_carbene`, `m4_resonance_display`,
  `m6_dmap_cycle`, `m6_atrp_cycle`, `m6_sensitizer_cycle`.
- Conditions too wide for the row now wrap instead of stopping with a layout error: lines break
  after ", " or "; " first, then at spaces (never inside a formula, an italic run or parentheses,
  never before punctuation or between a number and its unit), balanced; a step after a row's
  opening reactants wraps to stay beside them. A wrapped stage's later lines line up with its text.
  The CDXML carries the same line breaks. A piece that can't break and is still too wide is an
  error naming the step and the `layout.width` it needs (style-spec.md Open 13).
- SVG: a text run that starts with a space (" (5 mol %)" after Pd(PPh₃)₄'s subscript) keeps it;
  renderers dropped the space and drew the run over the subscript.
- Spec mistakes that used to end in a traceback (or a drawing full of `nan`) are now errors that
  name the key: empty `above` / `below` / `stages` lines, empty `smiles`, an empty number or
  coefficient, text that draws nothing (`"**"`, an empty tail text or polymer label), a NaN or
  infinite number (`orientation.rotate`, `layout.width`, `cycle.start_at`, arrow overrides), a
  quadruple (or other unsupported) bond, and `show_lone_pairs` map numbers on no atom. Internal
  CH₂ / CH labels (`show_carbons`, a molfile alias) are refused with a schema error instead of a
  NotImplementedError. `render.py` prints such an error as one `error:` line and exits 1.
- `[H][H]` draws as H–H (CoordGen gave it no coordinates).
- `validate.py` no longer reports overlapping ink boxes between two lines of one conditions stack
  (H₂SO₄ (cat.) over "3 Å", set at the measured line pitch).
