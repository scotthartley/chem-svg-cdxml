# Style spec: measured conventions (ChemDraw ACS Document 1996)

Every number here was measured from the ChemDraw exports in `reference_renders/chemdraw/` by
`scripts/measure_refs.py`. To reproduce, run `uv run python scripts/measure_refs.py --summary`
for the key table, or `--json build/measurements.json` for everything. No value was filled in
from memory; anything the references don't show is listed under **Open**.

- **Source:** ChemDraw 26.1.0.6801, ACS Document 1996, exported as SVG + PDF + CDXML (2026-10-24).
- **Units:** ChemDraw's SVG says `px`, but 1 SVG unit = 1 pt. The viewBox equals the PDF
  page size in pt for all 10 files.
- **SVG text:** text is exported as real `<text>` (Helvetica). Each label is split into runs
  at size changes: `H`, `2` (7.5 pt), `N`.
- **How ChemDraw draws:** bond lines, wedges, hashes, charge signs and arrow shafts are filled
  polygons. Arrowheads are filled paths plus a 0.05 pt hairline outline. Lone pairs and radicals
  are filled circles. Curved arrows and brackets are stroked paths.
- **Method:** `measure_refs.py` takes atom positions, bond orders, stereo flags and object types
  from the `.cdxml` saved with each export. CDXML maps to SVG by the path transform
  (`svg = cdxml + (e, f)`). Each SVG polygon is assigned to its bond in that bond's frame
  (u along a→b, v perpendicular). Glyph boxes and outlines come from fontTools (system
  Helvetica). Every value is a median over all instances, with the range given when it is
  wider than 0.01 pt.
- **Classes:** **exact** means ChemDraw-generated geometry, measured to 0.01 pt and held to
  the M1 0.1 pt tolerance. **approx** means hand-placed positions (by eye in ChemDraw); they
  are recorded with their spread. Presets use round **placement defaults** for them (0.5 pt
  grid, user decision 2026-10-24), with the measured value kept as provenance.

k = preset scale (1.0 / 0.8 / 0.6). The ×0.8 and ×0.6 files were built with scaled
Document Settings, not Object › Scale. Their CDXML headers show:

| Document setting | ×1.0 | ×0.8 | ×0.6 |
|---|---|---|---|
| BondLength | 14.40 | 11.52 | 8.64 |
| LineWidth | 0.60 | 0.60 | 0.60 |
| BoldWidth | 2 | 1.60 | 1.20 |
| MarginWidth | 1.60 | 1.28 | 0.96 |
| HashSpacing | 2.50 | 2 | 1.50 |
| BondSpacing (% of length) | 18 | 18 | 18 |
| LabelSize / CaptionSize | 10 | 8 | 6 |
| ChainAngle | 120 | 120 | 120 |

## 1. Bonds

| Parameter | ×1.0 | ×0.8 | ×0.6 | Source | Method | Class |
|---|---|---|---|---|---|---|
| Bond length (atom–atom) | 14.40 | 11.52 | 8.64 | m1_set_x*, double_bonds, labels | CDXML atom distance, all bonds (n = 32–36 per file) | exact |
| Line width | 0.60 | 0.60 | 0.60 | all | perpendicular extent of each bond polygon in bond frame (n = 44/file) | exact, **exempt** |
| Double-bond spacing (centerline to centerline) | 2.592 | 2.074 | 1.556 | m1_set_x*, double_bonds, resonance_x* | Δv of the two line polygons (= 0.18 × bond length) | exact |
| Triple-bond spacing | ±2.59 | ±2.07 | ±1.56 | m1_set_x* (propyne) | v of the 3 lines (−s, 0, +s); all three run the full length | exact |
| Ring inner line: inset from each unlabeled atom | 1.497 (1.493–1.501) | 1.198 | 0.899 | m1_set_x*, resonance_x*, scheme_basic_x* | centerline u of the inner polygon's ends, n = 12/file; equals s·tan 30° (1.496 / 1.197 / 0.898) | exact |
| Ring inner line end shape | butt (perpendicular) | | | m1_set_x1.0 | edge vectors of the inner polygon | exact |
| Joins at unlabeled atoms | mitered | | | all | see below | exact |

**Joins.** Each bond end at an unlabeled atom is cut along the bisector of the angle to the
neighboring bond on each side.
- At a degree-2 atom this is a single miter cut, so adjacent bonds share an edge.
- At a degree-3 atom the two cuts meet at the atom center, which gives a pointed end.
- At a degree-1 atom the end is butt, perpendicular to the bond.
- A sharp join keeps its whole miter: ChemDraw draws the 23° corner of a perspective norbornane to its tip (miter
  ratio 5.0, 1.43 pt beyond the atom; bicyclic_x1.0 re-save 2026-12-15, the fragment box agreeing), past SVG's
  default `stroke-miterlimit` of 4. We write `stroke-miterlimit="10"` on a polyline with a join past 4
  (`scene.MITER_LIMIT`; ChemDraw's own limit is unmeasured, 10 a choice) and count the tip in the ink box.
- Overall, the ChemDraw output looks like miter-joined polylines. It does not look like
  separate butt-capped strokes (design.md §3.3 discrepancy, below).

### 1.1 Double-bond placement (source: double_bonds_x1.0, double_bonds_2, m1_set_x1.0, labels_x1.0)

| Case | Ends (degree) | Placement | Second-line insets | Class |
|---|---|---|---|---|
| propene, terminal C=CH₂ | C(2)=C(1) | offset; 2nd line on the substituent side | 1.499 at the substituted end, 0 at CH₂ | exact |
| 2-methylpropene | C(3)=C(1) | centered (v = ±1.296) | both lines run into the C(3) joins | exact |
| (E)-2-butene | C(2)=C(2), substituents on opposite sides | offset; 2nd line on one side (v = −2.589) | 1.496 only at the end whose substituent is on that side; 0 at the other | exact |
| (Z)-2-butene | C(2)=C(2), substituents same side | offset toward both substituents | 1.499 / 1.494 at both ends | exact |
| acetaldehyde (H drawn), acetone, cyclohexanone C=O | C(3)=O(1) | centered | both lines end 5.52 from the O center | exact |
| methylenecyclohexane (exocyclic C=CH₂) | C(3)=C(1) | centered | — | exact |
| nitronium O=N⁺=O | O(1)=N(2), collinear | centered | clipped at both labels | exact |
| (E)-2-butene at 0°, 90°, 180°, 270° | C(2)=C(2), tie | offset; 2nd line at v < 0 of the bond's drawn direction (B→E) every time, toward E's substituent | 1.49–1.50 at E, 0 at B | exact (double_bonds_2) |
| acetaldehyde, H implicit, two orientations | C(2)=O(1) | offset toward the methyl | 1.49–1.50 at C; clipped at O | exact (double_bonds_2) |
| 1-methylcyclohexene, cyclohex-2-enone, 3-methylcyclohex-2-enone | ring C=C with exocyclic substituents | 2nd line inside the ring | 1.49–1.50 both ends, also at degree-3 atoms | exact (double_bonds_2) |
| naphthalene (Kekulé), fused C=C | shared by two 6-rings, 3 double bonds each | v < 0 side (tie) | 1.497 / 1.498 | exact (double_bonds_2) |
| indene, fused C=C | 6-ring (3 double bonds) vs 5-ring (2) | inside the 6-ring | 1.497 / 1.498 | exact (double_bonds_2) |
| indene, 5-ring C=C | ring angle 108° | inside | **1.880 / 1.886** = s·cot 54° (1.884) | exact (double_bonds_2) |

**Rule** (fits every case above):
- **Centered:** a bond whose terminal end (degree 1, or only collinear substituents) faces a
  degree-3 atom or a label is drawn centered; so is a bond with both ends open.
- **Offset otherwise:** the second line goes on the side that holds more substituents. A tie
  (E-alkenes; tetrasubstituted) goes to the v < 0 side of the bond's drawn direction, at any
  rotation, so it follows how the bond was drawn, not the screen.
- **Rings:** the second line goes inside the ring. A bond shared by two rings uses the ring
  with more double bonds (indene: the benzene ring), then the larger ring, then v < 0
  (naphthalene).
- **Insets:** the second line stops on the bisector of the angle to the substituent on its
  side: s·cot(φ/2), i.e. s·tan 30° at 120° and 1.884 at 108° (both measured). No substituent
  on that side: no inset. Labeled end: the label's clip distance.
- **Centered-line ends:** at a degree-3 atom, both lines of a centered bond run on until they
  meet the neighbor bond's centerline (u = −h/tan 60° = −0.748 for h = 1.296). At a
  degree-1 carbon they end square at the atom.

### 1.2 Stereo bonds (source: m1_set_x* (R)-alanine, stereo_x*)

| Parameter | ×1.0 | ×0.8 | ×0.6 | Method | Class |
|---|---|---|---|---|---|
| Wedge sides | linear from half-width LineWidth/2 at the stereocenter (side lines extrapolated to u = 0: ±0.30 at every scale) to 1.5 × BoldWidth / 2 at the drawn end | | | wedge polygon vertices in the bond frame | exact |
| Wedge narrow end | cut along the bisector with the neighboring plain bond on each side, meeting at the atom center (alanine: toward CH₃, not toward the hashed NH₂) | | | narrow-end vertices (0.062, 0.306), (0, 0), (0.298, −0.348) at ×1.0 | exact |
| Wedge wide-end width (wedge ends at an H label) | 3.000 | 2.400 | 1.802 | v extent of the polygon at max u; = 1.5 × BoldWidth | exact |
| Wedge drawn length (to H label) | 8.207 | 6.576 | 4.944 | u range | exact |
| Hash line thickness | 0.60 | 0.60 | 0.60 | perpendicular to each hash's long edge | exact, **exempt** |
| Hash count | 3 | 2 | 2 | polygons in the wedge corridor | exact |
| Hash pitch (center to center) | 2.56 | 3.98 | 2.855 | Δu of hash centers | exact |
| Hash first center u | 2.806 | 2.313 | 1.803 | | exact |
| Hash first near edge u | 2.505 | 2.013 | 1.504 | = HashSpacing | exact |
| Hash last far edge | flush with the drawn end (8.227 / 6.593 / 4.958) | | | | exact |
| Hash lengths | 0.854, 1.927, 3.000 | 0.836, 2.400 | 0.806, 1.801 | v extent per hash; last = 1.5 × BoldWidth | exact |
| Hash outline | each hash is a trapezoid slice of an outline whose half-width runs linearly from LineWidth/2 at u = HashSpacing to 1.5 × BoldWidth / 2 at the drawn end | | | hash vertices in the bond frame | exact |
| Hash count | floor(D / HashSpacing − 0.025) + 1, D = end − LineWidth − HashSpacing; hashes evenly spaced | | | 27 of 27 hashes (stereo_x*: 0.56–2.2 × bond length to CH₃, to OH/NH₂/Cl; m1_set_x*). The step from 2 to 3 lies between D/HashSpacing = 1.997 and 2.05; 0.025 puts the cut mid-bracket | exact |
| Wedge and hash end at a degree-1 unlabeled atom | wide end at the atom (u = L), flat, 1.5 × BoldWidth | | | stereo_x*, 6 lengths each | exact |
| Hash end at an unlabeled atom with other bonds | the drawn end stops HashSpacing short of the atom (u = L − HashSpacing: 2.50 / 2.00 / 1.50), as at the narrow end; count, pitch, last hash 1.5 × BoldWidth and outline follow the rows above with that end. No hash sits on the atom's other bonds | | | hash_end_x* (`wide_end_gap`): 39 bonds, 2–4 other bonds (CO₂H, ester, CH(CH₃)₂, CH₂, =CH, C(CH₃)₃, ring to CO₂H), 0.7–1.6 × bond length; within 0.01 pt | exact |
| Hash narrow end at a label (a metal) | the first hash's near edge is at the label clip, not HashSpacing past it; count, pitch, outline (LineWidth/2 at the clip) and last hash follow the rows above with that start | | | coord_geom_x1.0 (13 hashes at Pd, Ni, Fe, Mo, Co, Ru), haptic_x1.0 (2, at Co and M): count, first length and pitch within 0.001 pt; first near edge within 0.06 pt of our clip | exact |
| Wedge narrow end at a degree-1 atom | flat, LineWidth wide | | | stereo_x* chain wedge | exact |
| Wedge wide end at an unlabeled atom with other bonds | sides keep their slope past the atom until they meet the nearer edge (±LineWidth/2) of the neighbor bond on their side; the end is cut back to the atom center (V notch). A side with no neighbor stops on the line through the other corner and the center. Runs 0.55 / 0.36 / 0.18 pt past the atom | | | stereo_x* (ring carbon, chain carbon), within 0.01 pt | exact |
| Bond beside a notched wedge end | cut along the wedge's end line: when it is the atom's only plain bond (butane) it starts 1.51 pt behind the atom, at the wedge's far corner, filling the notch; in rings the miter fills it | | | stereo_x1.0 (chain and ring carbon) | exact; we start the stroke at the far corner's projection (butt end inside the wedge) |
| Stereo bond into a label | clipped like a plain bond (§2.1) at its axis | | | stereo_x* (OH, NH₂, Cl), m1_set_x* | exact |

Hashes to unlabeled atoms with other bonds: measured in hash_end_x* (2026-12-07, row above). The
hashes do not notch like a wedge; the whole set ends HashSpacing short of the atom.

## 2. Atom labels (source: labels_x1.0, m1_set_x*, mech_basic_x1.0, double_bonds_x1.0, clearance_x*, metals_x*, nh_x*)

| Parameter | ×1.0 | ×0.8 | ×0.6 | Method | Class |
|---|---|---|---|---|---|
| Label font / size | Helvetica 10 | 8 | 6 | SVG `<text>` font-size × matrix | exact |
| Explicit carbon labels (CH₃) | laid out and clipped like any label: C centered, H₃ after it; wedge and hash end flat at the label | | | stereo_x1.0 (wedge and hash into CH₃), within 0.03 pt | exact (terminal CH₃ only; CH₂/CH in chains unmeasured) |
| A carbon between two double bonds in line (N=C=O, O=C=O, C=C=C) | labeled C (no H), laid out and clipped like any label: unlabeled, its bonds read as one long double bond | | | none | unmeasured (user decision 2026-12-15) |
| Horizontal anchor | first letter of the element symbol centered on the atom (advance center = ink center within 0.005) | | | glyph origin from SVG + fontTools advance | exact |
| Centered two-letter symbols | a symbol of two or more letters with no H (Pd, Si, Ru) is centered whole on the atom (advance center within 0.004) when it has three or more bonds, in any directions, or two bonds 165–195° apart, at any orientation (the horizontal case: the user, 2026-10-30; other orientations: the user, 2026-11-25; both confirmed by the centered_label_probe re-save, 2026-12-01: 20 Ru / Si stars, 160° apart not centered, 170° / 190° centered, 3 bonds at 90/210/330°, 0/120/240°, 4 at 60/120/210/330° centered). Otherwise the first letter is, Left, even with two bonds both to the right (probe: 0/90°, 95/330°); only a terminal one is right-justified (-Cl, clearance_x\*). Bond lengths unchanged (14.4 / 11.56 / 8.67). Bond ends at a centered Pd: 6.91 / 7.09 left / right, 5.25 / 5.35 up / down (x1.0); Si 5.29–5.58 | 5.54 / 5.62, 4.21 / 4.25 | 4.16 / 4.26, 3.12 / 3.25 | metals_x\* (Pd crosses, SiMe₄, a terminal Cl), abbrev_2_x1.0 (Si at 30/120/180/270°), `reference_renders/resaves/centered_label/centered_label_probe.cdxml` (`tests/test_square_planar.py::test_label_justification_vs_probe_resave`); the 165–195° window's ends between 160° and 170° are the user's; `draw_mol.centered_label`, `draw_mol.h_side` | exact (our clip model: within 0.1 except straight down from Pd, Open 25) |
| Right-justified labels | when the bonds point right (the same test that puts H on the left), the **last** letter of the element is centered instead: –Cl has C on the atom, Cl– has l on the atom (Br likewise) | | | clearance_x*: Cl/Br at 12 directions | exact |
| Baseline below atom center | 3.586 (3.582–3.591) | 2.869 | 2.156 | glyph baseline − atom y; = 0.3585 × size = cap height / 2 (Helvetica capHeight 1469/2048 = 0.7173 em) | exact |
| H after element (NH₂, OH, NH₃, CH₃) | origin + advance(element) | | | dx of the H origin | exact |
| Left-side labels (H₂N, HO, H₃C) | set right-to-left, contiguous: H₂N gives H at −11.393, 2 at −4.171 from the N origin | | | labels_x1.0, mech_basic_x1.0 | exact |
| NH with H above or below | an NH with two bonds whose open side (opposite the sum of the bond directions) is within 15° of straight up has its H **above** N, within 15° of straight down **below**; from 30° off vertical the H is beside N by the rule above. The same at bond angles 60°, 108°, 120° (aziridine, pyrrolidine at 24 turns, R–NH–R). N stays where it is (first letter centered, usual baseline); the H has N's glyph origin x (±0.003), full size, one line pitch away: **8.342** (8.341–8.342) | **6.650** | **5.017** | nh_x\* (`measure_refs.py --nh`, n=11 above or below and 19 beside per preset); the cut between 15° and 30° is unmeasured, `draw_mol.H_VERTICAL_DEG` = 22.5 | exact (neutral NH only; charged N, NH₂, OH, PH unmeasured) |
| Lone atom with H (no bonds) | water is H₂O, right-justified (ChemDraw 26 re-justified our OH₂ on re-save, CDXML gate 2026-10-28); other elements unmeasured (they keep H on the right) | | | m2_equilibrium_x1.0 re-save | exact (O only) |
| Subscript size | 0.75 × label size (7.5 / 6 / 4.5) | | | SVG font-size | exact |
| Subscript baseline drop | 2.30 | 1.84 | 1.38 | = 0.23 × size | exact |
| Terminal label on an offset double bond | moved bond_spacing/2 (1.30) perpendicular to the bond, toward the second line, so it sits centered between the lines; the lines don't move | | | double_bonds_2 acetaldehyde O at 90° and −30° (1.300, 1.377 perpendicular; ≤0.1 along) | exact (×1.0 only; assumed bond_spacing/2 at ×0.8/×0.6) |
| Subscript x | directly after the previous glyph's advance (no gap) | | | | exact |
| Kerning | none observed in labels (runs split at every size change) | | | | exact |

### 2.1 Bond-to-label clearance (source: all references; clearance_x*: H, I, Cl, Br, F, OH, NH₂ at 12 directions × 3 presets)

Every line of a multiple bond stops at the same axial distance (vertical C=O: both lines and a
single C–O end 5.519 from the O center at ×1.0).

**Rule (refit 2026-10-27, `measure_refs.py --fit-clip`).** Take the element glyph outline as
drawn, shifted by (−0.01, +0.03) pt. Keep only the parts within ±0.195 × label size of the bond
axis (edges clipped to that band); a **horizontal** bond keeps the whole outline. The bond stops
1.0075 × MarginWidth beyond the furthest point of those parts along the bond.
- **Fit:** all 783 bond ends are within 0.1 pt (worst 0.094, rms 0.044; 669 ends, rms 0.045
  when fitted on 2026-10-27; the re-run of 2026-11-01 gives the same parameters). These are all
  lines, wedges and hashes into labels in every reference, at every direction and preset, except
  the references `measure_refs.CLIP_FIT_EXCLUDE` leaves out: nh_x\* (ends 6–9° off the axes,
  Open 28), metals_x\* (straight down from Pd, Open 25) and chair_x\* (a rear bond cut at a
  crossing, §14.2). With all of them the fit drifts (n=1051, 56 over 0.1).
  In the 2026-10-27 set: horizontal, 220 ends, worst 0.072 with the whole outline; angled, 449, worst 0.098 with the band.
- **Why horizontal bonds differ (abbrev_x*, 2026-10-27):** a horizontal bond into T (TMS) or
  A (Ac) stops beyond T's bar and A's foot, both outside the band: 2.44 / 0.65 pt further out
  than the band model at ×1.0, −0.02 with the whole outline. The same rule fits –F (bond
  leaving rightward, the former known exception). At 30° and steeper the band is needed
  (I, Cl, Br corners in clearance_x*). The references have no bond between 0° and 30°; the
  switch at 15° (`draw_mol.HORIZONTAL_CLIP_DEG`) is unmeasured.
- **Why a band:** this is the glyph's extent along the bond, limited to what lies near the
  bond's path.
  - **Round glyphs (O):** identical to a convex-hull ray model.
  - **Flat-sided glyphs:** a bond passing an H, N, I or F corner obliquely stops beyond the
    corner, so it gets the 1.2–1.75 × margin "outliers" of the earlier hull model.
  - **Narrow glyphs:** an I or l beside the path is ignored.
- **Former exception (resolved 2026-10-27):** F with the bond leaving rightward stopped
  0.31–0.41 pt beyond the band model (F's top bar). The horizontal rule fits it.
- **Noise floor:** nominally identical geometries in one file differ by up to 0.05 pt
  (m1_set_x0.8 OH at 30°: 4.199–4.268).
- **Superseded:** the 2026-10-24 fit (offset (−0.02, +0.03), band for every direction; 396 of
  399 within 0.1 pt, F rightward excepted); the M1 hull model (1.025 × margin, hull shift (−0.05, +0.08)), and the
  provisional box for oblique H/I/N. It mispredicted F, I and Br by up to 1.2 pt and Cl/Br
  bonds to the right by 4.7 pt (right-justification, §2).

| Measurement | ×1.0 | ×0.8 | ×0.6 | Source | Class |
|---|---|---|---|---|---|
| Bond end, vertical bond into O from below (C=O and C–O) | 5.518 (5.469 in labels_x1.0) | 4.433 | 3.300 | m1_set_x*, double_bonds, labels | exact |
| Bond end, 30° bond into O / OH | 5.27 (5.23–5.30) | 4.225 | 3.194 | m1_set_x*, labels | exact |
| Bond end, horizontal bond into N from the left (NH₂, NH₃⁺, O=N) | 4.50–4.55 | 3.659 | 2.719 | m1_set_x*, labels | exact |
| Bond end, explicit H at 30° / 60° | 5.907 / 6.099 | | | double_bonds_x1.0, resonance_x1.0, clearance_x* | exact |

### 2.2 Charges (filled bars; source: labels_x1.0, m1_set_x*, resonance_x*, mech_basic_x1.0)

| Parameter | ×1.0 | ×0.8 | ×0.6 | Method | Class |
|---|---|---|---|---|---|
| ⊕ / ⊖ bar length | 3.935 | 2.733 | 1.798 | polygon bbox | exact (not proportional to k). **Not followed:** by user decision (2026-10-24), presets scale it with the label size, 3.935 × k = 3.148 / 2.361 |
| Bar thickness | 0.50 | 0.50 | 0.50 | polygon bbox | exact, **exempt**, ≠ line width |
| On an unlabeled C (resonance σ-complex) | center 3.84 from the atom, on the bisector of the largest angular gap (33°, 147°, −91° for gaps bisected at 30°, 150°, −90°). **Default 4.0** | 3.24, at −0.4°, −179.6°, −90.5° (the side carbons are **not** on the 30°/150° bisectors). **Default 3.0** | 2.87, same angles as ×0.8. **Default 3.0** | resonance_x* | placement default (`charge.unlabeled_distance`, `nonlinear`: each preset from its own measurement, user decision 2026-10-25); the bisector is used at every preset (Open 15) |
| On a labeled atom with a bond within 60° of the upper right and none near the upper left (HO⁻ drawn O–H) | mirrored: center − element ink box top-left = (−x, y) of the row below | | | — | rule (user review 2026-10-24); unmeasured (`charges.CHARGE_CORNER_DEG`) |
| On a labeled atom with free upper right (O⁻, N⁺) | center − element ink box top-right: (+1.98, −1.10) O⁻; (+1.55, −2.40) N⁺ ×1.0; (+2.05, −1.45) ×0.8; (+1.78, −1.33) ×0.6. Measured ×1.0 mean (+1.77, −1.75); × k = (+1.42, −1.40) / (+1.06, −1.05) (the measured ×0.8 / ×0.6 offsets belong to ChemDraw's smaller signs; see §7 item 6). **Default (+2.0, −2.0)** | (+1.5, −1.5) | (+1.0, −1.0) | labels_x1.0, m1_set_x* | placement default (`charge.labeled_offset_x/_y`; auto-placed, varies by context) |
| On a labeled atom with bonds near both upper corners (nitro N⁺ in a ring compound) | the first lower corner with no bond within 60° (lower right, then lower left; offsets mirrored down); if every corner has a bond within 60°: the first with none within 45° (m1_set_x*: N⁺ with bonds at 0° and 180° keeps the upper right, as ChemDraw); else on the largest gap's bisector, the corner offset's length beyond the element ink box | | | — | rule (M4, nitration); unmeasured (`charges.CHARGE_CORNER_MIN_DEG`, Open 16) |
| On an unlabeled C that draws a lone pair or radical (ring carbanion with an arrow from its pair) | the dots keep the largest-gap bisectors (§4.2; the charge does not count as a direction); the charge takes the direction inside the largest bond gap, every 5°, whose ink clears the dots and the atom's drawn bond lines the most, at `unlabeled_distance` or 0.5 pt steps beyond it (up to +2.0) until some direction clears by 1.0; ties go nearest the bisector | | | — | rule (inbox 2026-10-26); unmeasured (`charges.CHARGE_DOT_CLEARANCE`, `CHARGE_DOT_STEP_*`, Open 16) |
| On a labeled atom that draws lone pairs or radicals (HO⁻, Br⁻, bisulfate O⁻ in m3_sn2, m4_nitration) | the corner is chosen as above; the sign then moves out along that corner's diagonal (straight up for NH₃⁺ / single-atom HO⁻) in 0.5 pt steps, up to +2.0, until its ink clears the dots and the atom's drawn bond lines by 1.0 (`CHARGE_DOT_CLEARANCE`); a charge without dots keeps its corner | | | — | rule (user decision 2026-10-26); unmeasured (`draw_mol.Drawer._charge_clear`, Open 18) |
| Every sign | nearer its own atom (center to atom position) than to any other atom (digits, free text in the CDXML, and a sign with no clear spot of its own are excepted: rows below): a corner that fails moves on; with no corner left, the largest bond gap's bisector (equal gaps within 1°: the one nearest the upper right), the center as far from the element ink box as a corner's (user review 2026-10-29: measured along the ray instead, the ring came within 0.07–0.81 pt of the N; now 1.64 / 1.20 / 0.78, as the corner signs; the user's by eye 1.42 / 1.46 / 1.58) | | | — | rule (phase 4b gate, 2026-10-28: ChemDraw binds each sign to the nearest atom on open and resets its charge; nitromethane's corner ⊕ sat 9.66 pt from =O, 10.04 from N). The user placed that ⊕ in the upper-right gap (charges_lewis_x\*). `draw_mol.Drawer._nearest_atom`, `_charge_gap_direction`; `tests/test_cdxml_resonance.py::test_signs_sit_nearest_their_atom` |
| Circled ⊕ / ⊖ (`charges.circled`, `circled_charges`) | the plain bars plus a ring of `circle_radius` (stroke center), stroked at `bar_thickness`: **3.59** | 2.89 | 2.24 | charges_lewis_x\* (ChemDraw's CirclePlus / CircleMinus, all four per file; stroke 0.5; `measure_refs.py --charges-lewis`) | exact ring, copied (user decision 2026-10-28). Placement stays our rule (user decision 2026-10-28; the user's by-eye positions vary): the starting position moves out by the ring's extra reach beyond a plain sign; a circled sign always runs the clearance search (labeled: along the corner diagonal; unlabeled: the largest-gap search above). ChemDraw's bars inside the ring here: 3.93 / 3.27 / 2.60 (it sizes symbols from their CDXML box; §13.4) |
| Multiple charges ("2+", "2−") and `charge_labels` texts ("+3") | digits in the label font at `digit_scale` × label size (**0.75**, = `ratios.superscript_scale`), ink `digit_gap` (**0.5**) from the bars, in the written order, the whole centered on the sign position and vertically on the bars; never circled. Positions move out by the extra width / height and run the clearance search | | | — | unmeasured (user decision 2026-10-26, Open 18). ChemDraw has no multiple-charge symbol: charges_lewis_x\*' Fe²⁺ is typed into the label as a superscript; the user prefers our digit + drawn sign (2026-10-28) |
| Digits on a labeled atom (`charge_labels` texts and oxidation states such as +1, +2; 2+), outside Lewis structures | a superscript, ranked: (1) snug right of the element symbol, its ink 0.5 after the symbol's (`CHARGE_SUP_GAP`), the digits' baseline raised `ratios.superscript_raise_per_size` × label size above the symbol's (as richtext raises H3O⁺'s +); (2) over the symbol's right half, its ink bottom 0.5 above the symbol's ink (a neighbor's label beside it: m6_atrp_cycle's Br–Cu–L); (3) over the symbol, moved right in the same steps off a bond straight up (a crowded 4-coordinate centre: chromate's Cr, CrCl₄); (4)–(6) the same three mirrored to the left; then centered below and the lower corners. Each is raised (lowered, moved aside) in 0.25 pt steps up to 4.0 (`CHARGE_SUP_STEP_PT`, `CHARGE_SUP_EXTRA_PT`) before the next is tried. A spot is taken when its ink clears the atom's own dots and bonds, other labels, the atom's own H run and other atoms' bonds by 0.5 (`CHARGE_SUP_CLEARANCE`) and lies nearer its own symbol's ink than any other label's by 0.25 (`CHARGE_SUP_OWNER_MARGIN`, `Drawer.charge_label_owner`; a tie is the neighbor's; validate reports one nearer another label). No spot clear: the rules above. Digits are free text in the CDXML (§13.4), so the nearest-atom rule does not bind them | | | — | rule (user reviews 2026-12-02: top right, then top left, then below; multi-character signs strongly prefer the top right; round 2: tight to the symbol, like a superscript, never reading as a neighbor's; inbox 2026-12-02: a crowded Cr's +6 had fallen back to the corner rules, nearer an O); unmeasured except the raise (`draw_mol.Drawer._ranked_charge_spot`, `_label_charge_spots`) |
| A plain or circled sign whose rule place runs into ink (a label's H run, another atom's label or bond) | the same ranked spots, its ink 0.5 clear of the other ink (`CHARGE_INK_CLEARANCE`) and 1.0 of its own dots and bonds; first only spots nearest its own atom, then any (visual first: m3_silver_sn1's oxonium ⊕ sat on the H of HO; the H above and two methyls leave the O no clear spot of its own, so it takes the upper right, nearer a methyl, and ChemDraw binds it there on open). `validate.py` reports a charge whose ink overlaps a label or another atom's bond (`label_checks.check_labels`) | | | — | rule (user review 2026-12-02); unmeasured (`draw_mol.Drawer.charge_center`, `charge_ink_gap`) |
| NH₃⁺ (H on the right) | ⊕ centered above the N: center − atom = (+0.03, −7.43). **Default 7.5** | 6.0 | 4.5 | labels_x1.0 | placement default (`charge.above_label`) |

## 3. Schemes (source: scheme_basic_x1.0 / x0.8 / x0.6, scheme_multi_x1.0 / x0.8 / x0.6)

Method: `uv run python scripts/measure_refs.py --scheme` (per preset, medians over both
references; `_scheme` assigns each caption to an arrow by horizontal overlap, then nearest in y,
and groups structures into rows). Exact text positions come from ChemDraw's SVG run origins and,
within runs, its PDF glyph origins (`measure_refs.pdf_char_origins`).

### 3.1 Arrows (exact)

| Parameter | ×1.0 | ×0.8 | ×0.6 | Method | Class |
|---|---|---|---|---|---|
| Reaction arrow shaft width | 0.60 | 0.60 | 0.60 | shaft polygon | exact, **exempt** |
| Arrowhead length (tip → back corners) | 6.00–6.01 | 6.00 | 5.98–6.00 | fill path in the arrow frame | exact, **exempt** |
| Arrowhead half-width | 1.58 (1.55 / 1.60, ChemDraw is asymmetric) | 1.575 | 1.569–1.575 | | exact, **exempt** |
| Arrowhead inset (tip → notch on axis) | 5.25–5.26 | 5.25 | 5.23–5.25 | | exact, **exempt** |
| Arrowhead back edge | cubic corner → notch, controls at the corner and at (notch, ±0.4375 × corner offset) | same | same | path data, all 16 heads | exact (`ratios.arrow_back_control_per_half_width`) |
| Arrowhead hairline outline | 0.05 stroke over the fill | | | | exact |
| Shaft end | 5.20–5.21 from the tip (runs into the notch) | | | | exact |
| CDXML arrow attributes | HeadSize 1000, ArrowheadCenterSize 875, ArrowheadWidth 250 (= 10, 8.75, 2.5 × LineWidth) | | | | exact |
| Arrow bounding-box center | 0.25 / 0.20 / 0.155 above the axis (the asymmetric head) | | | CDXML BoundingBox | exact |

**Arrowhead variants** (source: arrows_large_x1.0; `measure_refs.py --equilibrium`). The table
above is the **standard** head (HeadSize 1000 / ArrowheadCenterSize 875 / ArrowheadWidth 250).
The **large** head is HeadSize 1500 / 1313 / 375, set in ChemDraw's arrow settings: the same
shape, with the same shaft, hairline and back-edge control ratio (0.4375, all large heads):

| Parameter | Large, ×1.0 | Method | Class |
|---|---|---|---|
| Head length | 9.000 (forward, ↔, half heads) → **9.00** | fill path | exact (`arrow.heads.large`) |
| Half-width | 2.30 / 2.35 (asymmetric, as the standard head), mean 2.325 → **2.325**; half heads 2.30 / 2.35 | | exact |
| Inset | 7.875–7.878 → **7.88** | | exact |
| Shaft end from tip | 7.825–7.828 → **7.83** | | exact |

Default (user decision 2026-10-27): reaction, equilibrium and ↔ arrows take the **large** head at
×1.0 and the standard one at ×0.8 and ×0.6 (`arrow.default_head`); a spec's `arrow_head`
overrides it. No reference has a large head at ×0.8 or ×0.6: those presets copy the ×1.0 values
(`assumed_exempt`; head geometry is exempt at every measured size; Open 19). Curved-arrow heads
(§4.1) are unchanged.

Encoding: the head is an SVG `<marker>` on the shaft's end (`render.py --affinity` expands it into
a separate filled path, as above). The geometry is the same either way.

### 3.2 Text (exact)

| Parameter | Value | Method | Class |
|---|---|---|---|
| Conditions and numbers size | = caption size (10 / 8 / 6) | | exact |
| Runs | ChemDraw starts a new SVG run at every word, size and style change; each starts at the previous origin + advance (no kerning across a boundary) | run origins, all captions, 0.1 pt | exact |
| Kerning within a run | applied: bold "11" steps 5.562 − 0.547 (×k); every other measured pair matches Helvetica's kern table | PDF glyph origins | exact (closes Open 6) |
| Subscript (K₂CO₃, Pd(PPh₃)₄, CH₂Cl₂, H₂O) | 0.75 × size, baseline dropped 0.23 × size | | exact |
| Superscript (H₃O⁺) | 0.75 × size, baseline raised 0.3586 × size (3.586 / 2.869 / 2.152) | | exact |
| Italic (*n*-BuLi) | separate run, `font-family="Helvetica Oblique"` `font-style="italic"` (CDXML face 2); n advance 5.562, no kerning across | scheme_multi_x1.0 only: the ×0.8/×0.6 files have an upright n | exact |
| Line pitch, no subscripts | size + 0.05 (10.05 / 8.05 / 6.05) = hhea ascent + descent (1.0 em) + 0.05 | | exact |
| Line pitch, subscript on the upper line | + 0.775 / 0.575 / 0.433 | 1,4-dioxane/H₂O (4:1) → 90 °C, 12 h | approx (one pitch per preset; Open 9) |
| … and on the lower line too | + a further 0.15 / 0.15 / 0.10 | PhB(OH)₂ → Pd(PPh₃)₄ | approx (Open 9) |
| Compound number | Helvetica Bold at caption size | | exact font |

### 3.3 Placement (hand-placed in the references; round defaults)

The references' positions here were set by eye in ChemDraw, so their medians are provenance,
not rules: presets use round defaults on a 0.5 pt grid, each preset rounded from its own
measurement (user decision 2026-10-24; preset `placement:` list). The spacing keys
(`arrow_gap`, `plus_gap`, `number_gap`, `row_gap`, `conditions_above/below_baseline`) are
instead round ×1.0 values chosen by the user, with ×0.8 / ×0.6 (and presentation_x1.0) at
k × the ×1.0 value on the 0.5 pt grid (user decision 2026-11-30). `conditions_below_baseline`
gives the same visible gap as above: axis → baseline = shaft half-width 0.3 + gap G + cap height
(Helvetica 7.17 at 10 pt) below, 0.3 + G above; G ≈ 5 gives 5.5 / 12.5 (visible 5.2 / 5.03). Structures and '+' sit on
the arrow axis: ChemDraw's 0.25 offset is the center of its asymmetric arrowhead's bounding
box, and our head is symmetric.

| Parameter | Default ×1.0 / ×0.8 / ×0.6 | Measured ×1.0 | ×0.8 | ×0.6 | Range at ×1.0 (n) | Preset key |
|---|---|---|---|---|---|---|
| Arrow length = max(min, widest line + 2 pad + head inset) | min 40 / 31.5 / 23.5 | 39.5 | 31.6 | 23.72 | 39.5–112.5 (6) | `arrow_min_length` (shortest reference arrow) |
| Conditions pad (tail → first origin; end of advance → notch, widest line) | 2.5 / 2.0 / 1.5 | 2.33 | (1.505) | (0.752) | 0.82–6.04 (10) | `conditions_pad`; ×0.8/×0.6 from ×1.0 × k (their text overhangs: ChemDraw scaled text about its anchor) |
| Conditions horizontal | advance center on the tail → notch midpoint | median offset −0.28 (advance), −0.13 (ink) | | | −1.28 to +0.58 (13) | rule |
| Multistep stages ("1." above, "2." below; n stages: first ⌈n/2⌉ above, rest below, user decision 2026-10-28): ink left of each line after the tail | 3.0 / 2.5 / 2.0 | 3.195 | 2.553 | 1.921 | 3.192 / 3.197 | `multistep_indent` |
| Above: axis − last baseline | 5.5 / 4.5 / 3.5 | 5.444 | 4.361 | 3.278 | 3.89–7.18 (6) | `conditions_above_baseline` |
| Below: first baseline − axis | 12.5 / 10.0 / 7.5 | 11.638 | 9.312 | 6.982 | 11.36–12.61 (6) | `conditions_below_baseline` |
| Structure vertical: ring centers (rows where every structure has a ring; else ink centers) above the axis | 0 / 0 / 0 | 0.25 | 0.20 | 0.155 | ring −0.25 (19); ink −0.25 to −0.30 (3) | `center_above_axis` |
| Plus sign: text "+", regular, caption size; ink center above the axis | 0 / 0 / 0 | 0.25 | | | −0.251 to −0.254 | `center_above_axis` |
| Gap, structure ink ↔ arrow ends | 10.0 / 8.0 / 6.0 | 13.11 | 10.47 | 7.82 | 10.26–22.03 (12) | `arrow_gap` |
| Gap, structure ink ↔ plus ink | 10.0 / 8.0 / 6.0 | 15.96 | 12.78 | 9.59 | 2.26–18.27 (4) | `plus_gap` |
| Gap at a '+' that fishhooks meet at (a mechanism step's `between(a,b)` with a and b on either side of it), so a short S fits | 16.0 / 13.0 / 9.5 (the plus_gap before 2026-11-30) | 15.96 | 12.78 | 9.59 | | `meeting_plus_gap` (user decision 2026-11-30: at 10 the Br· fishhook of m3_radical_propagation had no room for an S) |
| Compound numbers: ink-centered under the structure (≤ 0.006, one at 0.5); one baseline per row; row's lowest structure ink → tallest number's ink top | 5.0 / 4.0 / 3.0 | 6.709 | 5.314 | 3.945 | 6.39–6.87 (11) | `number_gap` |

Notes:
- Captions under species (C18; unmeasured rule, user decision 2026-12-17; no reference has one): the
  caption's lines follow the compound number, each ink-centered under the structure, stacked at the
  conditions' line pitch (§3.3); a species with a caption and no number puts its first line on the
  numbers' baseline, and the row's tallest first line sets that baseline. Regular weight, caption
  size; `**…**` bold. No new preset keys (`number_gap`, the line pitch). CDXML: a one-line caption is
  a Left `<t>` as a number; several lines one centered `<t>` (a `<t>` per line with a sub- or
  superscript), as conditions (§13.1); gate phase 23.
- Row labels (C19; unmeasured rule, user decision 2026-12-17; no reference has one): regular caption
  text left of the row, a list stacked at the line pitch and left-aligned; the blocks left-aligned in
  one margin whose widest block ends `arrow_gap` before the rows' leftmost ink; each block's ink
  center `center_above_axis` above its row's axis, as a '+' (the first line's baseline on the axis
  sat visibly high). The margin counts in the wrap width. CDXML: a Left `<t>` (LineStarts for
  several lines); gate phase 23.
- Structure vertical, stacked rings (unmeasured rule, user decision 2026-12-07; no reference has
  one): a structure whose rings straddle its ink center sits by its ink center when the nearest
  ring on the other side is less than 2.5× as far as the nearest ring (`row.RING_STRADDLE` = 0.4,
  a tie included), not by one ring.
- Above/below placement by **baseline**, not ink: row 1 of scheme_multi has K₂CO₃, LiAlH₄ and PCC
  on one baseline although their ink bottoms differ by 2.3 pt.
- Formula text typed in ChemDraw (K₂CO₃, LiAlH₄, PCC, CH₂Cl₂) is stored as a one-node fragment;
  `measure_refs` treats it as a caption (`Doc.text_frags`).
- Abbreviations (OMe, OBn) are `NodeType="Fragment"` nicknames (Ph, Bn, Et, Ac, silyl:
  `Nickname`): one run of rich text on the label baseline. See §3.5.

### 3.4 Multi-row schemes (source: scheme_wrap_x1.0 / x0.8 / x0.6)

Method: `uv run python scripts/measure_refs.py --wrap`. Each structure, arrow and caption joins
the row of the nearest arrow axis (compound numbers: the row above them). A row's ink is the
union of its structure ink, arrow boxes (axis ± head half-width) and caption ink. The drawing
is 1 + 2 → 3 → 4 / → 5 → 6 → 7 (scheme_multi row 1 plus a Wittig and a hydrogenation). Every
distance in the ×0.8 / ×0.6 files is the ×1.0 value × k (ratios 0.8005 / 0.6005), so this is
**one hand placement**, scaled by ChemDraw.

| Parameter | ×1.0 | ×0.8 | ×0.6 | Class |
|---|---|---|---|---|
| Break | row 1 ends on a structure (4); row 2 starts with a bare arrow (→ 5); 4 is not repeated | same | same | rule (user decision 2026-10-25): break only between steps; every later row starts with a reaction arrow, so the scheme visibly continues |
| Row alignment | left: row 2's first arrow tail is at row 1's left ink edge (−0.004) | −0.007 | −0.012 | rule (user drawing) |
| Row widths (ink) | 360.1 / 377.2 (row 2 wider by 17.0) | 288.3 / 301.9 | 216.3 / 226.5 | (follows from the content) |
| Row gap: row ink bottom (incl. numbers) → next row ink top (incl. conditions) | 34.73. **Default 25.0** | 27.80. **Default 20.0** | 20.86. **Default 15.0** | placement default (user decisions 2026-10-25, 2026-11-30: ×1.0 chosen, scaled k × ×1.0; `scheme.row_gap`); hand-placed, n = 1 |
| Row gap: structure ink → structure ink | 48.41 | 38.76 | 29.07 | approx (here row 2's top is structure 6, not conditions) |
| Axis pitch | 142.37 | 113.97 | 85.49 | approx (depends on the structures) |
| First arrow of row 2 | 39.5, PCC / CH₂Cl₂ (= `scheme_multi` and `arrow_min_length`) | 31.63 | 23.73 | ordinary arrow-length rule |
| Overall ink width | 377.2 | 301.9 | 226.5 | (follows from the content) |
| Width limit that triggers a wrap | **504 pt** (7 in, ACS double column) at every preset; the user can ask for another width | | | user decision 2026-10-25 (`scheme.wrap_width`, `assumed_exempt`: not k-scaled); `layout.width` in a spec overrides |

**Conditions wider than the row** (no reference; rules by user decision 2026-12-01, Open 13; no
new numbers: line pitch, `conditions_pad`, `multistep_indent` and the head insets as in §3.2–§3.3):

| Rule | Detail | Class |
|---|---|---|
| When | a step's unit (its arrow, conditions and products, with what must stay on its row: a mechanism step's reactants, a bracket) wider than `layout.width` on a row of its own; or a step after a row's opening reactants that doesn't fit beside them (first tried, so the reactants don't sit alone on a row; if its conditions can't wrap that narrow, the step starts the next row and wraps to fit there) | rule (user decision 2026-12-01) |
| How long the arrow may be | the arrow's length minus the unit's excess over the width; each conditions line (above, below, each stage) that needs more (§3.3 length rule: line + 2 pad + head insets; stages: indent + line + pad + insets) wraps | rule |
| Where a line breaks | after ", " or "; " if those alone are enough, else at any space; never inside an italic run (`*…*`), parentheses or brackets ((5 mol %), (4:1)), or a formula (no spaces); never so a line starts with punctuation (°C, a ")"); never after a bare number at a plain space (90 °C, 12 h stay together). The fewest lines, then the narrowest widest line with that many (balanced, not greedy) | rule |
| Stacking | the lines of a wrapped string are ordinary condition lines: centered on the arrow, the §3.2 line pitch (with its subscript increments), stacked upward above and downward below; above the arrow, a mechanism step's reactants over the arrow stay above all of them. A wrapped stage's later lines are left-justified at the stage's text, after "1. " (hanging indent) | rule (unmeasured) |
| Too wide anyway | if a piece that can't break needs more than the arrow may have: error naming the step, the piece and the `layout.width` it needs | rule |
| CDXML | the same lines: a centered caption with a "\n" at each break and LineStarts (§13.1; one `<t>` per line when a line has a sub- or superscript, as before); a wrapped stage's later lines are Left captions of their own at their indent | rule |

Notes:
- Arrow ↔ structure gaps in this file: row 1 10.27 (n = 4), row 2 12.48 (n = 5). Both are within
  the §3.3 range; `scheme.arrow_gap` is unchanged.
- Conditions sit as in §3.3 (above 4.50–5.75, below 11.36–12.50); compound numbers share one
  baseline per row (3 is 0.18 pt high, by hand).

### 3.5 Abbreviations (source: abbrev_x\*, abbrev_2_x\*, ligands_x\*, metals_x\* at ×1.0 / 0.8 / 0.6)

Method: `uv run python scripts/measure_refs.py --abbrev` (2026-11-03 for abbrev_2_x\* and
ligands_x\*). abbrev_x\*: 21 labels on a benzene ring, bond leaving the label to the left (ring
on the right) and to the right, plus OMe, CO₂Me and NO₂ at ±30°. abbrev_2_x\*: about 30 more
groups and formulas the same way (OTf, OTs, OMs, OTBS, OTIPS, OBz, OPiv, OMOM, OTHP, OPMB, NHBoc,
NHTs, NMe₂, N₃, SPh, SO₂Ph, CHO, CO₂*t*-Bu, B(OH)₂, Bpin / pinB, SnBu₃, Boc, Ts, Cbz, Fmoc, Me,
*t*-Bu, *i*-Pr, *n*-Bu, Cy, Mes, *p*-Tol), ring NTs (an N-tosyl pyrrolidine turned in 60° steps:
Ts beside, above and below N), OTBS / NHBoc on vertical bonds, OTf / NHBoc at ±30° and ±150°.
ligands_x\*: PMe₃, PCy₃, P(*t*-Bu)₃, P(*o*-tol)₃, L, Lₙ, OAc, Cl, Br, dppf, XPhos and IPr round a Pd
(both justifications, above and below). metals_x\*: PPh₃. ChemDraw justified every label
itself (`LabelJustification`); the CDXML keeps the key text in both forms and the SVG shows the
reversed one.

The labels are rules, not a list (`abbrev.py`; registry `src/chem_svg_cdxml/data/abbreviations.yaml`,
plus a spec's `abbreviations:`). Groups (Me, Boc, TBS) are named substituents; formulas (OMe,
CO₂Me, PPh₃) are labels on their attachment atom; text labels (L, Lₙ, dppf, XPhos, IPr) have no
chemistry.

| Rule | ×1.0 | ×0.8 | ×0.6 | Class |
|---|---|---|---|---|
| Bond leaving to the left or vertically | key text left-justified, **first** glyph's advance center on the atom: −0.005 to +0.004 (all four references) | −0.005 to +0.005 | −0.005 to +0.005 | exact |
| Bond leaving to the right | reversed text right-justified, **last** glyph's advance center on the atom: −0.003 to +0.003 | −0.005 to +0.005 | −0.004 to +0.005 | exact |
| Baseline below atom center | 3.582–3.590 | 2.864–2.874 | 2.147–2.157 | exact (= §2) |
| Anchor (`abbrev.anchor`) | the attachment element's glyphs when the text starts (reversed: ends) with its token (OMe, MeO: O; MeO₂C: C; Bu₃Sn: Sn; NTs: N), else the end glyph (Ph: P / h; TMS: T / S; N₃ reversed: the ₃) | | | exact |
| Bond clip | §2.1 on the anchor glyphs at ChemDraw's own place (below). Model − end: −0.09 to +0.06 (abbrev_x\*), −0.09 to +0.12 (abbrev_2_x\*, not counting ring NTs's ends 3° and 9° off the axes), −0.08 to +0.08 (ligands_x\*, not counting dppf above Pd) | −0.09 to +0.08 | −0.09 to +0.09 | exact |
| Count subscript at the centered end | N₃ and P(*o*-tol)₃ right-justified: the ₃ drawn as if full size (text ends where the full-size 3 centered on the atom would: advance center +0.698 / +0.697); ChemDraw's own place (bond clip, CDXML p) has the ₃ centered | +0.552 / +0.558 | +0.419 / +0.421 | exact |
| Letter subscript at the centered end | Lₙ right-justified (typed italic subscript): ₙ centered as drawn, +0.002 | +0.005 | +0.005 | exact |
| Kerned first glyph | Ts left-justified: T drawn with its plain advance centered (−0.004); ChemDraw's own place centers its kerned advance (T\|s −1.11 at 10 pt: +0.55), which the bond clip (model − end −0.08 with it, +0.47 without) and the CDXML label (p, box +0.55) use | −0.02 with it (+0.46) | +0.03 (+0.30) | exact |
| Ring NTs (two bonds) | the NH rule (§2): Ts beside N (NTs / TsN by the bonds' x sum), or on the line below / above N when the open side is within 15° of vertical, its origin x on N's (0.00); pitch below 8.342 (= `label_h_line_pitch`), above 8.542 (`label_tail_above_pitch`) | 6.650 / 6.800 | 5.017 / 5.117 | exact, n = 1 each |
| Runs | split at style and script changes, as in conditions: MeO \| ₂ \| C, *t* \| -Bu | | | exact |

**Reversal** (`abbrev.reverse`): the key's tokens in reverse order, also inside parentheses.
Tokens are matched longest first against the group names, then element symbols (case-sensitive),
then italic-prefixed names (*s*-Bu); digits after a token or `)` are its count. A one-token
label stays as it is. An entry's `reversed:` overrides it (Bpin → pinB: pin bridges both O, so
it is no group). An alkyl formula CnH2n+1 with n ≥ 2 stays in order (C6H13–; alkyl_left_x1.0,
2026-12-14: ChemDraw reads C2H5 … C8H17 as nicknames; CH3 still gives H3C; n > 8 unmeasured), its
last glyph the anchor (bond end and label box within 0.07 of ChemDraw's). `tests/test_abbrev_grammar.py` holds every right-justified text ChemDraw shows
in the four references and alkyl_left_x1.0:

| Key | ChemDraw | Key | ChemDraw | Key | ChemDraw |
|---|---|---|---|---|---|
| OMe, OEt, OBn, OPh, OAc | MeO, EtO, BnO, PhO, AcO | OTf, OTs, OTBS, OTIPS | TfO, TsO, TBSO, TIPSO | NHAc, NHBoc, NHTs | AcHN, BocHN, TsHN |
| OBz, OPiv, OMOM, OTHP, OPMB | BzO, PivO, MOMO, THPO, PMBO | SMe, SPh, SO₂Ph | MeS, PhS, PhO₂S | NMe₂, NO₂, NTs | Me₂N, O₂N, TsN |
| CO₂Me, CO₂Et, CO₂H, CO₂*t*-Bu | MeO₂C, EtO₂C, HO₂C, *t*-BuO₂C | CHO, CF₃, CN | OHC, F₃C, NC | B(OH)₂, Bpin, SnBu₃ | (HO)₂B, pinB, Bu₃Sn |
| PPh₃, PMe₃, PCy₃, P(*t*-Bu)₃ | Ph₃P, Me₃P, Cy₃P, (*t*-Bu)₃P | Ph, Bn, Et, Ac, Me, Cy, Mes, *p*-Tol | unchanged | TMS, TES, TBS, TIPS, Boc, Ts, Cbz, Fmoc | unchanged |
| *t*-Bu, *i*-Pr, *n*-Bu, N₃ | unchanged | Lₙ, dppf, XPhos | unchanged | IPr, P(*o*-tol)₃ | PrI, P(*o*-tol)₃: **ours IPr, (*o*-tol)₃P** |
| C₂H₅, C₃H₇, C₄H₉, C₆H₁₃, C₈H₁₇ | unchanged | CH₃, OCH₃, SiMe₃ | H₃C, H₃CO, Me₃Si | CF₃CH₂, CH₂CF₃, CH₂CO₂Et, CH₂OH, CH₂Ph | H₂CF₃C, F₃CH₂C, EtO₂CH₂C, HOH₂C, PhH₂C |

**User decisions (2026-11-03):** one reversal rule rather than ChemDraw's reading of labels it
can't interpret: IPr stays IPr (ChemDraw: PrI, iodine + propyl) and P(*o*-tol)₃ reverses to
(*o*-tol)₃P (ChemDraw: unchanged). Scope: the user's own definitions plus **composition** below.

**Composition** (`chem.compose`): after groups are collapsed, a heteroatom (not C, not a d-block
metal; uncharged) bonded to collapsed groups and to one or two other atoms becomes one label:
element, H count, then the groups in SMILES order, identical ones counted, a counted group with
a hyphen in parentheses: NHBoc, OTBS, SnBu₃, P(*t*-Bu)₃, ring NTs. A formula entry takes
precedence (CO₂Me stays one entry). Placement as above; two bonds take the NH rule.

**Free anions** (`chem._free_anion`; inbox 2026-11-25, user rule, unmeasured): a heteroatom with
charge −1, no H and one bond, to a collapsed group, becomes one charged label too: TfO⁻, AcO⁻,
TsO⁻, MsO⁻. A formula label not found on a free anion (`abbreviate: [OTf]`, whose `*` side needs
an atom) is retried as its element's groups (Tf), so `[OTf]` and `[Tf]` give the same label. The
O stays the atom: its charge and three lone pairs (`lp(k)` arrows, `show_lone_pairs`). Drawn
right-justified (TfO, the O on the atom); the text beyond the O counts as a bond for the charge
corner and the lone-pair sides, so the sign takes the O's upper right and no dots land on Tf.
CDXML: §13.3 (label with no bonds).

**Text labels** (L, Lₙ, dppf, XPhos, IPr, Ar, or the spec's own without SMILES): drawn on a
stand-in atom (`[*:1]` with `labels: {1: dppf}`), placed by the same rules, no chemistry.

Not matched, by reference (tests list them as known):
- ring NTs's bonds 3° and 9° off horizontal stop 0.12–0.60 pt nearer N than our model (Open 28's
  cut, not emulated);
- dppf above Pd: ChemDraw stops the bond below the p descenders, 1.9 pt farther (x0.8 / x0.6:
  no bond at all); ours clips at d (Open 31);
- *p*-Tol left-justified at ×1.0: 0.12 nearer than the oblique p's outline;
- abbrev_2_x0.8 / x0.6 set *t*-Bu, *i*-Pr, *n*-Bu, *p*-Tol and CO₂*t*-Bu upright (CDXML face 96,
  not 98), and ligands_x0.8 / x0.6 Lₙ's n upright (face 32): ours stay italic (bond ends up to
  0.74 pt apart); several of their fragments also sit 1.3–2.3 pt apart in the CDXML and the SVG,
  so the CDXML diff runs on the ×1.0 files (Open 32).

### 3.6 Equilibrium arrows (source: equilibrium_x1.0 / x0.8 / x0.6, arrows_large_x1.0)

Method: `uv run python scripts/measure_refs.py --equilibrium` (`_equilibrium_entry`: the two
straight shaft polygons along each CDXML arrow and the curved half-head polygon at one end of
each, in the frame of Tail3D → Head3D). Each reference has three rows, A ⇌ B drawn with
ChemDraw's equilibrium tools: balanced, unbalanced favoring products, and the unbalanced arrow
turned around (favoring reactants), each with one line of conditions above and below.
CDXML: `ArrowheadHead`/`ArrowheadTail` `HalfLeft`, `ArrowShaftSpacing` 300, unbalanced
`ArrowEquilibriumRatio` 300.

| Parameter | ×1.0 | ×0.8 | ×0.6 | Class |
|---|---|---|---|---|
| Shafts | two, shaft width 0.60, centered on the axis (center offset ≤ 0.006) | same | same | exact |
| Shaft spacing, center to center | 1.805 | 1.800 | 1.793 | exact, **exempt** (`equilibrium.shaft_spacing` 1.80) |
| Directions | the forward shaft (left of travel: above for a left-to-right arrow) points at the head, the back shaft at the tail | same | same | exact |
| Half head | the outer half of the full head (§3.1, same variant: length, half-width, inset, shaft end from tip all within 0.02 of the full head's), with its tip and notch on the shaft's **inner** edge (0.300 = shaft width / 2 from the center line) and the barb **outward** (`HalfLeft`) | same | same | exact |
| Back-edge control | forward shaft: at 0.4375 × barb from the center line, as the full head (0.437–0.438); back shaft: 0.60 nearer the center line (0.599–0.601; large 0.600) | same | same | exact, **exempt** (`equilibrium.back_control_shift`) |
| Balanced: stagger | each shaft's butt end 0.902 behind the other shaft's tip (ChemDraw's Tail3D / Head3D are the forward shaft's butt and tip; the back tip reaches 0.9 beyond Tail3D) | 0.900 | 0.896 | exact, **exempt** (`equilibrium.stagger` 0.90) |
| Unbalanced: long shaft | Tail3D to Head3D | | | exact |
| Unbalanced: short shaft | centered on the long one (≤ 0.001); butt → notch 1/3 of the long one's: long / short = 3.000 (74.58 / 28.37; large heads 74.50 / 30.08) | 3.000 (59.67 / 23.39) | 3.000 (44.75 / 18.40) | exact (`ratios.equilibrium_long_per_short`) |
| Favoring reactants | the favoring-products arrow turned 180°: the long shaft below, pointing back | same | same | exact |
| Large head | same rules (spacing 1.80, stagger 0.90, shift 0.600–0.601, ratio 3.000) with the large half head (§3.1) | — | — | exact |

Placement (hand-placed; provenance only, user decision 2026-10-27: the existing `scheme`
defaults apply). Our rules, unmeasured: the conditions' baselines are measured from the **outer**
shafts (`conditions_above_baseline` above the forward shaft, `conditions_below_baseline` below the
back one); the lines are centered on the arrow's middle (it is symmetric; ChemDraw −0.4 to −1.6,
by eye); the length is max(`arrow_min_length`, widest line + 2 `conditions_pad` + 2 head insets),
one notch at each end.

| Hand-placed (provenance) | ×1.0 | ×0.8 | ×0.6 | Default used |
|---|---|---|---|---|
| Above: forward shaft − last baseline | 5.00 / 5.25 / 4.75 (large 5.69 / 6.25 / 5.26) | 3.82 / 4.02 / 3.62 | 2.64 / 2.79 / 2.49 | `conditions_above_baseline` 5.5 / 4.5 / 3.5 |
| Below: first baseline − back shaft | 12.36 / 12.11 / 12.61 (large 11.69 / 11.12 / 12.12) | 9.71 / 9.51 / 9.91 | 7.06 / 6.91 / 7.21 | `conditions_below_baseline` 12.5 / 10.0 / 7.5 |

Exact check: `tests/test_equilibrium_vs_chemdraw.py` (our arrows on ChemDraw's, every shaft and
half head within 0.1 pt at all three presets, and arrows_large_x1.0's forward and ↔ heads).

### 3.7 Salts and solvates (no reference: unmeasured; user decisions 2026-12-01)

A species' `salt:` (references/schema/salt.md, inbox 2026-12-01) draws the salt or solvate after a middle dot.
There is no ChemDraw reference: every row is our rule (Open 38).

| Item | Rule | Class |
|---|---|---|
| Glyph | "·" (U+00B7, the label font), no space on either side: "·HCl", "NH2·HCl" | unmeasured (user decision) |
| Text | richtext at the label size: H₂O subscripted, a leading count full size (·2HCl) | unmeasured |
| After the structure: gap | structure ink → "·" ink: `salt.gap` 2.5 / 2.0 / 1.5 (×1.0 / ×0.8 / ×0.6), presentation_x1.0 5.0 (derived) | unmeasured, placement |
| After the structure: vertical | the salt line's ink centered on the structure's ink box | unmeasured |
| In a label | on the end away from the bonds: appended to a left-justified label (NH₂·HCl, NMe₂·TFA), prepended to a right-justified one (HCl·H₂N); the element stays on the atom and the bond clip uses its outline only | unmeasured |
| CDXML, in a label | the node's label `<t>` text, Element and NumHydrogens unchanged: Left "NH2·HCl"; a Right formula label stored as drawn, "HCl·H2N" (ChemDraw reverses "NH2" but shows "NH2·HCl" as stored: phase 8 gate, 2026-12-01); a Right nickname in CDXML order, "NMe2·TFA" (ChemDraw shows TFA·Me2N). ChemDraw keeps the text as drawn but makes a plain-element node Unspecified ("can't interpret this label": no Element or NumHydrogens, so its formula lacks that NH2), as for Bpin (§13.3); the nickname keeps its fragment | gate (re-save 2026-12-01) |
| CDXML, fragment box | the structure's ink and labels only; the whole-structure salt caption has its own `<t>` box | gate (re-save 2026-12-01, within 0.01) |
| CDXML, after the structure | a free caption `<t>` ("·HCl") at the drawn place, after the fragments | unmeasured (phase 8 gate) |
| Ion pair (a hydrohalide on a tertiary amine N with no free end; user 2026-12-04) | N⁺ with an explicit N–H bond into its widest gap (the most vertical of equal gaps), a bond length long; a free X⁻ in the nearest clear spot 1–2 bond lengths from N (`species.ion_pair`, `draw_mol.ion_spot`). CDXML: the H its own node bonded to N⁺ (Charge 1, NumHydrogens 0), X⁻ an unbonded node in the fragment. An NH label with three bonds can't be stored: ChemDraw re-lays it with the H beside N, through a bond, with or without NeedsClean (re-saves 2026-12-04) | unmeasured placement; gate passed 2026-12-04 (m1_salts_x1.0 re-save: every node paired, boxes within 0.02, no label re-justified) |

### 3.8 Retrosynthetic and no-reaction arrows (source: arrows_retro_x1.0, ChemDraw 26.1.0.6801)

Method: `uv run python scripts/measure_refs.py --retro` (`chemdraw_refs/retro.py`: every stroke and bar in the
frame of Tail3D → Head3D). The reference has no text: four ⇒ drawn with ChemDraw's retrosynthetic tool at
HeadSize 600 (the tool's own: ArrowheadCenterSize 600, ArrowheadWidth 150, ArrowShaftSpacing 600) and 1200
(1200 / 1200 / 300 / 1200), each about 35 and 70 pt long; then four no-reaction arrows with `NoGo="Cross"` and
four with `NoGo="Hash"`, at the standard (1000) and large (1500) heads of §3.1, two lengths each.

**⇒ (exact).** ChemDraw draws it from stroked segments, not filled polygons: two shafts and a chevron.

| Parameter | HeadSize 600 | HeadSize 1200 | Class / preset key |
|---|---|---|---|
| Shafts | two, 0.600 wide (= `arrow.shaft_width`), centered on the axis (≤ 0.003), from Tail3D | same | exact |
| Shaft spacing, center to center | 3.609 (n = 2) | 7.218–7.219 | exact (`retro.heads.<variant>.shaft_spacing`) |
| Chevron | two arms from the tip (Head3D, within 0.004), at 45.00° to the axis, each a butt-capped stroke 0.450 wide (n = 16) | same | exact (`retro.chevron_width`) |
| Arm end | 3.609 behind the tip and 3.609 off the axis (n = 4) | 7.218–7.219 | exact (`retro.heads.<variant>.arm_reach`) |
| Shaft end | on its arm (off the arm's line 0.000): spacing / 2 behind the tip, 1.802–1.808 | 3.606–3.612 | exact (rule) |
| Inner legs | each arm's end back along the arm to its shaft's end (collinear: no ink of its own) | same | not drawn |
| Size | spacing = arm reach = 1.003 × HeadSize × LineWidth / 100 | same | |

**No-reaction arrows (exact).** The reaction arrow of §3.1 (shaft, head and hairline as there, within 0.03 of
`arrow.heads`) with a mark of two filled four-corner bars, centered on Center3D (the middle of Tail3D → Head3D,
within 0.003).

| Parameter | HeadSize 1000 | HeadSize 1500 | Class / preset key |
|---|---|---|---|
| Mark size | cross: center lines span 6.016 along and across the axis; hash: bars 6.016 tall (n = 4 arrows) | 9.022–9.024 | exact (`no_reaction.marks.<variant>.mark_size`); = 1.003 × HeadSize × LineWidth / 100 |
| Cross | two bars at ±45.00°, 0.636 wide (n = 8), square ends | same | exact (`no_reaction.cross_width`) |
| Hash | two parallel bars leaning forward (top toward the head) at 63.43° (rise 2 : run 1: run 3.008 / 4.512), 0.604 wide (n = 8), ends cut 2.1° off square (≤ 0.011 pt: ours square) | same | exact (`no_reaction.hash_width`, `ratios.hash_mark_run_per_height` 0.5) |
| Hash spacing | bar centers 3.008 apart along the axis (= size / 2), the pair centered on Center3D | 4.511–4.512 | exact (`ratios.hash_mark_spacing_per_size` 0.5) |
| Ink reach off the axis | cross 3.233, hash 3.133–3.136 | 4.740, 4.637 | (follows) |

**Head variants.** `arrow.default_head` (and a spec's `arrow_head`) picks both: standard is ⇒ 600 and no-reaction
1000, large is ⇒ 1200 and no-reaction 1500. ×0.8 and ×0.6 copy the ×1.0 values (`assumed_exempt`: there is no
retro reference at those sizes, and head geometry is exempt at every measured size; LineWidth is 0.6 in every
ACS file; Open 19). A generated preset (§16) has them × LineWidth / 0.6 (`derived`, unmeasured) until the style
probe has specimens of these arrows.

**Our rules (unmeasured; no conditions in the reference).** No new numbers: the scheme rules of §3.3 apply.
- ⇒: the conditions' baselines are measured from the outer shafts (as an equilibrium arrow's, §3.6: ± spacing / 2
  off the axis); the chevron's back ends (arm_reach behind the tip) take the place of the notch, so the
  conditions are centered on tail → that point and the length is max(`arrow_min_length`, widest line + 2
  `conditions_pad` + arm_reach). The arms reach above the shafts only past the conditions' end.
- No-reaction: centered on tail → notch and as long as a forward arrow's. The mark is on the middle of tail → tip,
  so with conditions it sits 1/2 head inset right of their center. To clear the mark, the baselines are measured
  from the mark's ink (its reach off the axis less half a shaft): the conditions keep from the mark the gap they
  keep from a plain shaft (`conditions_above_baseline` − shaft_width / 2 above). Without that, a subscript or
  descender above (K₂CO₃, py) would run into a large cross.
- Not on curved-arrow (mechanism) steps, not in cycles (no arc form is measured), not in resonance (↔ only):
  schema errors.

**CDXML** (`cdxml_gate.py --phase 10`; matched to the reference within 0.01 by `tests/test_cdxml_scheme.py`):
- ⇒: `<graphic GraphicType="Line" ArrowType="RetroSynthetic" HeadSize>` (BoundingBox Head3D then Tail3D) and
  `<arrow FillType="None" ArrowheadHead="Full" ArrowheadType="Angle" HeadSize ArrowheadCenterSize ArrowheadWidth
  ArrowShaftSpacing>` (`cdxml.retro_heads`); Head3D the tip, Tail3D the shafts' butts. BoundingBox: 0.30 beyond
  Tail3D and beyond arm_reach across (`cdxml.mark_box_pad`), 0.60 beyond the tip (`cdxml.retro_box_tip`).
- No-reaction: a forward arrow's `<graphic ArrowType="FullHead">` and `<arrow>` with `NoGo="Cross"` | `"Hash"`
  after ArrowheadWidth; ChemDraw draws the mark itself. BoundingBox: 0.30 beyond Tail3D, the tip and the mark's
  center lines (mark_size / 2) across.
- `<step>`: a ⇒ step's reactants are its `from` (the target), its products its `to` (the precursors), as drawn.

Gate (re-saves 2026-12-02 in `reference_renders/resaves/phase10/`): arrows_retro_x1.0, m2_retro_x1.0 and
x0.6 come back with the same objects in every step and scheme and only 0.01–0.02 rounding.

Exact check: `tests/test_retro_vs_chemdraw.py` (our arrows on ChemDraw's Tail3D / Head3D, both measured by
`retro_summary`: shafts, chevron, tip, arm ends, heads, every mark bar; all within 0.1 pt, worst 0.04).

Other styles (the style probes, 2026-12-03, §16): applying a style keeps each arrow's HeadSize (600 / 1000), and the shaft
spacing, arm reach, mark size and box pads follow HeadSize x LineWidth exactly (LineWidth 0.6 and 2.16). The strokes don't
quite: the chevron 0.40 and the cross bars 0.566 at x1.0 / x0.8 / x0.6 (arrows_retro_x1.0: 0.45, 0.636, same settings and
attributes; the probes were saved at Magnification 250, the reference at 666), and at presentation (saved at 666) chevron
1.55, cross 2.19, hash 2.17 against 1.62, 2.29, 2.17 by the rule. Up to 0.1 pt; the presets keep arrows_retro_x1.0's
values x LineWidth, and the difference isn't pursued (user decision 2026-12-03).

## 4. Mechanisms and resonance (source: mech_basic_x1.0 / x0.8 / x0.6, resonance_x1.0 / x0.8 / x0.6)

Method: `uv run python scripts/measure_refs.py --mech` (per preset). Dots are ChemDraw's
circle paths. A lone pair is two mutually nearest dots; a single dot is a radical. Its atom is
the nearest atom center, and gaps are measured to that atom's element ink box (fontTools).
Curved arrows are matched to their CDXML `curve` (CurvePoints = in-handle, anchor, out-handle
per anchor) and measured in the tangent frame at the stroke end. mech_basic draws HO⁻ + CH₃Br
with one 2e⁻ arrow (O lone pair → C of CH₃), and tBu–Cl homolysis with two fishhooks from the
C–Cl bond.

### 4.1 Exact (ChemDraw-generated)

| Parameter | ×1.0 | ×0.8 | ×0.6 | Class |
|---|---|---|---|---|
| Lone-pair / radical dot radius | 0.833 | 0.533 | 0.533 | exact; **not k-scaled** (ChemDraw's ×0.8 dots are the ×0.6 size); copied exactly by user decision (`nonlinear`) |
| Lone-pair dot spacing (center to center) | 3.75 | 2.40 | 2.40 | exact, `nonlinear` |
| Curved-arrow stroke | 0.60, stroked cubic Bézier | 0.60 | 0.60 | exact, **exempt** |
| Full head: length / half-width / inset; straight 4-vertex polygon | 4.81 / 1.50 / 4.06 | 4.80 / 1.50 / 4.05 | 4.78 / 1.49 / 4.03 | exact, **exempt** (presets use the ×1.0 values) |
| Stroke end | at the head's notch; the head axis is the stroke's end tangent | same | same | exact |
| Fishhook head: 3 vertices, tip, barb at (−4.81, 1.755), notch at −4.06; barb on the outside of the curve's end | barb 1.755 | 1.739 | 1.734 | exact, **exempt** |
| Curve shape scales with the document | control offset / chord 0.531 (2e⁻), 1.307–1.312 (fishhooks); chord 53.25 / 42.60 / 31.30 (2e⁻), 5.04 / 4.03 / 3.02 (fishhooks) | | | the hand-drawn curve is scaled by ChemDraw, the heads are not |
| Resonance arrow | double-headed, both heads identical to the reaction arrowhead (6.02 / 1.58 / 5.26); shaft runs between the notches; tip to tip 28.80 (= 2 bond lengths) | heads 6.00 / 1.58 / 5.25; 23.04 | heads 5.98 / 1.57 / 5.23; 17.28 | heads exact, **exempt**; length hand-drawn (scaled with the document) |
| Square bracket stroke | 0.60 (stroked, 3 segments) | 0.60 | 0.60 | exact, **exempt** |
| Bracket lip length | 4.007 | 3.212 | 2.417 | exact, scaled by k (× k: 3.206 / 2.404) |
| Bracket → content ink (x gap; above; below) | 5.82; 2.11; 2.20 | 4.63 (4.60–4.66); 1.69; 1.81 | 3.43 (3.37–3.50); 1.26; 1.04 | approx (hand-placed); placement defaults in §4.3 |

Encoding: curved-arrow and resonance heads are SVG `<marker>`s on the stroke (`render.py
--affinity` expands them into separate filled shapes). The geometry is the same either way.

### 4.2 Placement (hand-placed in the references; round defaults)

Each preset is rounded to the 0.5 pt grid from its own measurement (user decision 2026-10-24).
Curvature is dimensionless and gets a round ratio, the same at every preset.

| Parameter | Default ×1.0 / ×0.8 / ×0.6 | Measured ×1.0 | ×0.8 | ×0.6 | Preset key |
|---|---|---|---|---|---|
| Lone-pair gap, dot edge → element ink box | 2.0 / 2.5 / 1.0 | 2.14 (1.60–2.60, n = 10) | 2.29 (1.65–2.51) | 1.06 (0.91–1.35) | `lone_pair.gap` (not k-scaled, like the dots) |
| Radical dot center from an unlabeled atom (tert-butyl), on a largest-gap bisector of the bonds and the sets already placed (a charge on the atom is placed after the dots, §2.2; a lone pair's midpoint sits here too, unmeasured) | 3.0 / 2.5 / 2.0 | 2.79 (31°) | 2.48 (−89°) | 1.80 (−88°) | `radical.distance` |
| Radical on a labeled atom (Cl·): a free side, like a lone pair | `lone_pair.gap` | 1.94 | 1.36 | 1.28 | (rule) |
| Tail from a lone pair: beyond the dots' outer edge, outward | 2.5 / 1.5 / 1.5 | 2.61 | 1.37 | 1.41 | `curved_arrow.tail_gap` |
| Tail from a bond: off the bond axis at the midpoint of the *drawn* bond (a label at either end shortens it; user decision 2026-10-26, unmeasured) | 2.5 / 2.0 / 1.5 | 2.12, 2.82 (tails 2.0–2.5 along the bond from the midpoint) | 1.70, 2.25 | 1.28, 1.69 | `curved_arrow.bond_tail_gap` |
| Two arrows from one bond; a tail beside a double bond's second line | From an offset double bond (the second line on one side), tails start on the second line's side, both of them if two (that side costs like two flips: a clash still outranks it; user review 2026-12-10: m7_propagation's styrene, phenoxy's ring C=C). Other bonds: opposite sides preferred. On the inner side of an offset (ring) double bond the tail starts `bond_tail_gap` beyond the second line. On the same side (used only when the opposite side clashes, or by `bow`), the second tail also moves `bond_tail_gap` along the bond toward its target. A tail on the second line's side when the bow is on the other side must still leave away from its bond and cross back over it, which costs more than starting on the bow side (user review 2026-12-11: rare) | | | | rule (user decision 2026-10-26; unmeasured) |
| Head tip → target element ink box (unlabeled atom: its center); the nearest distance, to the box or one of the atom's dots, whichever is nearer | 2.5 / 1.5 / 1.5 | 2.59 (2e⁻ → CH₃); fishhooks: Cl 1.70, C 2.89 | 1.31; 1.01, 1.58 | 1.30; 0.31, 0.56 | `curved_arrow.head_gap` |
| Arc: control offset / chord | 0.5 | 0.531 | 0.531 | 0.531 | `curved_arrow.curvature` |
| Curve choice: one curve model for every arrow | Every arrow is one cubic, `controls(tail, t0, end, t1, h0, h1)`: it leaves its tail along t0 and reaches its stroke end along t1, handles h0 and h1; a C or an S follows from those directions. The planner generates candidates (landings × exits × handles) and takes the cheapest by one named cost (`Candidate`), checking clearance lazily in order of a lower bound: ChemDraw's arc (a chord of a bond or more) or loop (shorter), and those flatter (× 0.75, × 0.5), cost how far their landing misses ChemDraw's for the chord; any other curve (exits 45°, 30°, 20° off the chord toward the bow, or square ± 15°, ± 30°; handles 1/3, 0.45, 0.25, 0.6 × chord, then the unequal tail / head pairs 1.0 / 0.25 and 0.8 / 0.35 from the user's ChemDraw arrow for fischer_over step 3, issues 2026-12-10) costs a step more, so a good arc stays (user decision 2026-11-05: replace only bad exits). Every curve also pays for an exit more than 30° off square (the pair's or electron's direction, a source bond's normal), its bending energy, its stroke length beyond the chord (a shallow S over a deep arc: user review 2026-12-11), a loop curling past 170° (ChemDraw's turns 168°: user review 2026-12-11), a flipped bow, and a clean route round a reaction arrow's far end (user decision 2026-12-10: fischer_over step 3's S down past the arrow's tail over a C round its head). Ruled out: a lone pair's or electron's exit over 30° off square; a bond's arrow starting out toward its own bond (it may cross it later, doubling back, which costs more than starting on the other side: user review 2026-12-11); a head that doesn't aim, or hides its stroke (under 2 head lengths shown) or that the stroke leaves again; a kink (radius under 0.17 × bond_length; a loop's under 0.035 × chord); a detour (stroke over 1.6 × chord, loops exempt); under 35° of turning; a self-crossing; a fishhook whose end hardly bends. A touch or a broken rule costs 10, a margin shortfall 2.5–9.5 (the clearance row): a clean curve always wins, and with none the cheapest is drawn and validate.py reports it. `plan_step` searches the step's arrows jointly over both bows (depth-first, with the earlier arrows' clearance per branch). Overrides: `bow` keeps only the curves leaving toward that side; `approach: top|right|bottom|left` the landings coming in from that side of the target; `bulge` (0.1–2) scales the handles; `tail_side` picks the pair or radical | as stated | — | — | — | user decisions 2026-11-05 to 2026-12-11 (`mechanism.Planner.candidates`, `Candidate`, `W_*`, `arrow_fit.controls`, `canonical`, `curve_shape`, `TANGENT_*`, `LOOP_*`); unmeasured, no reference contains an S; weights tuned on the gallery |
| Loop (chord shorter than a bond): control offset / chord | 1.3 | 1.311 | 1.310 | 1.310 | `curved_arrow.loop_curvature` |
| Arc handles (in the chord frame, along / offset ÷ chord) | c1 (0.258, 0.987 h), c2 (0.874, 0.770 h): user decision 2026-10-26, smoothed. ChemDraw's tangent angles kept (63.8° and 72.8° off the chord at h 0.531), handle lengths refit (0.584, 0.428 of the chord; ChemDraw 0.592, 0.268) so curvature runs evenly to the head (at h 0.5: 1.3 → 1.8 → 2.2 per chord) instead of dipping mid-arc and spiking at the head (1.4 → 2.1 → 1.5 → 5.1). The arc is 16% taller at one chord (0.33 vs 0.29 of it) | (0.261, 0.531), (0.921, 0.256) | same | (0.288, 0.531), (0.930, 0.264) | `mechanism.ARC_HANDLES` (shape) |
| Loop handles | c1 (1.19, h), c2 (1.45, 0.59 h) | (1.194, 1.311), (1.446, 0.769) | same | same | `mechanism.LOOP_HANDLES` (shape) |
| Hook: an arrow onto a bond next to its source (a bond sharing one atom; lp(n) or electron(n) onto a bond on n; E2's C–H → C–C, a sigma complex's C=C → C–C⁺) | The same curve model and cost, with its own candidates: exits square (the source bond's normal; lp, electron: the dots' direction, so the tail leaves its electrons straight out from the atom: user review 2026-12-02) turned up to ± 45°; landings on either side of the target bond, its normal tilted up to ± 30°; the tail and the tip each also slid 0.25 × bond_length along their bonds away from the shared atom (costs 0.3; inside a ring the slid ends cost nothing and the unslid ones 0.3: ring hooks bow into the ring with both ends slid, user decision 2026-10-27); circular-arc handles (4/3 tan(θ/4) R) at least 0.35, 0, 0.65 or 0.9 × bond_length. Its stroke may pass through its target bond and back (1 per line crossed) and over the shared atom's ring bonds between its source and target (2 per line), not through any other bond; that crossing isn't a clash (`MechArrow.crosses`). A head landing in the gap between bonds its tail sits in, inside the angle between source and target bonds, outside a ring, costs 3: an E2's C–H → C–C goes through the forming π bond and back instead, its head pointing back at the bond and turned toward the shared atom (user choice 2026-10-26, option D; the turn is now what the cost gives, 10°–30°, approved 2026-12-11). These costs reproduce the earlier rules: the chair E2 arc crosses only the C3–C4 ring bond onto the near side of C2–C3 (user decisions 2026-10-29); phenoxy's C3=C4 → C4–O crosses the ring bond C4–C7 (user decision 2026-12-10); the Meisenheimer lp(C⁻) → C–N hook leaves straight off the pair and slides its tip toward N so its stroke shows (user decision 2026-10-29) | | | | rule (user decisions 2026-10-26 to 2026-12-11); unmeasured (`mechanism.Planner.hook`, `HOOK_EXITS`, `HOOK_TILT`, `HOOK_REACHES`, `RING_SLIDE`, `W_SLIDE`, `W_CRAMPED`, `W_CROSS*`, `Planner.ring_swept`, `Planner.ring_center`) |
| Short hooks: minimum stroke (Meisenheimer lp(C⁻) → C–N, where the chord is a few pt and the head hid the stroke) | Every curved arrow must show at least 2.0 × head_length of stroke outside its head (`stroke_shown`); a short hook gets there with a slid tip and a handle of at least 0.35–0.9 × bond_length (the hook row). The excursions and slid arcs of the earlier planner are gone (2026-12-11) | | | | rule (user decision 2026-10-29, rendered 0.5 / 0.65 / 0.8 and 1.75 / 2.0 / 2.5); unmeasured (`arrow_fit.MIN_STROKE`, `stroke_shown`) |
| Lone-pair midpoint distance from the element ink-box center | 6.2–8.0 | | 5.8–5.9 | 3.5–4.5 | (follows from the gap) |
| Charge on O⁻ with lone pairs: center − element ink box top-right | (+3.85, −2.02), moved right past the top pair | (+1.48, −1.25) | (+1.35, −1.18) | | followed in spirit: the §2.2 corner, pushed clear of the dots (§2.2 clearance rule) |
| Dot clearance: a curved arrow's stroke and dots other than its own tail's (the pair or electron it leaves) | 0.4 × margin_width (0.64 pt at ×1.0); closer counts as a clash, and validate.py reports it. margin_width (1.6 pt) was tried and rejected (user review 2026-12-10): it left fischer_over step 3's O–H → O⁺ loop no clean route and re-routed nine specs whose arrows pass 1.0–1.5 pt from their target atom's dots | | | | rule (user decision 2026-12-10; `arrow_fit.DOT_CLEAR`, `arrow_fit.clearance`); unmeasured |
| Lone-pair arrow exit | within 30° (`TANGENT_OFF`) of the pair's direction, else validate.py reports it ("leaves its lone pair N° off square"); an override setting `approach` or `bulge` is exempt; the planner never draws one | | | | rule (user decision 2026-12-10; `geometry_checks.check_mechanism`, `MechArrow.square`); unmeasured |
| Lone pairs on an arrow's target atom | in their usual places; the arrow works around them. The tip keeps head_gap from the dots too, so it ends above a pair, never between its dots (user review 2026-10-24: "end just above"). The head must point into the element ink box without passing through a dot, within 20° of the box's center (`MISS_LABEL_DEG`, inbox 2026-10-26: water's O–H → O pointed at the lower pair); an exact aim at the center is preferred, and among heads that miss, the closest. An unlabeled target's tip may also stand 1.5 or 3.0 pt farther out (`FARTHER`), at a small cost | | | | rule (user review 2026-10-24: "the arrows should be decorations") |
| 2e⁻ arrow from a bond to its own atom (C–Br → Br, hand-drawn) | tail off the bond axis 5.00, tip → Br ink box 1.11; chord 8.73, control/chord 1.34, its c2 on the end point | 3.08, 1.23; 8.85, 0.91 | 4.71, 1.05; 5.87, 1.54 | mech_basic_x* | not followed: inconsistent between presets; `bond_tail_gap`, `head_gap` and the loop shape kept (a hook was tried and dropped, 2026-10-26: lessons.md). Head exact (§4.1, tested) |
| Fishhook to `between(a,b)` (bond forming) | tip head_gap from the midpoint of a and b; with a plus sign there, from a point head_gap past its ink box on the bow side; arrows meeting past a plus sign share a side, so their heads end at one spot; without a plus sign they meet at the midpoint from either side (user decisions 2026-12-10: the shared side kept m7_propagation's styrene arrow off its π bond; dropped for plus signs too, m3_radical_propagation's heads ended above and below the +, not at one bond) | | | | rule (user review 2026-10-24); unmeasured |

Notes:
- mech_basic shows all lone pairs on HO⁻, Br⁻ and Cl·, and none on the neutral molecules.
- The 2e⁻ arrow leaves the top lone pair of O and bows upward over the '+'; it ends pointing
  down onto the C of CH₃. The two fishhooks each start beside the C–Cl bond, one above and one
  below. Each loops back onto one atom (C, Cl), with the barbs on the outside of the loop.

### 4.3 Resonance placement (resonance_x*; hand-placed; round defaults)

Method: `uv run python scripts/measure_refs.py --resonance` (`resonance_summary`). Structure ink
here includes each contributor's charge bars (a charge joins the structure of its nearest
atom): without them the σc gap reads 12.56, because σc's charge sits on its left, facing the
arrow. With them every gap at ×1.0 is 7.68. Bracket gaps are to the stroke center line
(`_brackets`), from the union of all content ink (bonds, charges). resonance_x* draws the
three σ-complex contributors of benzene + E⁺; ChemDraw scaled one hand placement by k.

| Parameter | Default ×1.0 / ×0.8 / ×0.6 | Measured ×1.0 | ×0.8 | ×0.6 | Preset key |
|---|---|---|---|---|---|
| ↔ arrow length, tip to tip | 29.0 / 23.0 / 17.5 | 28.80 (= 2 bond lengths) | 23.04 | 17.28 | `resonance.arrow_length` |
| Contributor ink (incl. charges) ↔ arrow tip | 7.5 / 6.0 / 4.5 | 7.68 (7.680–7.684, n = 4) | 6.11 (5.68–6.15) | 4.55 (3.94–4.61) | `resonance.arrow_gap` |
| Contributor vertical: ring centers on the arrow axis | 0 | −0.002 (n = 3) | −0.002 | −0.002 | `scheme.center_above_axis` (the §3.3 rule) |
| Bracket stroke center ↔ content ink, x | 6.0 / 4.5 / 3.5 | 5.82 (n = 2) | 4.63 (4.60–4.66) | 3.43 (3.37–3.50) | `bracket.gap_x` |
| Bracket top above the content ink | 2.0 / 1.5 / 1.5 | 2.105 | 1.687 | 1.263 | `bracket.gap_above` |
| Bracket bottom below the content ink | 2.0 / 2.0 / 1.0 | 2.204 | 1.808 | 1.042 | `bracket.gap_below` |

Rules (M4; unmeasured, user decisions 2026-10-25, flagged at review):
- The bracket encloses the union of every contributor's ink, **including its lone-pair dots
  and curved arrows** (resonance_x* has neither), plus the gaps above. Both brackets share
  the top and bottom.
- The reaction arrow into a bracket ends `scheme.arrow_gap` before the bracket ink; the next
  step's arrow starts `scheme.arrow_gap` after it.
- Reactants a mechanism step adds (the base of a deprotonation) sit above its arrow, centered
  on tail → notch, their ink bottom `conditions_above_baseline` above the axis (or above the
  step's conditions); the arrow grows to fit them like a conditions line (user review
  2026-10-25: "structures being added to the mechanism should come in above an arrow"). A
  mechanism step's arrow stays on its reactants' row, so that row may end with the arrow and
  the next start with the products.

## 5. Fonts and rasterizer

- **System Helvetica:** `/System/Library/Fonts/Helvetica.ttc` (macOS 26.6.2) contains 6 faces:
  #0 Regular, #1 Bold, #2 Oblique, #3 Bold Oblique, #4 Light, #5 Light Oblique (family
  "Helvetica"). `fontmetrics.py` selects them by name-table family and subfamily.
- **Fallback font:** TeX Gyre Heros 2.004 (GUST Font License), `fonts/texgyreheros-{regular,bold,italic}.otf`
  (italic added in M2, from CTAN, for *n*-BuLi-style runs; Helvetica Oblique is face #2).
  - **Advances:** the max |Δ advance| vs Helvetica at 10 pt is **0.002 pt**, Regular and Bold,
    for C H N O S P F l B r I 0–9 + − ( ). All characters exist in both fonts.
  - **Kerning differs:** Helvetica's legacy `kern` table kerns "11" by −0.737 pt (Bold −0.547).
    Heros GPOS kerns Fr −0.35, FO −0.20, CH −0.10, CO −0.10 (Regular). The max |Δ kern| is
    0.737 pt at "11". This matters for multi-digit compound numbers and condensed text. It
    doesn't matter for ChemDraw-style labels, which split runs at every subscript.
  - **Verdict:** use the fallback only when Helvetica is missing; Nimbus Sans was not needed.
  - Reproduce with `uv run python scripts/compare_fonts.py`.
- **System Arial comes before Heros** (2026-12-03): `fontmetrics.load_face` takes Helvetica, else
  system Arial (`SYSTEM_ARIAL`: macOS Supplemental, Windows, Linux msttcorefonts), else Heros, and
  `svg_writer.FONT_FAMILY` asks for Helvetica, then Arial, so a Windows viewer draws the font measured.
  - **Advances:** identical to Helvetica (max |Δ| **0.000 pt** at 10 pt) for the label set above,
    Regular, Bold and Italic (vs Oblique); macOS Arial 5.x, 2048 upm.
  - **Kerning:** Arial kerns only "11" in the label set, −0.742 pt (Bold −0.552), vs Helvetica's
    −0.737 (−0.547): max |Δ kern| **0.005 pt**. Ink boxes differ: max per-edge |Δ| at 10 pt is
    + 1.16 pt and − 0.98 pt (Bold 1.03, 0.89), then ) t R r 1 at 0.2–0.37 pt; cap height 7.163 vs
    7.173 pt (Bold 7.158 vs 7.197). Layout measures the face in use, so clips and charge signs
    follow Arial's ink; only the SVG drawn with a different font would be off.
  - Arial has the prime ′ (U+2032), so it needs no glyph fallback. `richtext.check_glyphs` still
    requires every character in Heros too, so a spec stays portable.
- **Rasterizer: resvg 0.48.1 via resvg-py 0.5.0** (`chem_svg_cdxml.preview.rasterize`).
  - **Font database:** the rasterizer loads only explicit font files (`skip_system_fonts`).
  - **Pt workaround:** resvg-py rejects root `width`/`height` in `pt`, so `rasterize()`
    rewrites the root size to pixels from the pt viewBox.
  - **Kerning:** resvg applies both GPOS kerning and the legacy `kern` table, and ignores
    `font-kerning="none"`. `fontmetrics` therefore applies the same pair kerning.
  - **Acceptance (`scripts/check_rasterizer.py`):** ink boxes of 11 test runs at 10 pt, 20 px/pt,
    match the fontTools predictions within **0.006 pt**. This holds for Helvetica Regular and
    Bold and for Heros Regular and Bold (tolerance 0.1 pt). M2 adds Helvetica Oblique and Heros
    Italic (worst 0.012 pt), and Oblique through the default font list: `font-style="italic"` with
    our family list picks Helvetica Oblique, not Heros Italic. System Arial Regular, Bold and
    Italic pass too (worst 0.015 pt), alone and through the default family with Helvetica absent
    from the font db (Arial + Heros loaded), where the family list must pick Arial over Heros (a
    Heros prediction misses that render by 0.39–0.48 pt, so the check discriminates).
  - **Bold and italic encoding depends on the editor.** Affinity imports bold and italic only
    from a bare face name in font-family (user checks: 2026-10-24, `Helvetica Bold` and
    `Helvetica Oblique` work, a family list with `font-weight="bold"` / `font-style="italic"`
    imports as regular; 2026-10-26, the face name first in the family list also imports as
    regular). ChemDraw writes `Helvetica Oblique` too. Inkscape and Chrome can't resolve a face
    name and substitute another font (2026-10-26; Safari resolves it). So the default output
    writes the family list with the attributes, and `--affinity` writes the bare face name.
    resvg matches family names only (the TTC family is `Helvetica`), so `preview.rasterize` maps
    the two face names to the family list; the attributes pick the face. Both render alike.
  - **Negative control:** with no fonts loaded, nothing is drawn, so resvg never substitutes a
    font silently. PASS.
  - cairosvg is not usable (libcairo is not installed), and it isn't needed.

## 6. [VERIFY] items

### Resolved
- **§3.2 preset values:** ChemDraw's scaled Document Settings match the design-brief table exactly,
  and line width stays 0.60.
- **§3.2 exemptions:** the ×0.8 and ×0.6 references show these are **not** scaled: line width,
  hash line thickness, arrow shaft width, arrowhead (length, width, inset) and charge bar
  thickness. Charge bar length scales, but not linearly.
- **§3.3 ring inner-line shortening:** s·tan 30° per end (1.496 / 1.197 / 0.898), with butt ends.
- **§3.3 acyclic double-bond rule:** the cases are in §1.1 (C=O is centered when the carbon
  has two substituents; terminal C=CH₂ follows the substituent count).
- **§3.3 wedge wide end:** 1.5 × BoldWidth (3.0 pt at ×1.0) at the drawn end next to a label.
- **§3.3 reaction arrowhead dimensions:** 6.0 × 1.58 (half-width) × 5.25 (inset), exempt.
- **§4.3 Helvetica path and face names:** confirmed on macOS 26.6.2.
- **§4.3 fallback advance deviation:** 0.002 pt max; the kerning difference is noted above.
- **§7 rasterizer:** resvg honors the chosen font file and renders `<text>` within 0.006 pt.
- **§4.3 Affinity import:** confirmed by the user (2026-10-24, M1 SVGs at all three presets).
  Text imports as editable Helvetica at the same position, using `x`/`y` baselines with no
  `dominant-baseline`. The `species-…` groups appear as named layers, bonds are editable
  strokes, and nothing moves. These checks apply to `--affinity` output: Affinity drops `<marker>`
  arrowheads on import and needs bare face names for bold and italic (2026-10-26, lessons.md).

### Resolved by stereo_x*, clearance_x*, double_bonds_2 (2026-10-24)
- **Hash count and spacing** (§1.2): measured on 27 hashes.
- **Wedge and hash wide end at unlabeled atoms** (§1.2): flat at degree 1, notched at
  degree 2–3.
- **Clearance shape** (§2.1): one band model for all elements and directions. Cl/Br
  right-justification (§2).
- **Terminal O on an offset C=O** (§2): centered between the two lines (first misread as a
  hand-moved label).
- **Double-bond side** (§1.1): E-alkene ties, aldehyde C=O, ring bonds with exocyclic
  substituents, fused bonds, and the 108° inset.

### Open (not measurable from the supplied files)
1. ~~**F with the bond leaving rightward** (§2.1).~~ **Resolved (abbrev_x*, 2026-10-27):** horizontal
   bonds clip against the whole glyph outline. Still open: where between 0° and 30° the band takes
   over (`draw_mol.HORIZONTAL_CLIP_DEG` = 15°, unmeasured); a reference with T or F bonds at 10° and
   20° would settle it. The cut makes a bond end step by about 0.18 pt as a bond turns through
   15° (into N: 5.25 → 5.07 at ×1.0). **Accepted (user decision, 2026-10-30):** labels don't
   turn with the bonds, so bond ends vary with direction anyway, and ChemDraw has a cut of its
   own (between 0° and 6°, Open 28); don't smooth it.
2. ~~**Hashes to unlabeled atoms with other bonds**.~~ **Resolved (hash_end_x*, 2026-12-07):** the
   drawn end stops HashSpacing short of the atom (§1.2).
3. **Label-to-label bonds** at angles other than 0° (clearance_x* has HO–OH and H₂N–NH₂ at
   0–90°). They are covered by the band model, but only as single-bond cases.
4. **Charge placement rule** on labeled atoms (auto-placed, context-dependent). Presets use
   round default offsets, (+2.0, −2.0) from the element ink box top-right at ×1.0 (§2.2).
5. ~~**Scaling of mechanism elements.**~~ **Resolved (M3, mech_basic_x*):** curved arrows are exempt; dots are
   0.833 / 0.533 / 0.533 (not proportional to k). **Brackets (resonance_x*, 2026-10-24):** stroke
   exempt (0.60), lips scaled by k, ↔ heads exempt.
6. ~~Bold compound numbers ≥ 10.~~ **Resolved (M2, scheme_multi_x*):** ChemDraw kerns "11" by
   −0.547 × k (its PDF glyph origins), as fontmetrics and resvg do.
7. **Terminal-label shift on offset double bonds** (§2) is measured only for O at ×1.0;
   labels with H (=NH) and the ×0.8/×0.6 presets are assumed to follow bond_spacing/2.
8. **Explicit labels on internal carbons:** where ChemDraw puts the H of a CH₂/CH with bonds
   on both sides (our general rule runs a bond through the H run), and CH₃ at ×0.8/×0.6, are
   not in the references. Internal carbon labels (show_carbons, a molfile alias) are refused with a
   schema error until measured.
9. **Line pitch with subscripts** (§3.2): one two-line pitch per case per preset. The fitted
   increments (upper line subscripted; lower line too) fit both, but a reference with a
   subscript on the lower line only, and lines with parentheses but no subscripts, would tell
   whether the rule is about subscripts or about ink.
10. ~~**Right-justified abbreviations** (MeO–, BnO–).~~ **Resolved (abbrev_x*, 2026-10-27, §3.5):**
    all 21 abbreviations measured in both forms at every preset.
11. ~~**Multistep arrows with more than 2 stages** (where "3." goes).~~ **Resolved by user
    decision (2026-10-28):** the first ⌈n/2⌉ stages go above the arrow, the rest below (3 → 1, 2 /
    3; 4 → 1, 2 / 3, 4), each at the same indent and line pitch; no upper limit. Not in the
    references.
12. **Italic at ×0.8 / ×0.6:** the scaled scheme_multi files have an upright n in n-BuLi, so
    the italic run is measured at ×1.0 only.
13. **Wrapping and width limits** (multi-row schemes, conditions wider than a page column).
    **Resolved (scheme_wrap_x*, §3.4; user decisions 2026-10-25):** break only between steps,
    every later row starts with a reaction arrow, rows left-aligned, row gap 25.0 / 20.0 / 15.0 (2026-11-30; was 34.5 / 28.0 / 21.0),
    wrap at 504 pt (7 in) unless the user asks for another width. ~~Still open: conditions wider
    than the width limit.~~ **Resolved by user decision (2026-12-01): the conditions wrap** (§3.4
    "Conditions wider than the row"); a piece that can't break and is still too wide is an error
    naming the step and the width it needs. No reference: rules, no new numbers.
14. ~~**Placement medians** (§3.3) pool hand placement from two references; arrow gaps range
    10.3–22.0 pt.~~ **Resolved by user decision (2026-10-24):** hand-placed positions are not
    data; presets use round defaults (0.5 pt grid), with the medians kept as provenance.
15. **Charge direction on an unlabeled C at ×0.8 / ×0.6** (§2.2): resonance_x0.8/x0.6 put the
    side-carbon ⊕ at 0° / 180° (3.24 / 2.87 pt), not on the largest-gap bisector used at ×1.0
    (33° / 147°, 3.84 pt). Whether ChemDraw re-placed them on rescaling or by its own rule at
    smaller sizes is unknown. By user decision (2026-10-25) `draw_mol` keeps the bisector at every
    preset. A σ-complex drawn fresh in a ×0.6 document would settle it.

16. **M4 rules not in any reference** (user decisions or defaults, flagged at the M4 review):
    the charge on a crowded labeled atom (nitro N⁺ next to a ring: lower corner or largest gap,
    §2.2); the charge on an unlabeled atom that draws dots (ring carbanion: the pair on the
    bisector, the charge in the clearest direction of the largest gap, §2.2); brackets enclosing the contributors' curved arrows and dots, and ↔ gaps measured
    from contributor ink including its curved arrows (§4.3); structures added above a mechanism arrow
    (reusing `conditions_above_baseline`, §4.3); a lone pair that slides along its side, at most half the side,
    off a bond (×0.6 crowding); the vertical rule per row in mixed rows (ink centers when a row
    has a structure without a ring, so σ-complex rings sit off the ↔ axis next to HSO₄⁻). A
    reference with a mechanism inside a bracket (curved arrows on contributors) would settle
    the bracket and gap rules.

17. **Lewis structures** (§12): ChemDraw has no Lewis tool, so no reference can measure them.
    The lattice layout, `lewis.bond_length` (also the bond-line form's) and the shared/assigned
    dot positions are user decisions (2026-10-26), approved unchanged in charges_lewis_x\*
    (2026-10-28). The VSEPR shapes and off-axis dot rules are user decisions (2026-11-30,
    2026-12-01) from renders; the CDXML round trip of diagonal LonePairs is phase 4b round 2.

18. **Charge clearance, circled signs, multiple charges** (§2.2): ~~no reference has a circled
    ⊕ / ⊖~~ **ring measured in charges_lewis_x\* (2026-10-28)**: `charge.circle_radius` is
    ChemDraw's. Still rules, not measurements: where a circled sign sits (the user placed them
    by eye, inconsistently), the push clear of lone pairs (`charges.CHARGE_DOT_*`), and the
    digits of "2+" (`digit_scale`, `digit_gap`): ChemDraw has no multiple-charge symbol, and the
    user prefers our digit + sign to its superscript label text.

20. **CDXML** (§13): ~~what ChemDraw recomputes on open~~ **resolved by the gate,
    2026-10-28:** it keeps our labels and boxes. ~~Still unknown: whether `cdxml.charge_box_dx`
    (the second BoundingBox point) matters~~ **it does (charges_lewis_x\*, 2026-10-28):
    ChemDraw sizes a symbol from it** (Electron dot radius = dx / 9; the user's CH₂ dots at
    ×0.8 / ×0.6 came out larger for that reason). Circled signs, "2+" and Lewis: §13.4.

21. **Chair equatorial directions** (§14.1): the reference's equatorial bonds at four vertices
    sit on ChemDraw's 15° snap, 0.85–0.98° off the textbook "parallel to the ring bond one
    removed". We copy the reference. Open: whether the user wants the textbook parallel instead.

22. **Chair crossings not in the reference** (§14.2): a rear wedge or hashed bond, an offset
    double or a triple in front, and two crossings on one bond are drawn by rule, unmeasured.
    The label stub (a sliver between a label clip and a gap) is copied from ChemDraw; it is 0.52
    pt at x1.0 and has no x0.8 / x0.6 measurement (those files lack the label).

23. **Carbenes** (§10): carbene pair and triplet dot placement on skeletal carbons and the singlet CDXML
    (`LonePair` + `Radical="Singlet"`) are unmeasured; no reference (user decision 2026-10-29).

24. **Arc arrows** (§15.1): clockwise heads in arcs_x\* are the measured shape rescaled by
    −2.8 to +3.1 % with no pattern found; ours keeps the measured head both ways. Arc equilibria
    (arcs_eq_x\*) are approximate: ChemDraw's clockwise and counterclockwise ones differ by up to
    0.3 pt, its short shaft sits off ±spacing / 2, and x1.0's large balanced ones are glitched
    ellipses (§15.1). CDXML (§15.3): gate passed 2026-10-30.
25. **Bond straight down from a centered Pd** (§2, metals_x\*): our clip model (§2.1) stops it
    0.24 / 0.16 / 0.17 pt nearer the atom than ChemDraw (5.11 vs 5.35 at x1.0); the other
    directions at Pd and Si are within 0.1. A refit with metals_x\* (2026-11-01) does not close it:
    the Pd ends stay 0.16–0.25 off and the other parameters move (offset −0.03, 1.015 × margin,
    band 0.19), so metals_x\* is left out of the fit (`CLIP_FIT_EXCLUDE`).
26. ~~**Ligand abbreviations other than PPh₃** (§3.5).~~ **Resolved (ligands_x\*, 2026-11-03):**
    PMe₃, PCy₃, P(*t*-Bu)₃, P(*o*-tol)₃, L, Lₙ, dppf, XPhos and IPr on Pd, both justifications, three
    presets; PMe₃'s CDXML fragment is ChemDraw's own now.
27. ~~**H above or below an NH / OH** (§2).~~ **Resolved (nh_x\*, 2026-10-30):** an NH's H goes
    above / below N when its open side is within 15° of vertical, beside from 30° (§2). Still
    open: where between 15° and 30° it switches (22.5° assumed), and charged N (iminium NH⁺,
    NH₂⁺), PH and other elements, which keep the H beside.
28. **Bonds just off an axis** (§2.1, nh_x\*): ChemDraw's bonds 6° and 9° off horizontal or
    vertical stop 0.17–0.61 pt nearer N than our model (exactly horizontal matches), and x0.6 has
    three more ends 0.10–0.46 off. **Not emulated (user decision, 2026-10-30):** a ChemDraw
    error; our rings are regular and their bond ends should follow rotation smoothly.
    `tests/test_nh_vs_chemdraw.py` allows these at their measured size (`NEAR_AXIS_KNOWN`,
    `KNOWN`); the other nh_x\* ends stay within 0.1 pt.
29. ~~**Further group abbreviations** (§3.5).~~ **Resolved (abbrev_2_x\*, 2026-11-03):** about 30
    more groups and formulas in both justifications; labels are now rules (registry, reversal,
    anchor, composition), so a label without a reference is drawn and exported too.
30. ~~**Repeat-unit brackets**~~ **Resolved (polymer_x1.0, 2026-11-25):** §17. Open within it:
    no polymer_x0.8 / x0.6 (the polymer keys there are acs1996's x k, `derived:`); the style probe has
    no polymer specimen, so a generated preset derives them too. The phase 7 CDXML gate passed (2026-11-25, §17.1).

31. **dppf above Pd** (§3.5, ligands_x1.0): ChemDraw stops the bond below dppf's p descenders,
    1.9 pt beyond our anchor-glyph clip, and draws no bond at ×0.8 / ×0.6; Lₙ above Pd (its
    subscript n below the baseline) has no bond at any preset, where ours draws a short one. Clipping against the
    whole label fits dppf but not P(*o*-tol)₃ or XPhos above Pd (2.5 / 0.28 pt off), so the rule
    is unknown: a reference with descender labels (dppf, dppp, Tol) above and below a metal at
    several offsets would settle it.
32. **abbrev_2_x0.8 / x0.6 and ligands_x0.8 / x0.6 re-export** (§3.5): their italic prefixes and
    Lₙ's n are upright, unlike ×1.0's, and several fragments differ by 1.3–2.3 pt between the
    CDXML and the SVG. Re-exporting them with italics, from one save, would let the tests hold
    those presets to 0.1 pt and run the CDXML diff on them.

33. **Line width** (§16): **mostly settled by the presentation probe (LineWidth 2.16, 2026-11-06):** hash thickness, shafts, reaction and curved-arrow
    heads and equilibrium offsets are proportional to LineWidth, and the sign rules have a line-width term. Bar thickness has only two points (0.5 at 0.60, 1.75 at
    2.16, measured). Still open until the preset is compared with a ChemDraw drawing outside the probe: `cdxml.arrow_box_pad` and the drawing rules a probe can't test.
34. **Fonts** (§16): Helvetica is hardcoded in `fontmetrics`, `svg_writer`, `preview` and `cdxml_headers`, and
    `new_preset.py build` refuses other fonts. Several `ratios.*` values are probably font-dependent
    (`label_baseline_per_size` is cap height / 2), and the bond-to-label clip fit may be too.
35. ~~**Does applying settings restyle the probe?**~~ **Resolved for x0.8 (2026-11-06):** yes (§16), and the x0.8 probe matches the committed
    preset. **At LineWidth 2.16 and LabelSize 18 (2026-11-06):** yes for bonds, labels and arrows, but signs and dots came out much too large (§16), so they are now drawn fresh.
36. **Short curved arrows with large heads** (§16, presentation_x1.0, 2026-11-07): the Bézier head is 8 x LineWidth long (17.3 pt at 2.16), longer than
    some arrows' chords. In m4_snar's middle resonance contributor, lp(4) → between(4,8) has a 9.2 pt chord and draws as a head on a stub; the bottom
    row's arrows cross OMe and crowd F. Accepted for now (user decision 2026-11-07: a narrow use, easily fixed by hand). A fix would scale the
    hook's reach or shrink the head on short arrows.
37. **Generic labels other than "A"** (§13, inbox 2026-11-25): equilibrium_x1.0 shows only "A" as a
    `GenericNickname` node. Whether ChemDraw keeps Z, X, R, Nu, R' (and a generic label with H, HX) as
    GenericNickname, rather than re-reading them, needs a ChemDraw re-save of an export with those labels. R' is
    written `GenericNickname="R'"` with the label text R′ (U+2032, the drawn prime; inbox 2026-12-02); whether
    ChemDraw keeps that pair, unmeasured, needs the same re-save.
38. **Salts** (§3.7, inbox 2026-12-01): no ChemDraw reference for "amine·HCl". The gap after a structure,
    its vertical place and the in-label order are our rules. A drawing of a few salts in ChemDraw (after a
    structure and in an NH2 label, both justifications) would measure them. Phase 8 gate (2026-12-01):
    ChemDraw doesn't reverse a Right "NH2·HCl" (now stored as drawn, HCl·H2N) but does reverse the
    nickname "NMe2·TFA"; re-save (2026-12-01): both labels display as drawn, the NH2 nodes become
    Unspecified (accepted: display first). A 2HCl inside a label is not yet checked.
39. ~~**Right-justified alkyl formulas** (§3.5, §15.4; gate phase 16).~~ **Resolved (alkyl_left_x1.0,
    2026-12-14, §3.5):** typed right-justified, ChemDraw reads C2H5, C3H7, C4H9, C6H13 and C8H17 as
    nicknames and keeps them in order; CH3 shows H3C and every other formula reverses as our rule does
    (CF3CH2 → H2CF3C, CH2CO2Et → EtO2CH2C, OCH3 → H3CO). `abbrev.reverse` keeps CnH2n+1 for n ≥ 2 (n > 8
    unmeasured); the photoredox example's `reversed: C6H13` is gone.
## 7. Design-brief (docs/design.md) discrepancies (references win)

1. **Bond drawing.** design.md §3.3 says "stroked line, butt caps". ChemDraw draws filled polygons
   with **mitered joins** at unlabeled atoms (bisector cuts, pointed at degree-3 atoms). Butt
   ends occur only at degree-1 atoms, at labels, and on inner/offset double-bond lines. M1
   should reproduce the join geometry, either as polygons or as polylines with
   `stroke-linejoin: miter`.
2. **Wedge shape.** design.md §3.3 says "filled triangle … width `bold_width`". Measured: a
   trapezoid from LineWidth/2 half-width at the stereocenter (cut to a point by the neighbor
   bisectors) to **1.5 × bold_width** at the drawn end, notched at atoms with other bonds.
3. **Hash lines.** design.md §3.3 says "at `hash_spacing`". Measured: the first hash at
   HashSpacing, the last flush with the end, floor(D / HashSpacing) + 1 hashes evenly spaced
   (pitch ≥ HashSpacing). Hash line thickness = line width (exempt).
4. **Label clearance.** design.md says "stop `margin_width` short of the label's glyph box".
   Measured: 1.0075 × margin_width beyond the glyph outline's reach along the bond, counting
   only outline within ±0.195 × label size of the bond axis (§2.1).
5. **Label anchor.** design.md says "element letter's visual center". Measured: horizontally the
   first letter's advance center (the last letter's when right-justified: Cl–); vertically
   baseline = atom y + 0.3585 × size (cap-height center, ignoring O overshoot).
6. **Charge sign size (deliberate departure from ChemDraw).** ChemDraw's ⊕/⊖ bars shrink
   faster than the labels (0.69× and 0.46× at ×0.8 and ×0.6). By user decision (2026-10-24),
   we keep them proportional: 3.935 × k. Their offsets from labeled atoms are also the ×1.0
   values × k. The bar thickness stays 0.50 pt, like the line width.
7. **§3.2 exempt list.** design.md names "line width at minimum". Measured exempt: line width,
   hash thickness, arrow shaft, arrowhead dimensions, charge bar thickness. Charge bar length
   is non-linear in ChemDraw (3.935 / 2.733 / 1.798), but we scale it with k (item 6).
8. **Curved-arrow heads** are smaller than reaction arrowheads (4.81 × 1.50 × 4.06 vs
   6.0 × 1.58 × 5.25). design.md treats them as one "full arrowhead".
9. **SVG units.** ChemDraw writes `px` for what are pt. Our writer must keep using explicit `pt`.
10. ~~**Install path.**~~ README.md (Installation) gives the per-project install (fixed in M3).
11. **§4.3 text measurement.** Pair kerning must be applied to match resvg. design.md is silent
    on kerning.

## 8. Implemented as (M1)

Module `src/chem_svg_cdxml/draw_mol.py` unless noted.

| Rule | Section | Implementation |
|---|---|---|
| Bond length, 2D layout scaled to the preset | §1 | `chem.to_molecule` (median bond → `bond_length`; 1.5 Å molfiles map exactly) |
| Mitered joins, pointed degree-3 ends, butt ends | §1 | `Drawer.chains`: main lines joined into `stroke-linejoin: miter` polylines through unlabeled atoms, most-collinear pairs first; an odd end stops at the atom center. `tests/test_m1_vs_chemdraw.py::test_miter_joins_match_chemdraw_pixels` |
| Ring inner line, inset | §1 | `Drawer.double_placement` (ring side), `Drawer.inner_inset` |
| Centered / offset rule, ties, fused rings | §1.1 | `Drawer.double_placement`, `Drawer.ring_side` |
| Centered lines run into degree-3 joins | §1.1 | `Drawer.bond_geometry` (u = h·cot φ) |
| Triple bonds | §1 | `Drawer.bond_geometry` |
| Wedge outline | §1.2 | `Drawer.wedge_polygon`, `Drawer.wedge_wide_end` (notch), `Drawer.behind_wedge` (chain bond fills the notch) |
| Hashed wedge | §1.2 | `Drawer.hash_lines` (stroked segments, length = outline width at the far edge; ChemDraw draws trapezoids) |
| Which atoms are labeled; H side and justification | §2 | `is_labeled` (`Atom.show_label` from `chem.show_carbons` or a molfile alias), `h_side` (then `Drawer.flip_crowded_labels`, unmeasured), `element_x` |
| Label anchor, baseline, subscripts, right-to-left forms, run splitting | §2 | `layout_label` |
| Terminal label centered between offset double-bond lines | §2 | `Drawer.center_terminal_labels`, `Label.shift` |
| Bond-to-label clearance | §2.1 | `clip_distance` → `clip_distance_band` (`band_extent`); fit in `measure_refs.fit_label_clip`; F-rightward exception xfail |
| Charges | §2.2 | `Drawer.charge_center`, `Drawer.charge_bars` (stroked bars); placement offsets are round defaults |
| SVG output rules | design.md §4.4 | `svg_writer.to_svg` |

19. **Arrowhead variants** (§3.1, §3.6): no reference has a large head at ×0.8 or ×0.6 (the presets
    copy the ×1.0 values, `assumed_exempt`). ~~arrows_large_x1.0's unbalanced arrows had
    ArrowheadCenterSize 1500 (flat-backed).~~ **Resolved (re-export, 2026-10-27):** every large
    head is 1500 / 1313 / 375. The same holds for the ⇒ and no-reaction arrows (§3.8,
    arrows_retro_x1.0 only): ×0.8 / ×0.6 copy them, generated presets scale them by LineWidth
    (`derived`); probe specimens or an arrows_retro_x0.6 would settle both. Their placement with
    conditions (the baselines from the outer shafts or the mark) is ours, unmeasured.

## 9. Implemented as (M2)

| Rule | Section | Implementation |
|---|---|---|
| Reaction arrow: shaft stroke, concave cubic head, hairline | §3.1 | `arrows.reaction_arrow` (`scene.Path`) |
| Head variants (standard, large) and the per-preset default; spec `arrow_head` | §3.1 | `preset.Preset.head`, `arrows.head_marker(variant=…)`; `tests/test_equilibrium_vs_chemdraw.py` |
| Equilibrium arrows: two shafts, half heads, stagger, unbalanced short shaft; spec `arrow_type` | §3.6 | `arrows.equilibrium_arrow`, `arrows.head_marker(half=…)`, `arrows.step_arrow`; `layout._place_conditions` (outer shafts, `arrows.conditions_mid`); `tests/test_equilibrium_vs_chemdraw.py` (exact, 0.1 pt) |
| Rich text: auto sub/superscripts, italics, escapes; consecutive runs; kerning within runs | §3.2 | `richtext.parse`, `richtext.layout_line` |
| Line pitch | §3.2 | `richtext.line_pitch` (fitted subscript increments, Open 9) |
| Abbreviations (OMe, OBn, …) | §3.3 notes, §2.1 | `chem.condense` (rdAbbreviations on an aromatic copy, collapsed on the Kekulé mol); `draw_mol.layout_abbreviation` |
| Layout of SMILES species: a four-coordinate d-block metal with four separate ligands as a cross, a two-coordinate one straight; an acyclic four-coordinate center with three terminal heavy atoms and no drawn H (tBu, SiMe₃, CF₃, CCl₃, drawn-out SO₃H) as a "chicken foot", the bond in at 0° and the others at 120° / 180° / 240° (rules: the user, 2026-10-30 and 2026-11-25; unmeasured; molfiles, templates and chairs keep their own; spec `chicken_foot: false` turns it off per species, as for m4_nitration's H₂SO₄) | — | `chem._square_planar`, `chem._chicken_feet` (from `chem.layout_2d`, `align.align_coords` with pinned atoms left alone, `polymer_layout.layout`) |
| Lone small species at auto rotation: a molecule that is one four-coordinate non-metal centre and four terminal heteroatoms (sulfate, perchlorate, BF₄⁻, CCl₄; not tBuO⁻ or CHCl₃ with its H drawn) as a cross on the axes, in CoordGen's order round the centre; a molecule that is one odd-membered ring (Cp⁻, tropylium, a cyclopropylidene) vertex up, its opposite edge flat, a charged or radical atom on top, else the smallest turn (rules: the user, 2026-12-17; inbox 2026-12-16; unmeasured, no reference; even rings keep the general rule) | — | `chem._lone_cross` (from `chem.layout_2d`), `chem._lone_odd_ring` and `chem._cross_angles` in `chem.auto_rotations`; `tests/test_lone_species.py` |
| Products aligned to their reactant | — (design.md §10) | `chem.prepare` / `align.correspondence` (MCS seeded by atom maps, else MCS) / pin: `align.stable_core` + `align.align_coords` (CoordGen, else RDKit matching depiction, exact) / orient: `chem.orient_to` (own layout, fitted rotation snapped to the 30° grid) |
| Row layout: vertical rule, gaps, plus, conditions, arrow length, numbers | §3.3 | `layout.build_scheme` (gaps on `Group.ink_bbox`, the exact stroke box) |
| Overlap and width checks | design.md §6.4 | `geometry_checks.check_scheme`, `scripts/validate.py` |
| Comparison with ChemDraw | — | `tests/test_scheme_vs_chemdraw.py` (exact, 0.1 pt), `scripts/compare.py --spec` (approx, reported) |

## 10. Implemented as (M3)

| Rule | Section | Implementation |
|---|---|---|
| Lone pairs and radicals: which atoms, sides, gaps, exact dots | §4 | `draw_mol.Drawer.dot_sets` → `label_dots` (sides of the element ink box; tail sets face their target) / `bisector_dots`; `electrons.lone_pair_atoms`; `scene.Circle` |
| Curved arrows: stroke, full head, fishhook half head with its offset spine | §4.1 | `mechanism.curved_arrow`, `mechanism.head_polygon`; `tests/test_mech_vs_chemdraw.py` (exact, 0.1 pt) |
| Tails, heads, bow, arc, loop and hook shapes; one cost for every candidate | §4.2 | `mechanism.Planner` (`candidates`: landings × exits × handles; `tails`: bond tails, π lines, `bond_tail`, `bond_mid`; `hook`, `ring_swept`, `ring_center`, `RING_SLIDE`: hooks; `shape`, `settle`: a candidate's cost), `mechanism.Candidate` (the named cost), `mechanism.plan_step` (joint search over bows; `_STEP_CACHE`), `arrow_fit` (`controls`, `canonical`, `ARC_HANDLES`, `LOOP_HANDLES`: the curve; `aims`, `stroke_shown`, `head_spill`, `curve_shape`, `stroke_length`, `tangent_barb_stable`, `clear_along`: the constraints; `clearance`: the one clearance rule, also `geometry_checks.check_mechanism`'s), `layout.curved_arrows`, `layout.tail_directions` (a radical's side: `_clear_of_ring_partner`, `tail_side`) |
| Heads clear the target's label and dots and aim into it | §4.2 | `arrow_fit.clear_along`, `aims`, `MISS_DEG` (unlabeled targets), `MISS_LABEL_DEG` (labeled targets); `mechanism.FARTHER`, `SOFTER` |
| Electron bookkeeping | design.md §6.3 | `electrons.check_step` / `check_spec`; `tests/test_electrons.py`, `tests/broken/` |
| Carbenes / nitrenes: two RDKit radicals are a singlet's lone pair, always drawn and an `lp(n)` source, unless the species lists the atom in `triplet:` (two radicals); arrows that form one leave a singlet; placement reuses the lone-pair rules (`label_dots`, `bisector_dots` at `radical.distance`); a skeletal triplet's second dot goes in the bond gap opposite the first (Ph₂C: one below the bonds, one between them); unmeasured (Open 23) | §4 | `chem.nonbonding`, `Drawer._opposite_gap`, `Atom.singlet`, `spec.mark_triplets` / `with_spin`, `electrons.spin_problems`; `tests/test_carbenes.py` |
| Mechanism checks | design.md §6.4 | `geometry_checks.check_mechanism` (`arrow_fit.clearance`) |
| Zoomed crops | design.md §6.5 | `preview.crops`, `scripts/render.py --crops` |
| Comparison with ChemDraw | — | `scripts/compare.py mech_basic_x*` (our arrows on ChemDraw's CurvePoints, our dots at its centers; templates/m3/) |

## 11. Implemented as (M4)

| Rule | Section | Implementation |
|---|---|---|
| ↔ arrows: reaction heads at both ends, shaft notch to notch | §4.1 | `arrows.resonance_arrow`; `tests/test_resonance_vs_chemdraw.py` (exact, 0.1 pt) |
| Square brackets: bar and lips, stroke exempt, lips × k | §4.1 | `brackets.square_bracket`, `brackets.bracket_pair`; `tests/test_resonance_vs_chemdraw.py` |
| Resonance placement: ↔ length and gaps, bracket gaps | §4.3 | `layout.RowPlacer` (`put_bracket`), `layout._finish_row`; `scripts/compare.py resonance_x* --spec examples/m4/m4_resonance_x*.yaml` |
| Resonance bookkeeping | design.md §6.3 | `electrons.check_resonance` (`skeleton`, `check_step` per list) |
| Rows: units, greedy breaks, continuation rows start with an arrow, row gap, per-row numbers and vertical rule | §3.4 | `layout.RowPlacer` (`Unit`), `layout._breaks`, `layout.build_scheme` (`Row.translate`); `scripts/compare.py scheme_wrap_x* --spec examples/m4/m4_wrap_x*.yaml` |
| Curved arrows avoid reaction and ↔ arrows; a bond target may take its far side (ring bonds) | §4.2 | `parts.arrow_parts`, `mechanism.Planner.build(far=…)` |
| Checks: ↔ arrows and bracket segments join the overlap checks; the step after a bracket may cross it; an arrow on a reagent over the reaction arrow may cross that arrow (user decision 2026-11-05); a curved arrow that doesn't cross a reaction or resonance arrow keeps margin_width from its lines, and the planner counts a closer pass as a clash (2026-11-30, inbox r2 carbonyl_addition: 0.05 pt read as touching) | design.md §6.4 | `geometry_checks.elements`, `check_mechanism` |

## 12. Implemented as (Lewis)

Unmeasured user decisions (2026-10-26), round defaults on the 0.5 pt grid, **approved by the user on 2026-10-28**: charges_lewis_x\* is the user's ChemDraw edit of our draft (`cdxml_gate.py --lewis-draft`), and it keeps every Lewis atom and dot where we put them (`tests/test_cdxml_species.py::test_charges_lewis_reference_keeps_our_lewis`). That approves the positions; it does not measure them (Open 17).

| Rule | Value | Implementation |
|---|---|---|
| Layout: square lattice, one bond length at every order, tree center as root, largest branch straight, H last; non-bonded lattice neighbors avoided where possible | — | `lewis.lewis_layout` (`geometry: lattice` since 2026-11-30) |
| Layout `geometry: vsepr` (default; user decisions 2026-11-30, unmeasured): each center in a VSEPR shape from its domains (bonds + pairs + 1 if radicals) on a 30° grid: linear, trigonal / bent, square (AX₂E₂ straight), tbp projection (axial 90 / 270, equatorial 180 / 30 / 330, pairs equatorial), octahedral projection (90, 270, 30, 150, 210, 330, pairs trans), pbp (7 domains: IF₇; 360/7° apart, the first up, off the grid since no 30° grid holds 7 directions 60° apart; rule 2026-12-02, unmeasured); `shapes:` per atom; a trigonal root's multiple bond up (user decision 2026-12-01) | — | `lewis.lewis_layout`, `lewis_shape_domains`, `lewis_default_shape` |
| `lewis.bond_length` (atom center to center) | 26.5 / 19.5 / 15.5: the smallest 0.5 pt value where 3 columns fit between two Cl or Br labels (first letter centered on both) with the inner dot edges ≥ 2 × `lone_pair.gap` from each element ink box (Br 26.31 / 19.18 / 15.35, Cl 25.50 / 18.53 / 14.86) | `presets/*.yaml` (`placement`, `nonlinear`); `tests/test_lewis.py` rederives it |
| Shared pairs: `order` columns `dot_spacing` apart along the bond, centered in the gap between the ink boxes; each column two dots `dot_spacing` apart across it | lone_pair values | `draw_mol.Drawer.bond_dots` |
| Bond lines (`bonds: lines`, shared only; user decision 2026-10-28) | the same lattice, labels and lone pairs; bonds drawn as in any labeled structure, no shared-pair dots | `chem.Molecule.lewis_lines`, `draw_mol.Drawer.draw` / `lewis_dot_sets` |
| Assigned electrons (`formal_charge`, `oxidation_state`): columns from the owner's ink box, the first `lone_pair.gap` out, then every `dot_spacing`; an odd last electron on the axis | lone_pair values | `draw_mol.Drawer.bond_dots`; Pauling values in `lewis.ELECTRONEGATIVITY` |
| Lone pairs: every atom; sides facing a bond or a non-bonded neighbor one bond length (±5%) away stay free | §4.2 rules | `draw_mol.Drawer.label_dots`, `lewis_facing` |
| Lone pairs of a center with a shape (vsepr): the shape's free directions, the shape fitted to the drawn bonds (so rotate / flip keep them); an off-axis set slides out from the ink box center until its nearer dot is `gap` + `dot_radius` from the box (on an axis: the side position); sets closer than `dot_spacing` (I₃⁻'s narrow I) both move out 0.05 pt at a time until clear (unmeasured, 2026-11-30) | lone_pair values | `draw_mol.Drawer.lewis_pair_dirs`, `_dot_mid`, `_spread` |
| Lone pairs of an outer atom on an off-axis bond: at the bond direction +90 / +180 / +270° (user decision 2026-12-01, chosen over the fixed sides from renders: no clashes between 60° neighbors such as SF₆'s F's) | — | `draw_mol.Drawer.label_dots` |
| Oxidation-state view: each atom's nonzero oxidation state drawn as a charge text (`+`, `2−`, `4+`), display only (formal charges stay in the chemistry); formal-charge view: the formal charges, as on any species | formal charge + Σ over bonds (+order to a more electronegative partner, −order to a less) | `lewis.oxidation_states`, `chem.from_smiles` (user decision 2026-10-28, as the user drew them in charges_lewis_x\*) |
| Charges on a Lewis atom: on the lattice (every bond and drawn pair on an axis) the upper right corner first (every lattice bond is 45° from each corner, so only the 45° limit applies); off it (a VSEPR shape, an outer atom's turned pairs) the bisector between two neighboring domains (bonds, drawn pairs, radical): nearest the direction away from the bonds (the outside of the structure), then nearest straight up, then the right one; the sign's ink as far from the element ink box as at the upper right corner (nitrate's O⁻: 165° and 15°, between the pairs away from the N; trigonal N⁺, balanced: 30°). Then the clearance search along that direction; if the sign's ink still lies on a dot (ICl₄⁻ at x1.0: the first bisector is between the top pair and a bond 30° off it), the search runs over every bisector in that order (2026-12-02, unmeasured) | — | `draw_mol.Drawer.charge_center`, `_lewis_charge_dirs` (user review 2026-10-28: the user put every sign at the upper right, "aim for consistency"; user review 2026-12-01: the sign turns with the pairs, nestled between them, on the outside of the structure; unmeasured) |
| Checks: shared dots ≥ 2 × gap from labels; assigned dots on the owner's half; dot sets ≥ `dot_spacing` apart | — | `label_checks.check_lewis` |

## 13. CDXML export (phase 1: M1 species, phase 2: M2 schemes §13.1, phase 3: M3 mechanisms §13.2, phase 4a: abbreviations, resonance, wrap §13.3, phase 4c: general abbreviations §13.3, phase 4b: charges and Lewis §13.4; phase 5: chairs §14.2, phase 6: cycles §15.3, phase 7: polymers §17.1, phase 9: highlighting §18, phase 10: ⇒ and no-reaction arrows §3.8, phase 11: transition states §19.2, phase 12: bracketed ions §20.1, phase 14: haptic complexes and aromatic circles §21.1; phase 20: several polymeric segments §17.3; source: every reference's .cdxml)

`chem_svg_cdxml.cdxml_writer` writes what ChemDraw writes for its own structures, so ChemDraw can
edit a figure. These are file conventions, not drawn geometry. They are measured from the CDXML
files with `measure_refs.py --cdxml-symbols` and `tests/test_cdxml_species.py` (reference diff).

| Item | ChemDraw's files | Ours |
|---|---|---|
| Header: root attributes, color and font tables, page | the same at each scale in every reference (`test_header_matches_other_references`) | `presets/cdxml/<preset>.xml`, copied from m1_set_x\<k\> by `scripts/cdxml_headers.py` without CreationProgram, Name, BoundingBox and the page id |
| CreationProgram | "ChemDraw 26.1.0.6801" | "chem-svg-cdxml \<version\>" (user decision 2026-10-28) |
| Page | 540 × 720 per page; a drawing wider than that makes ChemDraw offer to expand, and the re-save has `BoundingBox="0 0 1080 720" WidthPages="2"` | whole pages, enough for the drawing |
| Labeled atom | `Element` (none for C), `NumHydrogens` (also 0), `NeedsClean="yes"`; one `<s face="96">` with the text in CDXML order (NH2 even when drawn H₂N) | the same |
| Generic label (spec `labels:` plain symbol: X, R, Z, Y) | label "A": `NodeType="GenericNickname"` `GenericNickname="A"`, `NumHydrogens="0"`, `NeedsClean="yes"`, a `<t>`, no `Element` (equilibrium_x1.0) | the same for every symbol, so Y is not yttrium; `Charge` / `Radical` as for elements. An apostrophe is a prime in the `<t>` only (R' → R′). Only "A" is measured; other symbols and a label with H unmeasured (Open 37) |
| Label justification | `LabelJustification="Right"` + `Justification="Right"` when the bonds leave to the right and the text has two or more characters (H₂N, HO, –Cl, –Br); a one-character label (–F, –H, –I) stays Left | from `Label.h_side` and the text length |
| NH with H above / below (nh_x\*) | `LabelJustification="Left"`, no `Justification`, `LabelAlignment="Above"` / `"Below"`, `LineStarts="2 4"` / `"2 3"`; text `NH`; p.x at N's glyph origin; p.y the usual for Below, 8.37 / 6.74 / 5.30 higher for Above (−4.78 / −3.87 / −3.15 from the atom; `cdxml.h_above_rise`) | the same (`measure_refs.py --nh`, `tests/test_nh_vs_chemdraw.py`) |
| `LabelAlignment` | on 140 of 144 labels of two or more characters, never on one character (the other 4: a charged O, in mech_basic and labels_x1.0) | on labels of two or more characters |
| Label `<t p>` x | the element's glyph origin; right-justified, the end of the element's advance (–Cl: +1.11 at ×1.0 = half the l; H₂N: +3.61 = half the N) | the same, within 0.010 pt |
| Label `<t p>` y | atom y + half the ink top of the label's full-size glyphs: 0.3684 × size for O, C, S, Cl (an overshooting glyph anywhere: NO2, TMS, OMe, as §13.3); 0.3586 for N, H, F, I, Br, B, T; 0.3599 for Ph (the h). The drawn baseline is 0.3585 × size for all, so for O the stored p sits 0.095 pt below the drawn text | the same, from the font's glyph boxes, within 0.010 pt |
| Label BoundingBox | the label's ink box, offset by the same stored − drawn amount as p | the same, within 0.010 pt |
| Fragment BoundingBox | the drawn ink (half line widths, second lines of double bonds, charge signs) with the stored label boxes; dots: §13.2 | the same, within 0.010 pt (where a sign sets an edge, within our sign's placement, ≤ 0.39 pt) |
| Double bonds | no `DoublePosition` in any reference: ChemDraw places them itself (§1.1's rule). Where ours is drawn elsewhere (an η² C=C's second line away from its metal, §21) we write `DoublePosition` Center, or Left / Right of B → E in y-up terms: Left is below on the page for B left of E (the opposite of §19's page-sense "right of B → E"; phase 22 re-save 2, `reference_renders/resaves/phase22_2/`: Zeise's `Left` drew the second line 2.59 below, onto the η² line; re-save 3: `Right` above, as ours). The user, 2026-12-17: every double bond that differs, not only η² ones | `Drawer.double_position` |
| Charge | `<graphic GraphicType="Symbol" SymbolType="Plus|Minus">` + `<represent attribute="Charge" object=node>`; BoundingBox = (drawn sign center, center x − dx, center y), the center within 0.004 pt of the drawn bars | `cdxml.charge_box_dx` |
| `cdxml.charge_box_dx` | 7.5 / 4.8 / 2.7 = 0.075 × LabelSize² in 19 of 20 symbols (labels_x1.0, m1_set_x\*, mech_basic_x\*, resonance_x\*); one in resonance_x1.0 is −7.5 | 7.5 / 4.8 / 2.7 (`nonlinear`) |
| Ids | sequential; font ids are their own namespace (clearance_x1.0 has font 21 and bond 21) | sequential from 1 |

**DTD:** `reference_renders/cdxml/CDXML.dtd`, Revvity's file, fetched from the DOCTYPE URL
(2026-10-28; ChemDraw.app ships only hotkeys.dtd). It is local only and never committed (user
decision 2026-10-28), so the DTD tests skip without it. It dates from 2003. libxml2 rejects one of its enumerations (`AS` lists
`+ - ?`, which aren't name tokens), so `tests/cdxml_helpers.py` loosens it to CDATA. Every
reference then fails on only two attributes the DTD doesn't declare: `ShowPrimeLabels` on
`<CDXML>` and `IsNickname` on `<t>`. The test allows exactly those.

**Not written in phase 1:** abbreviations (written since phase 4a, §13.3) and Lewis structures (refused), lone-pair and radical
dots (the node keeps `Radical`; written since phase 3, §13.2), circled signs and `charge_labels` texts (a plain Plus/Minus with
the formal charge). Each is reported on stderr. Atom maps are not written (no `AtomID`) and not
reported: the figure never shows them (user decision 2026-12-01).

**Gate (2026-10-28, `scripts/cdxml_gate.py --diff` on the user's ChemDraw 26 re-saves of all
seven gate files):** ChemDraw opens them without warnings (apart from the page size, now fixed)
and keeps our label p, justification, label and fragment boxes and charge boxes, all within
0.01 pt. It draws the re-saved references with the same ink as its originals: baselines and
anchors within 0.005 pt, bond ends at labels within 0.041. The charge centers are ours (up to
0.9 pt from its originals: placement defaults). It adds only its own bookkeeping (AS, AtomID, BS,
BondOrdering, BondCircularOrdering, Geometry) and no DoublePosition. It recomputed one label:
alanine's OH on a bond vertical to 1e-4, which we had set HO (a tie-tolerance bug in
`draw_mol.h_side`, fixed). Editing works: atoms drag, Clean Structure runs, and charges are
recognized as charges (a charge moved too far from its atom raises ChemDraw's warning). The
charge does not follow a dragged atom, as with ChemDraw's own. **Decision:** later phases write
labels explicitly, as here.

### 13.1 Schemes (phase 2: M2; source: scheme_basic_x\*, scheme_multi_x\*, scheme_wrap_x\*, equilibrium_x\*, arrows_large_x1.0)

Measured with `measure_refs.py --cdxml-scheme` (captions against the glyphs drawn in each
reference SVG, `_caption_glyphs` / `text_lines`; arrows against Head3D / Tail3D) and held by
`tests/test_cdxml_scheme.py` (`test_scheme_reference_diff`: the 9 scheme_basic / scheme_multi /
equilibrium references rebuilt at ChemDraw's coordinates and compared object by object). Retrosynthetic
and no-reaction arrows (arrows_retro_x1.0, phase 10): §3.8.

| Item | ChemDraw's files | Ours |
|---|---|---|
| Page order | fragments, `<t>`, `<graphic>`, `<scheme>`, `<arrow>` (scheme_wrap_x\* also has the user's `<group>`s first); `<curve>`s after the graphics (§13.2) | the same, no groups |
| Caption `<t p>`, Left | first glyph origin on the first baseline, within 0.005 pt (single lines, plus signs, numbers, stage lines; formula fragments' labels too) | the same, from the richtext runs |
| Caption `<t p>`, Center | `CaptionJustification="Center" Justification="Center"`; p.x = the first line's advance center (every line's center is the same, within 0.005), p.y its baseline. ChemDraw centers only its stacked conditions | stacked or not, every `above:` / `below:` side is one centered `<t>`; stage lines are one Left `<t>` each (user decision 2026-10-28: every condition is a caption, including formulas ChemDraw stores as a one-node fragment) |
| Caption BoundingBox | the ink box within 0.005 pt for one line. Stacked: the right edge is the advance end of the lines that end in a full-size glyph ("reflux", "(4:1)"), else the ink; the bottom is 0.04–0.32 below the ink (larger at ×0.6), unexplained | the ink, the stacked right-edge rule, ink bottom (`KNOWN`, 0.35) |
| Formula-face superscript (`face="96"` "2. H₃O+") | box top 0.354 × size above the drawn "+" (3.54 / 2.83 / 2.12) | we write explicit runs (face 64): the ink (`KNOWN`) |
| `<s>` runs | one per style: Helvetica (21, no face), Helvetica Oblique (307, face 2: *n*), Helvetica Bold (310, face 1: numbers); formulas as one run with face 96, which ChemDraw subscripts itself; size the nominal caption size | one per richtext run, face 1 / 2 plus 32 (sub) / 64 (sup), nominal size. The header lists fonts 307 and 310, copied from scheme_multi_x1.0 |
| Lines | one `<t>` with `\n` between lines; `LineHeight="auto"` (ours: the drawn pitch, gate phase 23); `LineStarts` = each line's end offset in UTF-8 bytes with its newline ("…(4:1)\n90 °C, 12 h": 22 34, ° counting 2) | the same for a plain stack; a stack with a sub- or superscript is one `<t>` per line (gate below) |
| Line pitch | drawn 10.05 (no subscripts), 10.825 (subscript in the upper line), 10.975 (both) at ×1.0, for its formula face. For explicit script runs (ours) ChemDraw sets 11.775 whatever the scripts (gate) | ours (`text.line_pitch_*`) are fit to its formula face, so script stacks are split |
| `Warning` | "Chemical Interpretation is not possible…" / "ChemDraw can't interpret this label." on most captions | not written (ChemDraw's own note) |
| Arrow | `<graphic GraphicType="Line" SupersededBy=arrow ArrowType="FullHead|Equilibrium" HeadSize>` (BoundingBox = Head3D, Tail3D) + `<arrow>` with the same Z; steps cite the `<graphic>` | the same |
| Head attributes | `HeadSize / ArrowheadCenterSize / ArrowheadWidth` 1000 / 875 / 250 in every scheme and equilibrium reference at every scale, 1500 / 1313 / 375 in arrows_large_x1.0; ×LineWidth/100 = head_length and head_inset (`test_cdxml_head_attrs_match_preset_heads`) | `cdxml.arrow_heads` per `arrow.heads` variant |
| Equilibrium | `ArrowheadHead="HalfLeft" ArrowheadTail="HalfLeft"`, `ArrowShaftSpacing="300"` (= shaft spacing / LineWidth × 100), unbalanced `ArrowEquilibriumRatio="300"` (= long / short × 100) | derived from `equilibrium.shaft_spacing` and `ratios.equilibrium_long_per_short` |
| Head3D / Tail3D | forward: the drawn tip and tail. Balanced: our drawn ends moved in by `equilibrium.stagger` (box x reaches 0.90 beyond them). Favoring products: the ends. Favoring reactants: Head3D on the **left**, and the step's reactants are the species on the right | the same (the spec's `from` becomes ChemDraw's products there; the equilibrium is the same) |
| Axis points | Center3D the midpoint; MajorAxisEnd3D = center + (Head3D − Tail3D); MinorAxisEnd3D = center + that turned 90° (y down), within 0.01 pt in every arrow but arrows_large_x1.0's balanced one (minor axis 28.8 long: a copied arrow's) | the same |
| Arrow BoundingBox | x: the drawn ends. y: ± (ArrowheadWidth × LineWidth / 100, plus ArrowShaftSpacing × LineWidth / 200) with 0.5 more on the top of a forward arrow (both sides of ↔) and both sides of an equilibrium arrow whose Head3D is right, none when it is left; scheme_basic_x0.6 and scheme_wrap_x0.6 pad 0.18 instead | `cdxml.arrow_box_pad` 0.5 (`KNOWN` for scheme_basic_x0.6) |
| `<scheme>` | one per drawn sequence (scheme_multi: 3, equilibrium: 3); a wrapped sequence stays one (scheme_wrap: 5 steps, 1 scheme) | one per `new_row` |
| `<step>` | `ReactionStepReactants` / `Products` (fragment or group ids), `ReactionStepArrows` (the `<graphic>`), `ReactionStepObjectsAboveArrow` / `BelowArrow` (`<t>`, formula fragments, groups); empty lists left out | the same, with `<t>` for every condition; omitted products are not cited |

**Not written in phase 2:** abbreviations, so `m2_scheme_multi_x*`, `m2_sequence_x*` and
`m4_wrap_x*` were refused, and the scheme_multi_x\* round trip left out its OMe / OBn species;
Lewis structures; curved arrows, resonance steps and brackets. M3 is written since phase 3
(§13.2); abbreviations, resonance and those specs since phase 4a (§13.3).

**Gate (2026-10-28, `scripts/cdxml_gate.py --phase 2 --diff` on the user's ChemDraw 26 re-saves
of all seven files in `build/cdxml_gate/phase2/` (re-saves in `reference_renders/resaves/phase2/`)):**
- ChemDraw opens every file and keeps every `<scheme>` and `<step>`, each citing the same
  objects (it renumbers all ids, so `--diff` pairs objects by position). The exception is
  scheme_multi_x1.0's first row, whose round-trip export leaves out the four abbreviated
  structures (1, 3, 4, 5): with empty steps there, ChemDraw regroups that row into its own
  schemes.
- It keeps our arrows: every head and axis attribute, Head3D and Tail3D. It recomputes the
  `<arrow>` BoundingBox top 0.24 lower (pad 0.26, not the 0.5 stored in its references), so the
  box is bookkeeping it redoes.
- It keeps our caption p, runs, faces and LineStarts, and adds its `Warning`. It reads formula
  captions as chemistry: K₂CO₃, LiAlH₄, PCC, CH₂Cl₂ and H₂SO₄ become formula fragments, as in its
  own files, and H₃O⁺ becomes a hydronium fragment; the steps cite them in place of our `<t>`.
  It draws single lines exactly as its originals (glyph origins within 0.010 pt, sub- and
  superscripts included: our face 32 / 64 runs draw like its formula face). A superscript gets
  its 0.354 × size box top here too (3.54 on "3. H₃O+").
- **Line pitch:** a plain stack keeps 10.05 ("Acetone, reflux / 65%"). Stacks with explicit
  script runs are drawn 11.775 apart (PhB(OH)₂ / Pd(PPh₃)₄ 10.975, dioxane 10.825), 0.8–0.95 pt
  off. By the user's rule (more than 0.1 pt: one `<t>` per line), the writer splits stacks with a
  sub- or superscript into one `<t>` per line on our baselines; plain stacks stay one `<t>`.
- **Line pitch, gate phase 23:** `"auto"` depends on the glyphs. Two-line blocks came back 10.458
  ("Route A / (1 to 3)") and 10.542 ("alkene coordination / migratory insertion") apart, not 10.05
  (round 1, `reference_renders/resaves/phase23_1/`). By the user's choice the writer pins
  `LineHeight` to the drawn pitch on every multi-line `<t>` (one pitch per `<t>`; single lines stay
  `"auto"`). ChemDraw keeps a fixed LineHeight in whole points (10.05 is saved and drawn as 10, with
  `CaptionLineHeight="10"` added; round 2): 0.05 pt per line short of ours. The writer still writes
  the exact pitch. How it rounds a pitch other than size + 0.05 is unmeasured.
- It re-justified a lone water from OH₂ to H₂O (Right, p at the end of the O advance). The
  renderer now draws a bondless O with H as H₂O (`draw_mol.LONE_H_LEFT`), and the export matches
  the re-save within 0.01 pt.
- Edit check (user): selecting an arrow does not show reactants and products, which is
  ChemDraw's standard behavior, not a fault of the files.

### 13.2 Mechanisms (phase 3: M3; source: mech_basic_x1.0 / x0.8 / x0.6)

Measured with `measure_refs.py --cdxml-symbols` (dot symbols against the circles drawn in each
reference SVG; each fragment's box against its outermost dots) and `measure_refs.py` (each
curve's anchors against its drawn stroke), and held by `tests/test_cdxml_mech.py`
(`test_mech_reference_diff`: the three references rebuilt at ChemDraw's coordinates, with its
CurvePoints and lone pairs on its atoms, and compared object by object).

| Item | ChemDraw's files | Ours |
|---|---|---|
| Curved arrow | `<curve CurveType ArrowheadHead ArrowheadType="Solid" CurvePoints>`, no BoundingBox; page-level after the `<graphic>`s (mech_basic's two fishhooks sit in a user `<group>` with tBu–Cl) | a free `<curve>`, no group; no step cites it (user decision 2026-10-28) |
| CurvePoints | (in-handle, anchor, out-handle) per anchor: 2e⁻ six points (2p0 − c1, p0, c1, c2, p3, 2p3 − c2), curve 40 to 0.01; the hand-drawn C–Br arrow (curve 91) has c2 = p3 | the same from `MechArrow` p0, c1, c2, p3: anchors and inner handles exact; end handles within 0.02 (we mirror its rounded points) |
| Last anchor | the SVG stroke end (the head's notch) in all 12 curves, within 0.002 pt; the tip is 4.05 pt beyond it (head_inset) (`test_curve_end_is_stroke_end`) | `MechArrow.p3`, as it is |
| 2e⁻ arrow | `CurveType="8" ArrowheadHead="Full"` | the same |
| Fishhook | `CurveType="32" ArrowheadHead="HalfRight"`, nine points: the six plus the second anchor and its handles again, a zero-length loop at the end (its SVG draws it as a second segment; with a 4.5 pt end handle it reaches 1.3 pt, under the head). All six reference fishhooks turn left on screen (y down) and are HalfRight | the six points only: with our longer end handles (up to 17.8 pt) the repeated anchor drew a loop up to 5.1 pt long and showed as a stray node in ChemDraw (user, gate 2026-10-28). `mechanism.fishhook_side` +1 → HalfRight (on all six, `test_fishhook_side_matches_reference`), −1 → HalfLeft (by symmetry; gate) |
| Lone pair | `<graphic GraphicType="Symbol" SymbolType="LonePair">` + `<represent attribute="Radical" object=node>`; BoundingBox = the two dot centers (to 0.001 pt), counterclockwise on screen around the atom (all 30), so their distance is `lone_pair.dot_spacing` (3.75 / 2.40 / 2.40) | the same from `Drawer.dot_sets()`; our dot centers are our placement (within 1.01 pt of its) |
| Radical dot | `SymbolType="Electron"`, the same `represent attribute="Radical"`; the node keeps `Radical="Doublet"`; BoundingBox = (dot center, center x − dx, center y) | `cdxml.electron_box_dx` |
| `cdxml.electron_box_dx` | 7.5 / 4.8 / 4.8 (all 6): not `charge_box_dx` at ×0.6 (2.7), nonlinear like the dot radius | 7.5 / 4.8 / 4.8 (`nonlinear`) |
| Fragment BoundingBox with dots | reaches 0.97 / 0.67 / 0.67 beyond the outermost lone-pair dot center (dot radius + 0.137) and 0.90 / 0.60 / 0.60 beyond a radical dot (+ 0.067; one per file, Cl·'s on the left) | `cdxml.lone_pair_box_reach`, `cdxml.electron_box_reach` (`nonlinear`), with the ink as before |
| Added reactant | (no reference) | a species a mechanism step adds, drawn above its arrow, is cited in `ReactionStepObjectsAboveArrow`, not as a reactant (user decision 2026-10-28) |
| `<step>` | cites the `<group>` holding tBu–Cl and its fishhooks as the reactant | cites the fragment |

Round trip, beyond the tolerances above: the tBu radical's dot is 2.8–5.0 pt from ChemDraw's
(ours takes the largest gap on the unlabeled C); the O⁻ and Br⁻ signs, which our dots push
out, are within 1.14 pt; mech_basic_x0.8 / x0.6 pad the arrow box 0.18, as scheme_basic_x0.6;
and the Cl· typed as text (no face 96) has its label box 0.1 higher.

**Not written in phase 3:** resonance steps and brackets (written since phase 4a, §13.3); Lewis structures'
shared and assigned electrons (refused); a second unpaired electron on an atom (warns). Atom
maps are not written either, but a mechanism doesn't warn about them: every species is mapped
for its arrows (user decision 2026-10-28).

**Gate (2026-10-28, `scripts/cdxml_gate.py --phase 3 --diff` on the user's ChemDraw 26 re-saves
of all six files in `build/cdxml_gate/phase3/` (re-saves in `reference_renders/resaves/phase3/`)):**
- ChemDraw keeps every `<curve>` (CurveType, ArrowheadHead, CurvePoints), every LonePair and
  Electron symbol with its box and `represent attribute="Radical"`, and every `<step>`, the
  added water above its arrow included.
- It draws our heads where we do: stroke ends within 0.005 pt, tips within 0.015, head shapes
  within 0.014 of our `MechArrow` (spec cases) or its original reference (round trips), barbs on
  the same side, HalfLeft included (m3_radical_propagation_x1.0). Every dot is drawn at the
  center its symbol declares (0.000).
- It recomputes the arrow box top 0.24 lower, as in phase 2, and some fragment boxes with dots
  and signs by up to 0.28: bookkeeping it redoes.
- **Fishhooks:** written with the references' nine points, our fishhooks showed an extra node
  near the end and looked distorted in ChemDraw (the repeated anchor's loop, above). The writer
  now writes six. Re-saved, ChemDraw keeps them unchanged and draws them as before, and on the
  mech_basic round trips exactly as its own nine-point originals (stroke ends 0.000, tips within
  0.011); the user found them clean to edit.
- Edit check (user): curves move as expected; dots stay behind when their atom is dragged and
  Clean Structure reshapes the structure, both as with ChemDraw's own drawings.

### 13.3 Abbreviations, resonance and wrapped schemes (phase 4a; source: abbrev_x\*, resonance_x\*, scheme_wrap_x\*, scheme_multi_x\*)

Measured with `measure_refs.py --cdxml-scheme` (now also resonance_x\*: ↔ arrows, and each
bracket `<graphic>` against the bracket drawn in the SVG) and the nickname nodes of abbrev_x\*,
and held by `tests/test_cdxml_species.py`: `test_reference_diff` on abbrev_x\* (all 21 keys in both
forms, three scales: nickname atoms, label p and box within 0.02 pt), `test_resonance_reference_diff`
and `test_scheme_reference_diff` on scheme_wrap_x\*.

| Item | ChemDraw's files | Ours |
|---|---|---|
| Abbreviation node | `<n NodeType="Fragment">` for formula-like groups (OMe, CO2Me, NO2, CF3, CN, NHAc, …), `NodeType="Nickname"` with `IsNickname="yes"` on the `<t>` for Ph, Bn, Et, Ac, TMS, TES, TBS, TIPS; `NodeType="Unspecified"` for PPh3 (metals_x\*, a typed label) and PMe3 (by analogy, its fragment PPh3's cut to the ipso carbons, unmeasured); no `Element`; `NeedsClean="yes"` | the same, NodeType and IsNickname from the template |
| Inner fragment | the group's atoms at real coordinates (Element, NumHydrogens, Charge: NO2's N+ and O−), plus a `NodeType="ExternalConnectionPoint"` 14.35 / 11.50 / 8.60 pt from the attachment atom toward the outer neighbor (0.05 pt short of BondLength) and bonded to it. The right-justified form is the left one turned 180°, to 0.01 pt | `presets/cdxml/<preset>.nicknames.xml`: each key's left-justified inner fragment from abbrev_x\<k\>, attachment atom at the origin (`scripts/cdxml_headers.py`), turned and moved rigidly onto the atom and its neighbor |
| Inner node attributes | abbrev_x\*: id, p, Element, NumHydrogens, Charge (a methyl C has NumHydrogens="3"). scheme_multi_x1.0's (expanded and contracted by the user): also Z, NeedsClean and ExternalConnectionNum, and no NumHydrogens on carbon | abbrev_x\*'s |
| Label `<t>` | the key text (OMe) in both forms, one face-96 `<s>`; Left: p.x the first glyph origin; Right (drawn MeO): `Justification="Right"`, p.x the end of the drawn text's advance (+3.89 = half the O); p.y as §13 (NO2, TMS: 3.68 for the O / S; Ph 3.60); BoundingBox the drawn text's ink in the stored frame | the same, from `Label.runs`, within 0.02 pt |
| RDKit | `Chem.MolsFromCDXML` expands both node types | round trips hold (`test_all_spec_round_trips`) |
| ↔ arrow | `<graphic ArrowType="Resonance" HeadSize>` + `<arrow ArrowheadHead="Full" ArrowheadTail="Full">`, 1000 / 875 / 250 at every scale; Head3D the right tip, Tail3D the left; axis points as §13.1 | `CdxArrow` kind `resonance` |
| ↔ BoundingBox | ± ArrowheadWidth × LineWidth / 100 plus 0.18 / 0.67 / 0.67 on both sides (resonance_x1.0 / x0.8 / x0.6; arrows_large_x1.0's large ↔: 0.5) | `cdxml.resonance_box_pad` (`approx`) |
| `<step>` | one per ↔, contributor k → k + 1, in the sequence's `<scheme>` | the same; a bracket continues its sequence's `<scheme>` (m4_nitration: step 3, two ↔ steps and step 5 in one) |
| Bracket | `<graphic GraphicType="Bracket" BracketType="Square" LipSize="60">`; BoundingBox the bar's x and its lips' stroke centers, within 0.005 pt: "[" (bottom, top), "]" (top, bottom). resonance_x1.0's "]" also has `<objecttag Name="bracketusage">`, and every file a `<bracketedgroup>` | free bracket graphics after the arrow graphics, no `<bracketedgroup>`, no objecttag (user decision 2026-10-28); `ResonanceLayout.bar_x` / `bar_y` |
| LipSize | 60 at every scale, while the drawn lips are 4.01 / 3.21 / 2.42 (0.073 × the bracket height in all three), so not lip_length / LineWidth | `cdxml.bracket_lip_size` (`exempt`) |
| Wrapped sequence | one `<scheme>` for both rows (scheme_wrap: 5 steps); its user `<group>`s hold a species with its number, or a formula caption with a caption cited elsewhere and the step's own arrow; steps cite the groups | one `<scheme>`, no groups (`test_wrapped_sequence_is_one_scheme`); `compare.cited_ids` reads a cited group as what it holds |

Round trip, beyond the tolerances: resonance_x0.8 / x0.6's C+ signs on unlabeled carbons are
1.52 pt below ChemDraw's (hand-placed, `charge.unlabeled_distance`), and resonance_x1.0's one
mirrored sign box (dx −7.5, §13) is ChemDraw's.

**Not written in phase 4a:** Lewis structures, circled signs, `charge_labels` texts, 2+ / 2−
and a second unpaired electron: written since phase 4b (§13.4).

**Gate (2026-10-28, `scripts/cdxml_gate.py --phase 4a --diff` on the user's ChemDraw 26
re-saves of all eight files in `build/cdxml_gate/phase4a/` (re-saves in `reference_renders/resaves/phase4a/`): the round trips of abbrev_x1.0,
resonance_x1.0 and scheme_wrap_x1.0 and the specs m1_abbrev, m4_resonance, m4_wrap, m4_nitration
and m2_sequence, x1.0):**
- ChemDraw keeps every node (336 on abbrev_x1.0), every nickname's NodeType, IsNickname and inner
  atoms and bonds (86 nicknames; inner atoms unmoved except one OBn in m2_sequence, 3.75 pt,
  the one the user expanded and contracted), every ↔ arrow and bracket, and every `<step>` and
  `<scheme>`; a wrapped sequence stays one scheme.
- Label p and boxes within 0.02 pt; arrow boxes 0.24 lower (FullHead, as in phase 2) and 0.08
  taller (↔): bookkeeping it redoes.
- It adds a `<bracketedgroup>` with two `<bracketattachment>`s around each bracket pair by
  itself, as in every reference: leaving it out costs nothing.
- scheme_wrap_x1.0's fourth step: the reference cites a hand-made group holding a caption above
  the arrow and one below as "below"; written as two captions, ChemDraw files the upper one
  above. Spec exports cite each caption on its own side and are unchanged.
- Edit check (user): nicknames expand and contract, contributors drag and brackets move as with
  ChemDraw's own drawings; no problems reported.

**General abbreviations (phase 4c; source: abbrev_2_x\*, ligands_x\*; 2026-11-03).**
`tests/test_cdxml_abbrev.py::test_abbrev2_reference_diff` holds abbrev_2_x1.0 and ligands_x1.0 (the
×0.8 / ×0.6 files' CDXML and SVG disagree, Open 32); `test_ring_nts_cdxml`,
`test_abbreviation_round_trip`, `test_text_label_cdxml`, `test_italic_label_runs`.

| Item | ChemDraw's files | Ours |
|---|---|---|
| NodeType | its own nicknames `Nickname` (Boc, Ts, Cbz, Fmoc, Me, *t*-Bu, *i*-Pr, *n*-Bu, Cy, Mes, N₃, as abbrev_x\*'s Ph … TIPS); formula labels and compositions `Fragment` (OTf, NHBoc, SnBu₃, ring NTs); labels typed on Pd `Unspecified` with the expansion inside (PMe₃, PCy₃, P(*t*-Bu)₃; ChemDraw read IPr as I + Pr); labels it can't interpret `Unspecified` with **no** inner fragment (L, Lₙ, dppf, XPhos, P(*o*-tol)₃, Bpin, *p*-Tol) | the template's; a generated one: registry `nickname: true` → `Nickname` + IsNickname, else `Fragment`; a text label `Unspecified`, no fragment. **Deliberate difference:** left-justified, P(*o*-tol)₃, Bpin, *p*-Tol keep their chemistry as a `Fragment` (RDKit reads them back); right-justified they are ChemDraw's `Unspecified` form (below) |
| Templates | — | `presets/cdxml/<preset>.nicknames.xml` from abbrev_x, abbrev_2_x and ligands_x (left-justified forms; OTs's right-justified one turned 180°) and metals_x: 55 keys. PMe₃'s is now ChemDraw's (ligands_x\*: methyls on the cross), not PPh₃'s cut down. Z, CrossingBonds, BondCircularOrdering, NeedsClean and AS / BS / AtomID are dropped |
| Generated fragment | — | any group, formula or composition without a template (`cdxml_writer.generated_nickname`): RDKit 2D coordinates of its SMILES scaled to BondLength, attachment atom at the origin, ExternalConnectionPoint BondLength − 0.05 out on −x; heteroatoms Element and NumHydrogens, charges, bond orders. Gate 4c passed (below). A free anion (TfO⁻): no ExternalConnectionPoint, its group on −x, the inner O `Charge="-1"` (below) |
| Label with no bonds (free anion, TfO⁻) | ChemDraw left-justifies any bond-less label whatever is stored, the first glyph's kerned advance centered on the node (node − text p.x: TfO 3.05, AcO 3.33, TsO 2.50, MsO 4.17); it drops a `Charge` on the node (the inner O keeps it; Analysis shows no charge), and a `NeedsClean` node expands with a "formula changed" warning (free_anion_variants_x1.0 re-save, user 2026-11-30: stored OTf showed OTf; stored TfO showed TfO with the sign over T) | the displayed text (TfO) Left from where it is drawn, the node on its first glyph, no node `Charge`, no `NeedsClean` (`cdxml_writer.free_label`); the inner O stays at the drawn O, so the sign and dots bound to the node stay at the O. Gate 4c passed 2026-11-30: m1_free_anions_x1.0 re-saved by the user (ChemDraw 26.1) shows TfO⁻ / AcO⁻ / TsO⁻ / MsO⁻ as drawn; `--diff` pairs every node, inner atoms unmoved, label p ≤ 0.01 pt, the 4 signs and TfO⁻'s 3 lone pairs unchanged and still bound |
| Two-bond label (ring NTs) | one ExternalConnectionPoint per bond, BondLength − 0.05 along it (14.35 at ×1.0), some with `ExternalConnectionNum` 1 / 2; the inner `<fragment ConnectionOrder="ecp1 ecp2">`; the node `BondOrdering="bond1 bond2"` (outer bonds in the same order) | the same, ExternalConnectionNum always; the group turned (or mirrored) to fit both bonds by least squares, each ECP then put exactly on its bond |
| Label `<t>` | key text; `<s>` runs by style: plain and count digits face 96, an italic prefix 98 (*t* \| -Bu), a typed letter subscript 32 + 2 (Lₙ's n: 34); NTs below / above: `LabelAlignment` Below / Above, `LineStarts` "2 4" / "3 5", p.y 3.59 below the node / 4.98 above it (`cdxml.tail_above_rise` 8.57 / 6.90 / 5.43) | the same (`cdxml_writer.label_runs`) |
| p of N₃ and Ts | right-justified N₃: p.x the end of the ₃ centered on the atom (not of the drawn text, 0.70 further); Ts left-justified: p and box 0.55 right of the drawn glyphs (T's kerned advance centered) | `Label.internal_dx` |

**Gate (passed 2026-11-03):** `scripts/cdxml_gate.py --phase 4c` writes abbrev_2_x1.0, ligands_x1.0,
m1_abbrev2_x1.0 (a template, generated fragments for MEM and the spec's own group, OTBS, ring
NTs, Ln and dppf, *t*-Bu, N₃) and label_variants_x1.0; the user re-saved them in ChemDraw 26.1.
`--diff`: every node paired; every nickname's inner atoms and bonds kept (abbrev_2 80, ligands
19, m1_abbrev2 8; largest inner move 0.000); ring NTs keeps both ECPs, ConnectionOrder and
BondOrdering; text and Unspecified labels keep NodeType, no fragment and their `<s>` faces;
label p and boxes move ≤ 0.07 pt (rounding). ChemDraw adds AS / BS / AtomID /
BondCircularOrdering, `Warning="ChemDraw can't interpret this label."` on L, Lₙ, dppf, XPhos,
(*o*-tol)₃P, and `Warning="An atom in this label has an invalid valence."` on PMe₃, PCy₃,
P(*t*-Bu)₃ (P with four bonds) and IPr / PrI: the same warnings as in its own ligands_x1.0
(16 + 20). It also gives the left-justified IPr an inner fragment (I + Pr, 5 atoms, 1 ECP), as in
its own file: ChemDraw's chemistry for IPr is iodopropyl, which a text label can't prevent.

**Stored text of right-justified labels (user review of the phase 4c files, 2026-11-03).**
ChemDraw reverses a right-justified label it reads (OTf, SnBu₃: the key is stored). For the rest,
the review showed two failures:
- Bpin stored as pinB, a Fragment with its inner fragment, Right: ChemDraw showed **Bnip**
  (it reversed the unknown text glyph by glyph). Its own typed pinB survives only as an
  Unspecified node with its Warning and no inner fragment.
- IPr written Left-justified at the drawn start: ChemDraw showed **PrI** (it re-justified the
  label from its bond and reversed I + Pr).

Resolved by `label_variants_x1.0.cdxml` (`cdxml_gate.py --phase 4c`, four candidate forms per
row; user, 2026-11-03): only row B shows IPr and only row C shows pinB. So, right-justified:
- a text label ChemDraw reads as a formula (IPr) stores the text whose token reversal is ours
  (PrI; `abbrev.chemdraw_stored`), Unspecified, Right;
- a label ChemDraw can't read (Bpin, P(*o*-tol)₃, *p*-Tol, a spec's own group) is ChemDraw's own
  form: Unspecified, `Warning="ChemDraw can't interpret this label."`, no inner fragment, the
  displayed text (pinB, (*o*-tol)₃P, XyzO). It has no chemistry in ChemDraw (no Expand Label);
  left-justified, the same labels keep their generated or template fragment.
`abbrev.chemdraw_tokens` approximates ChemDraw's reading: the registry's groups less *o*-tol and
*p*-Tol (measured as unknown). (o-tol)₃P in row C is assumed to behave as pinB (same form).

Also from that review: `cdxml_to_molfile.py` reads a label typed as its `reversed:` text (pinB)
as its key, so abbrev_2_x\*'s left Bpin is a template; and a label atom never carries RDKit's
radicals (the SnBu₃ template's Sn had drawn a carbene lone pair).

### 13.4 Charges and Lewis structures (phase 4b; source: charges_lewis_x1.0 / x0.8 / x0.6)

charges_lewis_x\* is the user's ChemDraw 26 edit (2026-10-28) of `cdxml_gate.py
--lewis-draft`. Row 1 drew our charge structures without charges, and the user added them with
ChemDraw's tools. Rows 2–4 drew our Lewis structures in ChemDraw's objects, and the user kept
them. Measured with `measure_refs.py --charges-lewis`.

| Object | ChemDraw (charges_lewis_x\*) | Written |
|---|---|---|
| Circled ⊕ / ⊖ | `<graphic SymbolType="CirclePlus\|CircleMinus">`, `<represent attribute="Charge">`, BoundingBox (center, center x − 7.5 / 6.0 / 4.5, center y); drawn ring 3.59 / 2.89 / 2.24, bars 3.93 / 3.27 / 2.60 | the same; dx `cdxml.circled_box_dx` |
| Symbol size | ChemDraw draws a symbol from its box dx: Plus / Minus bars 3.93 at dx 7.5, 3.27 at 6.0, 2.60 at 4.5, 2.73 at 4.8, 1.80 at 2.7; Electron dot radius dx / 9 (0.833, 0.667, 0.533, 0.5). A symbol the user adds gets 0.75 × LabelSize; m1_set_x\*'s and mech_basic_x\*'s have their own dx | plain signs and dots keep `charge_box_dx` / `electron_box_dx` (their drawn sizes match §2.2 and §4.2's dots) |
| 2+ / 2− | no symbol: the user typed "Fe2+" into the label (superscript run, face 64; `Charge="2"` kept), but "O2−" lost the atom ("ChemDraw can't interpret this label": no Element, no Charge; RDKit reads C) | `Charge` ±2 and one free `<t>` "2+" / "2−" at digit size with `InterpretChemically="no"`, its ink centered where the drawing centers digits and bars; no symbol (user decisions 2026-10-28 and 2026-10-29, after the gates below) |
| "+3" (charge_labels) | the user typed "Fe+2" into the label, `Charge="2"` | `Charge` from the SMILES; one free `<t>` "+3", `InterpretChemically="no"` |
| Two unpaired electrons (CH₂) | two Electron symbols bound to the node; ChemDraw sets `Radical="Singlet"`; RDKit reads two radical electrons | the same |
| Singlet carbene / nitrene (`[CH2]`, `Cl[C]Cl` not in `triplet:`) | no reference | its pair a LonePair bound to the node, plus `Radical="Singlet"` so ChemDraw adds no H; unmeasured, ungated (Open 23) |
| Lewis, dots for bonds | bonds `Visible="no"`: ChemDraw hides them and keeps the chemistry. Shared pairs: free LonePair symbols, kept | the same |
| Lewis, bond lines | ordinary bonds, lone pairs bound LonePairs | the same |
| Assigned electrons | an Electron near a node becomes a radical: ChemDraw set `Radical` on HCN's C (Singlet), N and H (Doublet), and RDKit reads `[H][C]#[N]` | pairs: free LonePairs; an odd electron: a filled oval, `<graphic GraphicType="Oval" OvalType="Circle Filled">`, BoundingBox (center, center x + r, center y), Center3D / MajorAxisEnd3D / MinorAxisEnd3D, r = `lone_pair.dot_radius` (unmeasured form, user decision 2026-10-28) |
| Oxidation states | the user drew "+" with the charge tool (bound: every H got `Charge="1"`, RDKit reads `[H+]`) and "2−" as free text | free `<t>`s ("+", "2−"), `InterpretChemically="no"`; `Charge` unchanged |

ChemDraw flags many Lewis atoms "This atom has an unusual number of lone pairs" (CO₂, nitrate,
HCN, in both forms), but keeps them. Molecules RDKit reads from the reference (row 1, the user's
charges): C[N+](=O)[O-], C[CH+]C, C=C[O-], [Fe+2] (twice), C (the broken O²⁻) and [CH2] with two
radicals.

**Gate, round 1 (2026-10-28, `scripts/cdxml_gate.py --phase 4b --diff` on the user's
ChemDraw 26 re-saves of m1_charges, m1_lewis, m1_lewis_lines and m1_lewis_assigned, x1.0, as
first written: digit signs and Lewis electrons as free symbols):**
- **ChemDraw ignores `<represent>` and binds every symbol to the nearest atom on open** (ties,
  such as a shared pair centered on its bond, stay free with "Chemical symbol is not associated
  with an atom"), then recomputes each atom's `Charge` and `Radical` from its symbols:
  - nitromethane's circled ⊕, 9.66 pt from the =O and 10.04 from the N, became the O's
    (RDKit: `CN(=[O+])[O-]`);
  - the free signs of Fe²⁺, O²⁻ and "+3" were bound, and their charges became ±1 (`[Fe+]`,
    `[O-]`);
  - every oxidation-state "+" made its H a H⁺, the "2−" signs made C and O −1, and HCN's
    single assigned electrons made radicals again.
- Lewis structures in both forms kept their chemistry (RDKit SMILES unchanged); off-center
  shared pairs were bound to the nearer atom ("unusual number of lone pairs" warnings only).
  Labels and boxes within 0.01 pt; every symbol unmoved.
- Fixed: every sign nearest its own atom (§2.2), digits and oxidation states as free text, odd
  electrons as ovals.

**Gate, round 2 (2026-10-29, the user's re-saves of m1_charges and m1_lewis_assigned as
fixed):**
- Every bound sign stayed on its atom (nitromethane's ⊕ included; 9.48 pt from N, 12.68 from
  =O) and every symbol and label stayed put.
- The ovals work: ChemDraw keeps all four at our centers and draws them at radius 0.83–0.84
  (`lone_pair.dot_radius` 0.833). It rewrites them as BoundingBox (axis end, center) and
  `OvalType="Filled"`. HCN's formal-charge view now keeps its chemistry.
- **Still wrong (open):**
  - ChemDraw drops `Charge` from an atom with no sign symbol: Fe²⁺ came back Fe and O²⁻ came
    back O (RDKit `[Fe]`, `O`).
  - It read each free "+" text next to an H as a charge: the text disappeared and the H became
    H⁺. The "2−" texts (U+2212) it left alone.
- Round 3 (2026-10-29, re-saves of m1_charges and m1_lewis_assigned): `InterpretChemically="no"`
  on the free charge texts (ChemDraw writes it on two scheme_wrap_x1.0 captions) **does not
  help**: ChemDraw still converted all six oxidation-state "+" texts beside H into charges
  (the text gone, the H a H⁺). "2+", "2−" and "+3" texts survive unchanged; O²⁻'s O gets "An atom
  in this label has an invalid valence" once its charge is dropped. Still open: a lone "+" or
  "−" text next to an atom.
- Not fixed, by decision (user, 2026-10-29: "SVG is the primary output, and CDXML is for the
  appearance, not the chemistry"): an atom whose charge is drawn as text (2+ / 2−, a
  `charge_labels` text, an oxidation state on a formally charged atom) has no sign symbol, so
  ChemDraw drops its `Charge`. ChemDraw's own form, a superscript label run ("Fe" + "2+"), keeps
  the charge but sits lower than our placement, and a true minus in it ("O2−") loses the atom.

**Gate, Lewis geometries (2026-12-01, the user's ChemDraw 26 re-saves of all six phase 4b files,
m1_lewis_geometry and m1_lewis_geometry_lines added; the 2026-10-29 re-saves are in
`resaves/phase4b_2026-10-29/`):**
- Every LonePair box came back unchanged (0.00 pt), the diagonal ones on 30° and 60° directions
  included: ChemDraw keeps a pair's BoundingBox as written, at any angle.
- Free shared pairs: ChemDraw bound the off-center ones to the nearer atom, as in round 1
  (m1_lewis_geometry 59 free → 14, m1_lewis 44 → 20; "unusual number of lone pairs" warnings
  only). They stay where we put them, and the chemistry holds.
- PCl₅, SF₄, SF₆, XeF₂, XeF₄ and I₃⁻ keep every bond (50 of 50 in both forms) and RDKit reads all
  17 species unchanged from the re-saves, in both forms; the turned charge signs stay bound to
  their atoms, unmoved.
- m1_charges and m1_lewis_assigned repeat the open items above (Fe²⁺ / O²⁻ lose `Charge`, the
  oxidation-state "+" beside H becomes H⁺); nothing new.

Hypervalent halogens (C3, re-save 2026-12-02, `reference_renders/resaves/phase4b/m1_lewis_interhalogens_x1.0`):
ClF₃, BrF₅, IF₇ and ICl₄⁻ come back with every node and bond (0.01 rounding), no valence warning, and
"This atom has an unusual number of lone pairs" on 8 atoms; ChemDraw keeps them as drawn.

## 14. Chairs and crossings (source: chair_x1.0 / x0.8 / x0.6, ChemDraw 26.1.0.6801)

chair_x\* (the user, 2026-10-29), in CDXML order: two bare chairs from ChemDraw's Conformers
templates (`chair`, `flipped`); methyls on all six axial positions; on all six equatorial
positions; β-D-glucopyranose; an axial OAc; then seven crossing cases (single over single at 30°,
60° and 90°, single over double, double over single, a wedge over a single, a crossing next to a
CH₃ label; x0.8 / x0.6 have the last one without its label). Each crossing case is two
fragments; the front bond was brought to front. `measure_refs.py --chair`, `--crossing`.
Templates: `templates/chair/` (`cdxml_to_molfile.py`; crossing fragments merged, front bonds by
Z in `<reference>__<n>.front.json`).

### 14.1 Chairs (exact: ChemDraw's templates)

| Item | x1.0 | x0.8 | x0.6 | Notes |
|---|---|---|---|---|
| `chair.vertices` (pt from vertex 1, y down) | (0, 0) (−7.20, 12.47) (6.65, 8.51) (20.57, 12.47) (27.78, 0) (13.93, 3.96) | ×0.8 within 0.01 | ×0.6 within 0.01 | fragment 1; bonds 14.40–14.48 (x1.0): three pairs of parallel bonds, the two "middle" bonds 14.47 / 14.48 |
| Flipped chair | the exact mirror of `chair.vertices`: vertex k mirrors vertex (4 − k) mod 6 (0-based) | same | same | 2026-10-29 (user: the flip should be an exact mirror; mirroring fragment 1, which the axial and equatorial fragments 3–4 use). ChemDraw's own flipped template (fragment 2; β-D-glucopyranose, fragment 5, is drawn on it) is **not an exact mirror**: (0, 0) (7.20, 12.47) (21.13, 8.82) (34.97, 12.47) (27.78, 0) (13.85, 3.65), its middle vertices 0.31 pt (x0.8: 0.25, x0.6: 0.19) farther apart in y than the mirror's (8.51, 3.96), bonds 14.31–14.40 against the chair's 14.40–14.48. The same at all three sizes, so it is the template, not the drawing. Not used: our flipped chairs differ from ChemDraw's by up to 0.31 pt at those two vertices (and their substituents) |
| Axial bonds | vertical, 14.400 long | 11.520 | 8.640 | fragment 3; up at vertices 1, 3, 5 of `chair` (the right tip, 5, up; the left tip, 2, down) |
| Equatorial bonds, direction per vertex | −165°, 165°, −120°, 15°, −15°, 60° (± 0.05) | same | same | fragment 4 (deg ccw from +x, y up). At the middle vertices (3, 6) exactly parallel to the ring bond one removed; at the other four ChemDraw's 15° snap, **0.85–0.98° off** that parallel (15.9° bonds). β-D-glucopyranose (flipped template) agrees with the mirror at all five substituted vertices (0.24–0.37° off parallel there). Length = bond length (14.39–14.40) |
| Ring O of a pyranose | flipped vertex 5 | 5 | 5 | fragment 5 (`chair.heteroatom_vertex`): the back right |
| Bond ends at labels on chair bonds | §2.1 model | | | OH at 15°, −60°, 90°, ring O at 120° / 14.7°, OAc at 90°: within 0.08 pt (`tests/test_chair_vs_chemdraw.py`) |
| Depth | — | — | — | ChemDraw's Z (CrossingBonds pairs): an axial bond up from a lower ring atom is in front of the upper ring bond it crosses (axial OAc too); the lower ring bonds are in front of an axial bond down from an upper ring atom. So: lower on the page = nearer, and a substituent takes its ring atom's depth |

Not measured, chosen (`chair.py`): which flip (A-values, the bulkier groups equatorial; Eliel
& Wilen, Table 11.7: chemistry data, not style); where the ring goes on the templates
(crowding, then a ring heteroatom on vertex 5 of the flipped template, carbocycles on the
unflipped one, then fewest crossings, then the first substituted ring atom farthest right);
second-shell atoms on a 120° zigzag (iPr, Et, CH₂OH); RDKit for the rest. β-D-glucopyranose's
C3 / C4 HO labels overlap at the default bond length, in ChemDraw's drawing (fragment 5) as in
ours; `validate.py` reports it.

### 14.2 Crossings (exact)

| Item | Value | Notes |
|---|---|---|
| Which bond is cut | the lower Z | all 30 crossings (10 per preset): the higher-Z bond is drawn whole, the other has a gap |
| Gap edge | a line parallel to the front bond's outline on each side | the rear line's two corners at a cut end lie the same distance from the front axis (spread 0.000 for lines, 0.04 along a wedge's slanted side), so the end is oblique except at 90° |
| Gap edge distance | front half-extent + `margin_width` × `ratios.crossing_clearance_per_margin` (1.0; measured 0.991–1.005) | half-extent: lw/2 for a single bond (30°, 60°, 74°, 90°); the outer line's **center** (s/2, not s/2 + lw/2) for a centered double in front; the outline half-width at the crossing for a wedge. A double behind: both lines cut on the same edges |
| Next to a label | the rear line keeps the stub between its label clip and the gap | chair_x1.0 H₃C case: a 0.52 pt stub left of the gap (ChemDraw's; we draw it too) |

Implemented as: `draw_mol.Drawer.crossings` (axes that cross, no shared atom; front: nearer
`Atom.z`, then `Molecule.front` (spec `front:`), then the later bond, as ChemDraw puts what is
drawn later on top), `strip_edges`, `cut_pieces` (per line, so each line of a rear double bond
gets its own oblique ends), `main_segments` / `chains` (a cut main line ends one chain and
starts another; the joins stay at the atoms), `cut_polygons` (a piece in a chain is stroked to
its inner corner plus a cap polygon to the outer corner; a loose piece is one polygon). Not
measured: a rear wedge (clipped on the strip edges) and a rear hashed bond (a hash inside the
strip is dropped); an offset double or a triple in front (its outermost line center on each
side). `label_checks.check_labels` reports bond lines of unrelated bonds that touch without
a gap. CDXML: bonds get Z in depth order, rear first (`cdxml_writer.z_order`), no
CrossingBonds written; our export of chair_x1.0's templates has the same front bond as
ChemDraw's file at all 10 crossings. Gate (`cdxml_gate.py --phase 5`): passed (re-saves of
2026-10-29 in `reference_renders/resaves/phase5/`; closed by the user 2026-11-05). chair_x1.0 pairs
all 83 nodes and has the same front bond at all 10 crossings. The m1_chair_x1.0 re-save does not
line up with the current export (cause not traced): menthol is in a different chair pose and the other species sit
0.3–0.6 pt away, so its diff pairs 3 of 41 nodes and compares no crossings. A chair's CDXML has no wedges (ChemDraw's own chairs have none either), so
ChemDraw reads its ring stereocenters as undefined.

| Check | Worst | Test |
|---|---|---|
| M1 items on the chair templates (bond lengths, line widths and offsets, labels, ends at labels, wedge) | 0.076 / 0.069 / 0.075 pt | `tests/test_chair_vs_chemdraw.py::test_exact_geometry_within_tolerance` |
| Cut ends, distance from the front axis, both corners | 0.014 / 0.006 / 0.010 pt | `tests/test_chair_vs_chemdraw.py::test_crossing_cuts_within_tolerance` |

### 14.3 Fused and spiro chairs, and the boat (source: chair_2_x1.0, ChemDraw 26.1.0.6801; `measure_refs.py --chair-2`)

chair_2_x1.0 (the user, 2026-12-11), in CDXML order: trans-decalin, cis-decalin, a spiro chair
with a cyclopentane, a boat cyclohexane. No substituents. Only trans-decalin and the spiro
compound's chair are ChemDraw's template; the rest was drawn by hand with ChemDraw's 15° snap,
so those numbers are approximate and our shapes come from rules on the §14.1 template (user,
2026-12-14), checked against the drawing.

| Item | Measured | Rule (ours) | Notes |
|---|---|---|---|
| trans-decalin | two copies of the `chair` template (0.01 pt), the second one translated by vertex 1 − vertex 5; the second ring leaves both fusion atoms along their equatorial directions (0.87–0.97° off, the template's own parallels) | the second ring is the template sharing the fusion bond exactly, unrotated | exact |
| cis-decalin | one ring on the template, hand-snapped (0.19 pt); the other the template mirrored and turned 74.6° (0.09 pt); it leaves one fusion atom axially (exactly vertical) and the other equatorially (0.02° off) | the second ring is the template, turned and mirrored as needed, fitted (least squares) to the shared bond and the two bonds that leave it along the host's axial and equatorial directions; the shared atoms keep the host's positions | within 0.30 pt of the drawing |
| Spiro cyclopentane | the chair is the template (0.01 pt); at its left tip the pentagon leaves along the axial (exactly) and equatorial (164.07°, the ring parallel, not the 165° snap) directions; the other three atoms are hand-placed (bonds 13.89–14.70) | the two bonds at the spiro atom on the axial and the ring-parallel equatorial directions (as ChemDraw, not the preset’s 15° snap), one bond length; the other two atoms close a pentagon with equal bonds, symmetric about the bisector of the spiro angle | within 0.38 pt |
| Spiro cyclohexane | — (not drawn) | a second template chair at the spiro atom, turned (and mirrored) so its two bonds there lie along the axial and equatorial directions (best rotation: 0.42° off at a tip vertex) | user, 2026-12-14: derived, no reference |
| Boat | hand-drawn: a horizontal base (bonds 14.40), the stern up right (14.40 at 75° and 30°), the bow up left by eye (16.94 and 6.73), the bow's front bond crossing the back base bond (front by Z) | the `chair` template turned −15.88° so its middle bonds are horizontal: its base and right tip are the boat's base and stern; the bow is the stern mirrored about the vertical line through the base's centre (bow bonds 18.52 front, 8.35 back); the front bow bond is in front at the crossing, the back base bond cut (§14.2). Substituents: the turned chair's axial and equatorial bonds (the stern, base vertices 4 and 6 as on the chair; the bow and base vertices 3 and 1 their mirror images), so the flagpoles lean in by the turn | user, 2026-12-14, from candidates (build/scratch/f8): the stern matches the chair's tip, 0.2 pt from the drawing's. Substituents: user, 2026-12-15 (not vertical: as on a chair turned into line with the boat) |
| Steroid A/B rings | — | 5α as trans-decalin, 5β as cis-decalin | user, 2026-12-14: no separate reference |

**Gate (phase 17, passed 2026-12-15):** `cdxml_gate.py --phase 17` writes chair_2_x1.0's templates and
m1_chair_2_x1.0. ChemDraw's re-saves pair every node and record the same front bond (CrossingBonds, by Z)
at every crossing. The boat's back base atom, next to the front bow bond, gets ChemDraw's "This atom is
very close to another atom or bond." warning; ChemDraw's own boat in chair_2_x1.0 carries the same one.

## 15. Catalytic cycles (source: arcs_x1.0 / x0.8 / x0.6, arcs_eq_x1.0 / x0.8 / x0.6, ChemDraw 26.1.0.6801)

arcs_x\* (the user, redrawn 2026-10-30): ChemDraw arc arrows (the arc tool) at 60°, 120° and
180° (59.6–60.1° as drawn), each tail and tip level, drawn counterclockwise and clockwise (not
flipped: a flipped copy keeps a stale Center3D and its MinorAxisEnd3D turns to −r); x1.0 has them
with large and standard heads, x0.8 and x0.6 with standard heads. ChemDraw has no cycle layout and no arc equilibrium arrow, so everything else in
a cycle is our placement (§15.2). Method: `measure_refs.py --arc` (`arc_summary`).

### 15.1 Arc arrows (exact)

| Item | x1.0 | x0.8 | x0.6 | Notes |
|---|---|---|---|---|
| Circle | the center on the chord's bisector, R = chord / (2 sin(\|AngularSize\| / 2)), on the page's left of tail → head for a positive AngularSize (`measure_refs.arc_circle`): Center3D and the `<graphic>`'s stored center within 0.07 (Head3D, Tail3D and AngularSize are rounded) | same | same | AngularSize = the sweep, + counterclockwise on the page, − clockwise |
| Tip | Head3D, on the circle | same | same | |
| Notch | on the circle (within 0.005), the chord to the tip = `head_inset` (7.878–7.879 large, 5.250–5.251 standard; counterclockwise) | 5.247–5.255 | 5.228–5.230 | the arc from notch to tip is 0.005–0.014 longer |
| Head axis | the chord notch → tip (within 0.01°): the straight head, not bent, symmetric about the chord | same | same | 2.1–5.9° off the tangent at the tip (x0.6: up to 7.2°); the back corners stand 1.43–2.43 off the circle, the outer one farther |
| Head shape | the straight head (§3.1) of the same variant: length 9.00 / 6.00, half-width 2.31–2.32 / 1.55–1.57, the same back edge and 0.05 hairline (counterclockwise) | 6.00, 1.57 | 5.98, 1.56 | `arrow.heads` |
| Shaft | width 0.60, a stroked path between Tail3D (within 0.007) and the notch, always stroked counterclockwise: from the tail on a counterclockwise arc, from the notch on a clockwise one | same | same | `measure_refs.arc_shaft` |
| Clockwise heads | the same shape (inset / length 0.875) on the chord (within 0.01°), the tip on Head3D, but scaled: length / measured 0.980, 0.983, 0.972 (standard) and 1.031, 0.991, 1.028 (large) at 60°, 120°, 180° | 0.979, 1.011, 0.973 | 1.028, 1.010, 1.021 | no pattern found (not radius, sweep or chord; x0.6's counterclockwise heads also moved from 1.000 to 0.996 between two saves of the same arcs): ours is the measured head both ways |
| Shaft cubics | ≤ 90° pieces from the tail; the 90° ones with handle 0.551915 r, the last (to the notch) 1–3.5 % shorter than an exact arc's, no closed form found. Up to **0.33 pt off the circle** (180°; 0.15 at 60°, 0.015 at 120°) | 0.24 | 0.15 | ChemDraw's approximation of its own circle: ours is the circle (`geometry.arc_segments`, equal pieces ≤ 90°, error < 0.03 % of r) |
| CDXML `<arrow>` | `AngularSize` (− clockwise; one decimal, none when whole), `Center3D` = the center, `MajorAxisEnd3D` = center + (r, 0), `MinorAxisEnd3D` = center + (0, r) (y down) in both directions, Head3D, Tail3D; head attributes as §13.1 | same | same | `cdxml_writer._Writer.arc` (§15.3) |
| CDXML `<graphic>` | `GraphicType="Arc"`, `SupersededBy` the arrow, `BoundingBox` = Head3D then the true center, `AngularSize` 90 for the 59.6–60.1° arcs (120 and 180 for the others; −90, −120, −180 clockwise) | same | same | the 60° value is unexplained; ours writes the whole-degree sweep, at least 90 (fits all three; Open 24) |
| `<arrow>` BoundingBox | 0.46–0.47 out from the ink on the tail side and top; the bottom 1.3–5.9 **inside** the ink for 60° and 120° arcs | | | not modelled (ChemDraw recomputes boxes, §13.1 gate) |

Implemented as `arrows.arc_arrow`: the shaft is the arc from the tail to the notch, and the head
is the straight `head_marker` with its origin at the notch, turned in the marker frame by the
angle from the arc's end tangent to the chord (`arc_turn`, one `<marker>` id per turn, so SVG's
`orient="auto"` puts it on the chord).

Arc equilibrium arrows (arcs_eq_x\*, the user, 2026-10-30: balanced and favoring products at
60°, 120° and 180° both ways, standard heads at every scale and large at x1.0; and headless
arcs). `measure_refs.py --arc-eq` (`arc_eq_arrows`); `arrows.arc_equilibrium_arrow`:

| Item | Measured | Ours |
|---|---|---|
| Shafts | two concentric arcs at R ± 0.900 (`ArrowShaftSpacing` 300), the one pointing at Head3D on the left of travel (outside for a clockwise arrow) | the same |
| Balanced | **no stagger**: each shaft's butt on its end of the arc (Tail3D / Head3D, within 0.01), its notch a head inset from the other end, its tip at that end ± 0.3 (+ clockwise, − counterclockwise) | each shaft end to end, tip at the end |
| Favoring products | the long shaft as a balanced one; the short one centered, L / 3 butt to tip (`ArrowEquilibriumRatio` 300), at 1.13–1.31 inside the circle (clockwise) or 0.61–0.83 outside (counterclockwise), not ±0.90 | short shaft L / ratio, centered, at ±spacing / 2 |
| Half heads | the straight half head on its own shaft's chord, its tip and notch on the shaft's **center line** (tip offset = the shaft's, ±0.90) | the same (straight half heads have them on the inner edge, §3.6) |
| CDXML | one `<arrow>`: `ArrowheadHead` and `ArrowheadTail` `HalfLeft`, `ArrowShaftSpacing` 300, `ArrowEquilibriumRatio` 300 when unbalanced, after `AngularSize`; Head3D / Tail3D the ends on the center circle; `<graphic ArrowType="HalfHead">` | the same; favoring reactants written reversed (Head3D at its start), as straight ones |
| Headless arc | `<arrow>` without `ArrowheadHead` (keeps the size attributes), `<graphic>` without `ArrowType` and its AngularSize the **other sign** from the arrow's; stored slightly elliptical (axes 0.10–0.23 apart) | a circle; the same attributes |
| `<graphic>` AngularSize | the arc tool's: the smallest of 90 / 120 / 180 / 270 that holds the sweep (113.7° → 120, 74.3° → 90) | the same |
| Glitches (left out) | x1.0's large balanced arrows are stored as ellipses (minor axis 60.16 vs major 80.84 at 60°) and drawn short or off the circle (the user: a ChemDraw bug) | — |

| Check | Worst | Test |
|---|---|---|
| Shaft offset, butt and notch along the arc | 0.45 pt (x0.6's 60.6° short shafts: 1.16) | `tests/test_arc_vs_chemdraw.py::test_arc_equilibrium_vs_chemdraw` |
| Head points to ChemDraw's head ink | 0.65 pt | the same |
| CDXML attributes, rewritten on ChemDraw's circles | 0.1 pt (headless: 0.25) | `tests/test_cdxml_cycle.py::test_reference_arcs_rewritten` |

| Check | Worst | Test |
|---|---|---|
| Shaft start and notch (counterclockwise; clockwise: the start, and ChemDraw's notch on the circle) | 0.006 / 0.006 / 0.022 pt | `tests/test_arc_vs_chemdraw.py::test_arc_shaft_ends_and_circle` |
| Head vertices and controls (tip, corners, back edge, notch), counterclockwise | 0.053 / 0.053 / 0.073 pt (the mean half-width, §3.1) | `tests/test_arc_vs_chemdraw.py::test_arc_head_on_the_chord` |
| Clockwise: tip; head on its chord; shape, scaled ≤ 3.5 % | within 0.1 pt; 0.05°; inset / length within 0.005 | the same test |

### 15.2 Cycle layout (ours, unmeasured; `cycle.py`, presets' `cycle:` keys)

Rules settled on the spike renders (`scripts/cycle_spike.py`, retired 2026-11-03 once `cycle.py` replaced it; user decisions 2026-10-29: equal
free arcs, labels inside the circle, tails as tangent arcs). Values at x1.0; x0.8 / x0.6 are x1.0
× k rounded to the 0.5 grid (`tail_join_in`, `tail_join_out` and `tail_turn` unchanged; the spike's 0.38 / 0.62 joins rounded to the 0.1 grid).

| Rule | Key (x1.0) |
|---|---|
| Species box = its ink plus its compound number, centered on the circle; the first at 12 o'clock (or `cycle.start_at`: left, bottom, right or degrees; inbox 2026-12-01), then round in `direction` (two steps or more: with two, the second sits opposite) | — |
| Several species at one position (a list in `from` / `to`; inbox 2026-12-01) make one box with "+" between: a scheme row (centers or rings on one axis, `plus_gap` each side of the '+', numbers on one baseline) at a position nearer 12 / 6 o'clock, a column (ink centered, each number under its species, `plus_gap` above and below the '+') nearer 3 / 9, judged at the equal-box angles; `cycle.stack: row` / `column` sets every list position (user request 2026-12-01) | `scheme.plus_gap` |
| The radius and angles come from the boxes: each arc ends `clear` from its species' box (Euclidean, so a box corner is rounded); boxes keep `clear` from each other | `cycle.clear` 9.0 |
| Radius: the smallest one where the arrow length ≥ `scheme.arrow_min_length` + `tail_room` × (tails on the step's busier side), for the most demanding step | `cycle.tail_room` 24.0 |
| At that radius the arc ends then come in to `clear` from the position's ink hull (the convex hull of its species, numbers and '+' signs: an empty box corner no longer holds an end back, and an end never enters a hollow; user decision 2026-12-14), and the angles are reset to equal free arcs between those ends; if labels or boxes no longer fit, the radius grows (at most 20 %) | `cycle.clear` 9.0 |
| Equal free arcs: each θk is set so every arrow is the same length (a wide species takes more of the circle) | — |
| Step labels inside, on the inward line through the arc's middle, every ink corner ≥ `label_gap` inside the circle; the radius grows until labels keep `label_clear` from species, and `label_pair_clear` (one caption em; 4.0 read as one line, user decision 2026-10-30) from each other and from the center text (a two-step cycle puts both labels level with it; 2026-11-30) | `cycle.label_gap` 6.0, `cycle.label_clear` 4.0, `cycle.label_pair_clear` 10.0 |
| Tails: an arc of `tail_radius` tangent to the circle from outside, turning `tail_turn`; entering ones join at `tail_join_in` of the arc (earlier ones `tail_room` further back), leaving ones at `tail_join_out` (later ones further on); a leaving tail is an arc arrow (§15.1). Tails don't change the radius | `cycle.tail_radius` 20.0, `cycle.tail_turn` 80°, `cycle.tail_join_in` / `_out` 0.4 / 0.6 |
| Tail text or structure `tail_text_gap` beyond the free end, along the tail, then slid back along it until its ink hull is `tail_text_gap` from the tail (path and head; user decision 2026-12-14); the slide stops short where the item would come within `clear` of a position's ink hull or a circle arrow, or clash (below); consecutive texts share a tail (", ") | `cycle.tail_text_gap` 2.5 |
| Tails on one step join the arc at least `tail_join_clear` apart (along the arc), every entering join upstream of every leaving one | `cycle.tail_join_clear` 12.0 |
| A crowded tail (path or item within `label_clear` of a species, label, earlier tail or the arrows; a join within `tail_join_clear` of another on its step, or out of order) tries radius ×1.3 / ×1.6, turns 65° / 100° / 50° / 120° and joins shifted 0.06 away from the arc's middle, 0.06 toward it, 0.12 away, 0.12 toward; the item is measured by its ink hull, an earlier tail by its ink. Still crowded: every arrow grows 4 pt at a time (at most 64), as meshed interacting cycles do; then a `validate.py` problem | — |

### 15.3 CDXML export (`render.py`, `cdxml_writer.cycles_records`)

Every arrow and tail is a ChemDraw arc arrow as §15.1: an `<arrow>` with its legacy
`<graphic GraphicType="Arc">`, on the drawn circle. Rewritten on ChemDraw's own circles, the
arcs_x\* and arcs_eq_x\* arrows and graphics come back within 0.1 pt (headless 0.25),
AngularSize within 0.1° (`tests/test_cdxml_cycle.py`):

| Item | Written as |
|---|---|
| Forward arrow, leaving tail | an arc with `ArrowheadHead="Full"`; a tail on its own circle (§15.2) |
| Equilibrium arrow | ChemDraw's arc equilibrium arrow (§15.1), one `<arrow>` on the center circle |
| Entering tail | a headless arc (§15.1), drawn from the free end to the join |
| `<arrow>` BoundingBox | the drawn ink (ChemDraw's is not modelled, §15.1) |
| Captions | step labels, tail texts, the center text and compound numbers, as §13.1 (Left) |
| `<scheme>` | one, with a `<step>` per arrow: reactants the step's species and its entering species, products the next and its leaving species, `ReactionStepArrows` the arc graphic, the label and tail texts above the arrow; an equilibrium favoring reactants with reactants and products swapped (Head3D at its start) |

A dative bond is a plain single bond (§13), so RDKit reads the four-bonded P back as PH and
ChemDraw notes "An atom in this label has an invalid valence" on the P. `Order="dative"` clears
the note but ChemDraw draws a small arrow on the bond (gate 2026-10-30, `dative_test.cdxml`):
not used (user decision 2026-10-30).

Gate (2026-10-30, `cdxml_gate.py --phase 6`, both cycle examples): ChemDraw keeps every arc
(Head3D / Tail3D within 0.04, its recomputed boxes within 0.26), the arc equilibria, the headless
tails and the centered Pd labels, and draws them as ours (the user, by eye). It discards our
`<scheme>` and builds its own from the drawing: a step per arrow, leaving tails included,
entering (headless) tails ignored, labels above or below by position; PhBr, H2O and H+ captions
become formula fragments (as K2CO3, §13.1). It re-justified proline's NH with H above (both
ring bonds leave N downward); we now draw it so (nh_x\*, §2).

Re-save (2026-11-01, the gallery's Suzuki and enamine cycles): the PMe3 nicknames keep their
inner atoms and bonds, with the same invalid-valence note as PPh3 (dative as single, above). The NH
keeps H above (`LabelAlignment="Above"`, `LineStarts`, `<t p>` within 0.01). Arcs again within
0.05, the `<scheme>` rebuilt as before. New: ChemDraw also turns the bold Roman-numeral compound
numbers (I, II, III) into formula fragments, reading "I" as iodine with an invalid-valence note.
They are still drawn as before, so this is accepted, as with the other captions.

Held by `tests/test_cycle.py` (equal arcs within 0.05 pt, θ0 = 90°, no species within `clear` of
an arrow, the radius growing with count, size and labels, tail text not moving the radius).

### 15.4 Interacting cycles (ours, unmeasured; `cycles.py`, `cycle.mesh_gap`; release-1.1.md F2)

No reference: ChemDraw has no interacting-cycle object, and the arcs are §15.1's. Rules from the
user's reviews of the Sonogashira and photoredox renders (2026-12-14, five rounds).

| Rule | Key (x1.0) |
|---|---|
| Each cycle is laid out alone as §15.2 (its radius, angles and tails), then turned and moved; a mesh never changes a cycle's shape except by the arrow growth below | — |
| A mesh makes one step of each of two cycles one event. The first cycle turns so that its meshed arc's middle faces the `arrange` side (row: 3 o'clock; column: 6 o'clock); each later cycle turns so that its meshed arc's middle faces back at its partner, its center on the ray from the partner's center through the partner's arc's middle. The meshes form a tree, placed from the first cycle | — |
| The meshed arcs touch: the circles are `mesh_gap` apart on that ray (user decision 2026-12-14: each cycle's species reads as a reagent of the other) | `cycle.mesh_gap` 0.0 |
| Meshed cycles turn either way: opposite (gears) or the same (antiparallel arcs side by side); no mesh label (the steps' labels say SET or transmetalation) | — |
| Two meshed cycles crowd when their ink (species, numbers, '+' signs, tails) comes within `clear` of each other, or one's ink within `clear` of the other's arrows. Then every arrow of both grows (each step's `need`, so the radius and the free arcs too): the least growth that clears, doubling from 4 pt up to 128 pt and bisecting back to 4 pt. Still crowded: a `validate.py` problem | `cycle.clear` 9.0 |
| A species made in one cycle and used in another is drawn twice, as a leaving and an entering tail (two names, one SMILES; MacMillan's drawing). No connector arrows between cycles (user decision 2026-12-14; backlog C16) | — |
| A charge on a whole text label: richtext `^` (digits and a sign after it as a superscript run, `Ru(bpy)3^2+`) | — |

CDXML: one `<scheme>` per cycle (§15.3), each with its arcs, tails and texts; the species and
compound numbers once. The `^` superscript is a `<s face="64">` run, as §13.1's charges.

Gate (re-saves 2026-12-14 in `reference_renders/resaves/phase16/`, ChemDraw 26.1.0.6801): **passed**.
ChemDraw keeps every arc (Head3D / Tail3D within 0.06, the touching pair included) and every sub- and
superscript run (`2+` after the subscript 3 in Ru(bpy)₃²⁺, the `*` of *Ru(bpy)₃²⁺ plain). As phase 6, it
discards our `<scheme>`s and builds its own from the drawing (across both cycles), and makes captions
(H2O, Et3N) formula fragments. The Ru(bpy)₃ text labels get "can't interpret this label" and a rewritten
`<t p>` (0.78), the drawn text unmoved. ChemDraw shows two left-hand labels unlike our first drawing: the
text label PPh3 as Ph3P (it reads it as a fragment and reverses it) and the formula C6H13 as C6H13 (our
rule reversed it to H13C6; CO2Et → EtO2C agrees). User decision 2026-12-14: both examples follow
ChemDraw by a `reversed:` on the entry (`{text: "PPh3", reversed: "Ph3P"}`, `{smiles: "*CCCCCC",
reversed: "C6H13"}`). The alkyl probe (alkyl_left_x1.0, Open 39) then made C6H13 the rule (§3.5), and
the photoredox entry dropped its `reversed:`.

Held by `tests/test_cycles.py` (touching circles, the meshed arcs' middles on the line of centers,
both turning senses, `arrange`, ids) and `tests/broken/cycles_*.yaml` (the refusals).

### 15.5 Off-cycle branches (ours, unmeasured; `cycle._place_branch`; release-1.1.md F9)

No reference: the arrows, heads and conditions are §3's and §13.1's straight ones at any angle;
the positions are placement defaults, like the tails' (§15.2). User decisions 2026-12-15: a branch
is straight and radial, and a chain of steps (precatalyst → intermediate → active catalyst).

| Rule | Key (x1.0) |
|---|---|
| A branch has one end on the circle: entering (its last `to` is a circle species: arrows point in) or leaving (its first `from` is: arrows point out). Its other places lie on the ray from the circle's center through that species' position, or along `angle` (degrees counter-clockwise from 3 o'clock) | — |
| Each arrow starts `clear` beyond the ink hull before it along the ray (the circle position's hull: species, numbers, '+'), and the next place's ink hull (box centered on the ray) sits `clear` beyond its far end | `cycle.clear` 9.0 |
| Arrow length: `arrow_min_length`, or what its conditions need: the widest block's extent along the ray (\|uₓ\| w + \|u_y\| h) + `conditions_pad` each end + the heads' room (§3.6: one `head_inset`, two on an equilibrium) | `scheme.arrow_min_length` 40.0, `scheme.conditions_pad` |
| Conditions horizontal, stacked at `line_pitch`, centered beside the arrow's middle (tail → notch; an equilibrium's whole length), their ink box `tail_text_gap` from the shaft's ink (an equilibrium's or no-reaction arrow's outer edge, as §3.6 / §3.8). `above` goes on the side facing up (on a vertical ray, the right), `below` opposite; on a horizontal ray this is a scheme step's look | `cycle.tail_text_gap` 2.5 |
| A place with several species (a list) is a scheme row with '+' (as §15.2's rows), with its numbers on one baseline | `scheme.plus_gap` |
| Placed after the tails, which keep their places. A branch is crowded when its species, arrows or conditions come within `clear` of a circle position's ink hull or the circle's arrows, or within `label_clear` of a step label, the center text, a tail or an earlier branch (its own conditions within `label_clear` of its species, too). Then a lone `above` / `below` takes the other side; then the ray turns +15°, −15°, +30°, −30° off the radial (not with `angle`); then every arrow grows 8 and 16 pt. Still crowded: the radial, reported by `validate.py` | `cycle.label_clear` 4.0 |
| Interacting cycles (§15.4): a branch is part of its cycle's ink when meshed cycles are checked for crowding. On a meshed species the radial points at the partner cycle, so a branch there needs `angle` (refused without) | — |

CDXML: each branch arrow is a straight `<arrow>` with its legacy `<graphic GraphicType="Line">`
(§13.1's head attributes; at a slant, the `<arrow>` BoundingBox is the drawn arrow's ink box, as
ChemDraw's re-saves store it: gate phase 21, within 0.33 pt), its conditions a centered caption per
side, and a `<step>` in the cycle's `<scheme>` (reactants its `from`, products its `to`, the captions
above / below). Gate phase 21 (re-saves 2026-12-15): ChemDraw kept every branch arrow (Head3D /
Tail3D within 0.08 pt). When the file holds only branch steps beside a cycle (cycles_branch_x1.0) it
keeps them as written; on a larger cycle (m6_heck_precat_cycle_x1.0) it re-derives the steps from
the geometry and regroups them, as for phases 6 and 16 (§15.3), and reads formula-like captions
(PPh3, PhBr) and the number "I" as fragments.
Branch steps get no electron or closure check (no curved arrows; a cycle's arcs get none either).

Held by `tests/test_cycle_branches.py` (entry and exit, the radial and `angle`, arrow ends `clear`
from the hulls, lengths from the conditions, the conditions' sides, ids, the CDXML steps,
interacting cycles, a crowded branch reported) and `tests/broken/cycle_branch_*.yaml`,
`cycles_branch_mesh.yaml` (the refusals).

### 15.6 Propagation loop (ours, unmeasured; `loop.py`, presets' `loop:` keys; release-1.1.md F10)

No reference (user decision 2026-12-15): ChemDraw has no loop object. The arrow is §15.1's arc
arrow (the circle from its center, radius and sweep; the measured head on the chord, both
directions); size and offsets are hand-placed defaults on the 0.5 pt grid, picked for the first
gallery render and pending the user's review of m7_raft_main (the other presets: x k on the grid by
`derive.py`'s placement rule, `loop.sweep` copied).

| Rule | Key (x1.0) |
|---|---|
| A species' `loop` draws a circular arc arrow beside it, on `side` (top, bottom, left, right; default top; on a cycle's circle, the side whose normal is nearest the outward direction at the position's equal-box angle, before a mesh turns the cycle) | — |
| Its circle's center lies on the side's normal through the radical dot (a species with exactly one radical atom: the loop is that radical's), else through the ink-box center, its circle (plus half a shaft) `gap` from the species' ink hull | `loop.radius` 7.5, `loop.gap` 3.0 |
| The arc sweeps `sweep` degrees, its opening centered on the direction back to the species, clockwise on screen by default (`direction: counterclockwise`) | `loop.sweep` 300 |
| Text lines (richtext, caption size, stacked at `line_pitch`, centered) beyond the circle on the same side, their ink box `text_gap` from the circle's ink | `loop.text_gap` 2.0 |
| `smiles`: the monomer's structure (bond length as the species), centered on the same line beyond the text, its ink box `text_gap` from the text's (or the circle's) | `loop.text_gap` 2.0 |
| The loop is the last child of the species' group (`loop-<name>`): every layout measures the species with it (scheme rows and arrow gaps, cycle boxes, tails, branches, clash checks); the label checks skip it. Centering on a row's axis (`row.anchor_y`) leaves it out: the structure lines up with its neighbours and the loop rises above the row (user decision 2026-12-15) | — |
| Refused on a resonance contributor and on a mechanism step's species (curved arrows) | — |

CDXML: the arc is §15.3's arc arrow (`<arrow>` with `AngularSize` ±300, `Head3D` / `Tail3D` /
`Center3D` on the drawn circle; the legacy `<graphic>`'s AngularSize is 360, past ChemDraw's
270° arc tool), the text a centered caption per line. Gate phase 21 (re-saves 2026-12-15): ChemDraw
keeps the `<arrow>` AngularSize ±300 and draws the 300° loop (the legacy `<graphic>` drops to 270,
which it ignores beside the `<arrow>`), so `loop.sweep` stays 300. A `smiles` monomer is its own
`<fragment>`. The loop is in no `<step>`; ChemDraw's re-save adds one per loop (the monomer the
reactant, the species beside it the product: m7_raft_main_x1.0, two extra steps), harmless.

Held by `tests/test_loop.py` (over the radical, the gap to the hull, the opening facing the species,
both directions, the text gap, the ink joined to the species, translation, the CDXML arc and
captions in a scheme, a cycle and a single species) and `tests/broken/loop_*.yaml`.

## 16. New style presets (`scripts/new_preset.py`)

A style beyond the ACS presets comes from one ChemDraw file, the **style probe** (`presets/probe/style_probe.yaml`), not a
new set of references. The three ACS presets show which values follow from others: predicting x0.8 and x0.6 from
x1.0 alone puts 86-90 of 109 within 0.005 pt.

**Workflow.** `new_preset.py probe` writes `build/style_probe/style_probe.cdxml`, drawn at acs1996 by our CDXML writer, so the
specimens are always the same. Under the drawing it adds the transition-state sweep (`presets/probe/dash_sweep.yaml`'s seeds, each
swept bond copied at `new_preset.SWEEP`'s multiples of the bond length: C···C at 0.5–2.5 in 0.1 steps, into OH, Br and NH at
1.0 / 1.5 / 2.0, a centered partial double at 1.0 / 1.5 / 2.0, a hydrogen bond at 1.0–2.5; a partial double beside a substituent
and in a ring, and salicylaldehyde's ring hydrogen bond, once each; §19 Open). Open it in ChemDraw, apply the target style's settings to the whole drawing, and save it as CDXML and as
SVG with the same name. Before saving, delete every charge sign, lone pair and radical dot and add a few fresh ones with ChemDraw's tools: applying a
style rewrites their boxes, and their sizes are measured (below). Tidy nothing else: the captions' lost bold and italics are not measured. `new_preset.py build --name X --probe <saved>.cdxml` writes `presets/X.yaml`, `presets/cdxml/X.xml` and an empty
`presets/cdxml/X.nicknames.xml`. It prints each value, its source and its departure from what acs1996 predicts. Choices that aren't
measurements are options: `--wrap-width`, `--default-head` (default standard, ChemDraw's own), `--number-weight`.

**Sources** (`scripts/chemdraw_refs/probe.py`; the derivation rules in `src/chem_svg_cdxml/derive.py`). The generated YAML states each value's source in its comment, and lists
the derived ones under `derived:`.

| Source | Values |
|---|---|
| Settings (CDXML root) | bond length, line width, bold width, margin, hash spacing, bond spacing, chain angle, label and caption size, font; ring inset (spacing x tan 30) |
| Probe (a specimen, the ACS methods) | hash thickness, wedge end, charge bars (ChemDraw's as drawn, not k-scaled as in the ACS family: user decision 2026-11-06), curved-arrow heads, dot radius and spacing, reaction heads (standard and large), shaft, outline, equilibrium offsets, bracket stroke and LipSize, NH and tail pitches, symbol boxes |
| Derived from acs1996, unmeasured | placement defaults (x k on the 0.5 pt grid), chair vertices (x k), `ratios.*`, bracket lip (x k; drawn at 0.0726 x the bar's height, lessons.md), `lewis.bond_length` (its rule), lone-pair and electron box reach (dot radius + 0.137 / + 0.067), circled signs (box 0.75 x LabelSize, ring 0.4 x LineWidth + 4/9 x box: a sign drawn fresh, with the probe's own ring as a check), sub-line text pitch (x LabelSize / 10), every `polymer.*` key (§17: placement x k on the 0.5 pt grid, the wave x k, the subscript x LabelSize / 10, lip ratio, stretch and slash angle copied; the probe has no polymer specimen), every `retro.*` and `no_reaction.*` size and `cdxml.mark_box_pad` / `retro_box_tip` (§3.8: x LineWidth / 0.6; `cdxml.retro_heads` copied; the probes confirm the sizes and box pads and that a style keeps HeadSize), every `ts.*` key (§19 rules from the probes' sweep: dash length 1.3 x HashSpacing, hydrogen-bond dash 0.5 x HashSpacing, its width 1.2 x LineWidth on the 0.05 pt grid; partial_length copied), every `haptic.*`, `coordination.*` and `bicyclic.*` key (§21–§23: copied, dimensionless), `cycle.mesh_gap` and `polymer.round_reach` (placement x k), `polymer.round_radius_per_chord` (copied) |

**An older preset** (built before a release added sections or keys, as 1.0 added `retro`, `no_reaction`, `ts`): `load_preset`
fills each value acs1996 has and the file lacks by the same derivation rules (`derive.fill_missing`; a value with no rule is
scaled by the bond length ratio), adds those keys to `derived`, and warns on stderr and in `validate.py` (`warning: preset …
is older than this version`). Tested on presentation_x1.0 and acs1996_x0.6 without their 1.0 sections: the filled values
are the shipped ones (within 0.02 pt; `tests/test_preset_fallback.py`).

**Probe versions** (F7, 2026-12-15). The probe's specimens are versioned in `derive.PROBE_VERSIONS` (in the package, not
`presets/probe/`, which the chat and plugin builds leave out): each version's date, what it added and the preset keys its new
specimens measure, as fnmatch patterns. A key listed there is either new or one an earlier probe left to a rule (a change of
rule, not a new key). `build` writes `probe_version` into the preset (`presentation_x1.0`: 2, re-saved 2026-12-03; the ACS
presets, measured from references, have none). When a preset loads, the `derived` keys that a later version's specimens
measure are named in the same warning (`derive.probe_stale`, `preset.stale_warning`; values the file lacked are reported as
above, not again). A generated preset without `probe_version` (1.0.x) counts as version 2, the probe 1.0.0 shipped; a version
newer than the package knows asks for an update. A new specimen that measures a key must be required by `measure_specimens`,
so that `build` refuses a probe saved before it (the error names the current version). Held by `tests/test_probe_version.py`.

| Version | Date | Added | Keys measured |
|---|---|---|---|
| 1 | 2026-11-06 | bonds, labels and charge signs, NH and tails, reaction, equilibrium and ↔ arrows, brackets, curved arrows, lone pairs, a radical (unreleased) | the Probe row below |
| 2 | 2026-12-02 | ⇒ and no-reaction arrows, transition states, the dashed-bond sweep (1.0.0) | none: they fit and check rules (`retro.*`, `no_reaction.*`, `ts.*`) |

1.1's features (§21–§24, §15.4, §17.2) added no specimen: their keys are dimensionless, scale with the bond length or are
placement defaults (the Derived row above).

**A sign's size is its box, and the box has two values.** ChemDraw's tool draws a sign or radical at box dx 0.75 x LabelSize and a lone pair at half that, and
applying a style rewrites the sign and radical boxes to 0.075 x LabelSize². They agree at 10 pt only: at 8 pt 6.0 against 4.8, at 18 pt 13.5 against 24.3, and
the lone pairs grow far enough off their atoms for ChemDraw to add H's. The bars, rings and dots follow the box, so measured specimens must be drawn
fresh. The report warns when the plain signs' box isn't the fresh one. The ACS presets hold the restyled box for plain signs (`cdxml.charge_box_dx`).

k is the bond length ratio to 14.4. `build` stops if a specimen is missing, if bonds, line width or labels didn't follow
the file's settings, or if the label font isn't Helvetica (Open 34); nothing silently falls back.

**What a generated preset guarantees.** Settings and probe values are measured. Placement defaults and drawing rules are
carried over from ACS and not re-verified: the clip model, hash count, charge corners, H placement, double-bond placement.
Abbreviations use generated fragments, not ChemDraw's own (`cdxml_writer.generated_nickname`). A generated preset is a close
starting point: features the probe doesn't cover aren't held to the 0.1 pt the ACS presets meet.

**Rules the report checks.** Fits to the three ACS scales and the presentation probe (LineWidth 2.16), tested on each new style and used to set nothing: `dot_spacing` = 4.5 x
`dot_radius`, `electron_box_dx` = 2 x `dot_spacing`, `charge_box_dx` = 0.75 x LabelSize or 0.075 x LabelSize², `wedge_wide_end` = 1.5 x BoldWidth, bar length =
LineWidth + 4/9 x box dx, the probe's ring = 0.4 x LineWidth + 4/9 x its box dx, head length = HeadSize x LineWidth / 100.

**After the build: checking a new style** (learned on presentation_x1.0, 2026-11-06 to 11-07).

- **Name** a style by its family and scale, `<family>_x<scale>` (`presentation_x1.0`), so later variants sit beside it.
- **Keep** the saved probe as `reference_renders/probes/style_probe_<name>.cdxml` (and `.svg`), with any extra references beside it
  (`curved_arrows_presentation_x1.0`). The build's comments name the probe file.
- **Read the report.** Rules that fail, or the restyled-signs warning, mean a specimen wasn't measured as the rules expect: fix the
  probe first (redraw signs and dots fresh) rather than the rules. A probe that fails detection ("no plain charge sign found") usually
  means a detection window fitted to LineWidth 0.6; windows now scale with the file's line width and label size (`chemdraw_refs.measurements`).
- **Compare** ours with ChemDraw on the probe's own layout (bond ends at labels, signs, dots, arrows; presentation: 28 of 42 bond ends within
  0.1 pt), then render one spec of each kind (molecule, scheme, mechanism, resonance, chair, Lewis, cycle) at the new preset into
  `build/scratch/<name>/` and open the CDXMLs in ChemDraw. Large-scale problems show up in mechanisms first.
- **Rules that only bite above ACS size** use `room = max(1, bond_length / 14.4)` (`Drawer._charge_room`, charges.py), so the ACS presets and the
  gallery stay unchanged: charge signs crowded by a double bond move to a clear corner that is still nearest their own atom (ChemDraw binds
  a sign to the nearest atom on open), and a curved arrow whose stroke spills out of its own head by more than its stroke width is
  penalised (`mechanism.head_spill`).
- **Curved-arrow heads** are the Bézier tool's (8 / 2.5 / 6.75 x LineWidth): our arrows export as `<curve>`, whose head ChemDraw draws at that
  size whatever the file says. The arc tool's head is narrower (lessons.md 2026-11-07). At LineWidth well above 0.6, short arrows can be all head (Open 36).
- **Open items** a new style settles or raises go on the Open list, and a dated lessons.md entry records what the comparison taught.

**Held by** `tests/test_preset_derivation.py` against x0.8 and x0.6: the derivation rules alone (0.1 pt, placement 0.5 pt; miss:
`cdxml.resonance_box_pad`, 0.18 against 0.67, not drawn); the measuring methods on the references, each role from its own file (0.1 pt; miss:
`charge.bar_length`, where ChemDraw's 2.733 / 1.798 stand against the k-scaled 3.148 / 2.361 of the user decision of 2026-10-24); and real
probes in `reference_renders/probes/` (x0.8 from one ChemDraw round, 2026-11-06, same misses; x0.6 when saved). A generated preset renders and exports every spec kind.

## 17. Polymers (source: polymer_x1.0, ChemDraw 26.1.0.6801; `measure_refs.py --polymer`)

polymer_x1.0 holds polystyrene with dangling ends and with end groups (NC–C(CH₃)₂ … Br),
poly(p-phenylene), PMMA, a random copolymer (one bracket pair, a slash across the bond between the units,
"70:30" below), a block copolymer (a bracket pair per block, one bond crossing both), the subscripts n, x,
10 and n−1, a wavy chain end (~~CH₂–CH(Ph)•) and the scheme n styrene → polystyrene. The user placed the
brackets by eye, so their positions give round placement defaults; the lip rule, the wave and the CDXML
objects are ChemDraw's own and exact. One reference at ×1.0: ×0.8 and ×0.6 take acs1996's values x k
(§16 showed the ACS scales follow k), listed under `derived:` in those presets.

| Key (`polymer.`) | ×1.0 | ×0.8 / ×0.6 | Measured (polymer_x1.0) |
|---|---|---|---|
| lip_per_height | 0.0726 | same | lip / bar 0.0726–0.0731 (n=20); ChemDraw's rule for LipSize 60, as resonance_x* |
| crossing_stretch | 2.0 | same | stretched crossing bonds and the random copolymer's slashed bond 2.000 x bond (n=8), at 15.0° (half the zigzag's 30°; ours keeps the zigzag's rise, 14.5°: 0.25 pt less rise) |
| min_gap_x | 2.5 | 2.0 / 1.5 | brackets at an unstretched bond's midpoint kept gaps down to 2.97 (PMMA's C=O, random's left) |
| gap_x | 6.0 | 5.0 / 3.5 | beside a stretched bond: 5.79 / 5.31 / 4.06 (PS, random, PMMA); = bracket.gap_x |
| gap_above, gap_below | 2.0 | 1.5 / 1.0 | by eye: −1.25…6.96 above, −1.04…8.51 below (PS's brackets stop 1.0 above its ring); = bracket.gap_* |
| block_gap | 17.0 | 13.5 / 10.0 | ']' to '[' on the block junction 16.70 |
| label_size | 7.5 | 6.0 / 4.5 | the subscript's `<s size>` 7.5 = 0.75 x LabelSize |
| label_dx, label_drop | 2.0, 2.0 | 1.5 / 1.0 | subscript origin 2.02 (n=6) / 2.52 (n=5) right of ']', baseline 2.00–2.01 below its bottom |
| ratio_drop | 11.5 | 9.0 / 7.0 | "70:30" baseline 11.55 below the brackets, centered on them (−0.87, by eye) |
| slash_length, slash_angle | 14.0, 75° | 11.0 / 8.5, 75° | 14.17 long, 74.8° clockwise from its bond (59.8° from horizontal), on the bond's midpoint (0.501) |
| coefficient_gap | 9.5 | 7.5 / 5.5 | n's ink to styrene's 9.65; n's ink centered on the arrow axis (0.01); caption size. ChemDraw's reference sets it roman; letters are italic here, digits regular, like the subscript (user choice 2026-11-25) |
| wave_length, wave_half_period, wave_amplitude | 17.0, 0.972, 0.5 | x k | ChemDraw's squiggle: 17.01 long across the bond end, half-ellipses 0.9723 apart, 0.50 high, 17.5 of them; stroke LineWidth |

**Layout** (`polymer_layout.py`; brackets and stretched bonds: `polymer_marks.py`). The units join head (first `*`) to tail (second `*`). An acyclic backbone is
pinned to a horizontal 120° zigzag whose lower vertices carry the pendants. A backbone atom's one pendant
points straight down; of two, the larger points down and the smaller straight up, between the backbone
bonds at 60° to each (PMMA's CO₂Me down, CH₃ up, as drawn in the reference). Off the backbone every branch
zigzags at 120° on the 30° grid: the larger branch continues the zigzag, a carbonyl's chain heads toward
the tail (the reference's esters: C=O down-left, O down-right, CH₃ straight down), a fourth bond sits
between the parent bond and the main one at 60° to each, sp atoms run straight, and rings keep RDKit's
shape, turned so the bond to them bisects their outside angle. A start or end group continues the
backbone along its longest chain (no H, rings or labels; ties to the larger branch, then away from a carbonyl
carbon), whose atoms join the zigzag with the pendant rule above, up to an sp atom; the rest continues the
zigzag (AIBN's nitrile; its methyls up and down as an upright pair). Copolymer units may meet before
their junction bond is stretched; any other clash falls back to RDKit's layout round the pinned zigzag.
A backbone through a ring (poly(p-phenylene)) is laid out freely and turned to
its principal axis. Then, in pt with the labels known:
- a bracket crosses its crossing bond at the midpoint (0.44–0.52 in the reference, unstretched 14.4) if
  that clears the enclosed ink by `min_gap_x`; otherwise the bond becomes `crossing_stretch` x long with its
  rise kept (PS's right bond, 28.8 at 14.5°; the reference's, with or without end groups, 28.8 at 15.0°) and the bracket goes as far beyond the ink as the
  pair's other bracket sits from it at its bond's midpoint, if that is within [`min_gap_x`, `gap_x`], else
  `gap_x` (PMMA 2.7 / 2.7 pt rather than 2.7 / 6.0: chosen 2026-11-25, the reference's 2.97 / 4.06 were by eye);
  an end group's other bonds keep `min_gap_x` from the bracket too;
- a block copolymer's `bracket: false` unit (atoms joining two blocks, as a RAFT adduct's S–C(Z)–S) has no
  brackets; the brackets on either side of it take the end-group rule above, its ink kept `min_gap_x` away;
- a random copolymer's bonds between units are `crossing_stretch` x long, slashed at the middle; one
  bracket pair holds all units and `ratio` is centered `ratio_drop` below; where a unit's label meets the
  next unit's ink across a slashed bond, upright pendant branches (no wedges inside) are mirrored left to right
  about their bond to the backbone, choosing the units that leave the most room (issues 2026-12-07; no reference);
- block brackets on one junction bond are `block_gap` apart (wider if the left subscript needs it);
- every bracket of a polymer spans the enclosed ink (and crossing points) plus `gap_above` / `gap_below`;
- the subscript's letters are italic, digits and signs regular (n−1: italic n, regular −1), at
  `label_dx` / `label_drop` from the ']' bottom corner.

A bare chain end (no start or end group) is a bond to nowhere; `chain_ends: [k]` draws a `[*:k]`'s end as the
wave, across the bond and centered on its end. A species with one wavy end is drawn as the reference's
~~CH₂–CH(Ph)•: the end on the left, the longest acyclic chain from it on the zigzag with pendants below, and
a ring or label at the far end hanging straight down. If it would meet the pendant before it
(~~CH₂CH(Ph)CH₂CH(Ph)•), the bond leaving that pendant's atom (CH(Ph)–CH₂) is 2 x long with its rise kept, as a stretched crossing bond
(`polymer_layout.CHAIN_STRETCH` = `crossing_stretch`); failing that, the zigzag continues. It aligns to nothing; an explicit `orientation` keeps the
ordinary layout. `bond_lengths: {"m-n": f}` stretches any acyclic bond to f x the
bond length, the smaller side moving; a polymer's bond between segments is instead made f x long keeping its
rise, before the brackets, and f replaces `crossing_stretch` for it. A step's `coefficients: {species: n}` sets n before that reactant.
The electron bookkeeping treats `*` as R: neutral, with no electrons of its own.

**Not measured, chosen:** the zigzag pinning, the upright pendant rule and the branch zigzag (the reference's
look and 120° angles, not measured); the backbone through start and end groups and the bracketless-unit rule; bracket spans shared by all pairs of a polymer (the reference's two blocks differ by 0.6 pt).

### 17.1 CDXML (gate phase 7: `cdxml_gate.py --phase 7`)

As polymer_x1.0: per pair, the ']' `<graphic GraphicType="Bracket" BracketType="Square" LipSize="60"
BracketUsage="MultipleGroup">` holding two `<objecttag>`s (ids 1 and 2 in every bracket): "bracketusage"
(the repeat count as text at p 0 0, "1" for a symbol) and "parameterizedBracketLabel" (Visible no,
PositioningType offset, PositioningOffset from the bar's top, its `<t>` with Helvetica Oblique face 2 for
letters), written top first; then the '[' (bottom first). After the `<scheme>`s, a `<bracketedgroup
BracketUsage="MultipleGroup" RepeatCount>` per pair with the enclosed atoms' node ids and a
`<bracketattachment GraphicID>` per bracket holding `<crossingbond BondID InnerAtomID>`; a block junction
bond is a crossing bond of both groups. ChemDraw writes RepeatCount 1 for n and 10 for 10. A bare chain end
is a plain carbon node (as ChemDraw's); a wavy one `NodeType="ExternalConnectionPoint"
ExternalConnectionType="Wavy" ExternalConnectionNum`. The slash is a `<curve>` inside the fragment with
CurvePoints p0 p0 p0 p1 p1 p1 and ArrowheadType Solid. We also write `CurveType="0" ArrowheadHead="None"
ArrowheadTail="None"` (DTD values): polymer_x1.0's slash has no head attributes, and ChemDraw then applies its
current curve default. On 2026-12-03, with an arrowhead as the user's default, ChemDraw opened polymer_x1.0
itself with an arrow on the slash. With the explicit attributes our slash opens plain, but saving still writes
the default (`CurveType="8" ArrowheadHead="Full"`). Re-save gate files with no arrowhead as the curve default. The ratio and the coefficient are free captions; the
step cites only the fragment. The fragment's BoundingBox leaves the brackets out (polymer_x1.0's).

Gate (`cdxml_gate.py --phase 7 --diff`): passed (the user's ChemDraw 26.1 re-saves of 2026-11-25 in
`reference_renders/resaves/phase7/`). All four files pair every node (95, 34, 18, 4). ChemDraw keeps every
bracket graphic, objecttag, `<bracketedgroup>`, crossing bond, wavy ECP and the slash curve as written,
and changes in them only number formatting ("2.00 57.00" -> "2 57") and the hidden label's box (italic
right edge +0.05). The rest is what earlier phases already showed: AS / BS / AtomID and
BondCircularOrdering added, `Warning` on the free captions (n, 70:30), the arrow box 0.24 taller. New:
a fragment with a wavy end gets a box up to 0.48 larger at the squiggle's end (ChemDraw's own squiggle
bounds; ours is the drawn ink). It is not displayed and ChemDraw recomputes it, so we leave it as is.


### 17.2 Several polymeric segments (source: polymer_2_x1.0, ChemDraw 26.1.0.6801; `measure_refs.py --polymer-2`)

polymer_2_x1.0 (drawn 2026-12-11) holds a polyurethane with a nested –(O–CH₂CH₂)m– segment, a block copolymer
whose y block carries a polystyrene graft, and two styrene / divinylbenzene random copolymers crosslinked through
the DVB ring. The user drew the inner repeats with ChemDraw's Round bracket and placed every bracket by eye: the
arc rule and the CDXML objects are ChemDraw's own and exact, the positions give round defaults.

| Key (`polymer.`) | ×1.0 | ×0.8 / ×0.6 | Measured (polymer_2_x1.0) |
|---|---|---|---|
| round_radius_per_chord | 1.0 | same | each Round bracket is one SVG arc of radius = its chord, 1.000 (n=6): a 60° arc, sagitta 0.134 x chord (3.12 on the nested 23.25, 7.29 on the graft's 54.41) bulging away from the content; stroke LineWidth. ChemDraw's SVG tilts the arc's ends by up to 0.95 pt about the bar's midpoint (an export artifact: the BoundingBox bar is exact); ours follows the bar |
| round_reach | 6.0 | 5.0 / 3.5 | the nested parentheses reach 5.66–6.26 (n=4) past the enclosed ink at each end (the graft's 0.56 / 2.78, by eye, tighter) |

The other bracket values are §17's. By eye: the nested parentheses' bars 7.8–8.5 from the repeat's ink (ours
`gap_x`, 6.0, the stretched-bond rule), their crossing bonds 2.000 x long at 15° (`crossing_stretch`, as §17's); the
outer brackets 9.25–12.1 beyond the inner ones along the bars; the graft's near bar 2.44 from its ink, the far
6.52; the crosslinked chains' brackets 3.1–7.6 from their ink and 48.5 apart (the DVB ring between them); the y
block's right crossing bond 4.37 x long (drawn by hand past the graft). Subscripts as §17 (0.89–1.39 right of a
']', 1.7–2.3 below: by eye; ours label_dx / label_drop); the graft's m 2.36 in from its lower bar's right end, 6.89
below it.

**Layout** (`polymer_layout.py`, `polymer_marks.py`, spec `repeats` / `crosslink`, references/schema/polymer.md):
- A **nested repeat** (on its unit's backbone) keeps the zigzag; its two crossing bonds are stretched to
  `crossing_stretch` with their rise kept, its bars `gap_x` beyond its ink, reaching `round_reach` (round) or
  `gap_above` / `gap_below` (square) past the ink and the crossing points; the atom outside each crossing bond keeps
  `min_gap_x` from the bracket's ink (arc bulge or lips), the far side moving out if needed. The unit's brackets
  enclose the inner brackets and their subscript (they count as the unit's ink).
- A **graft** (a repeat off the backbone) hangs from its stem, a backbone atom, as a zigzag across the backbone: its
  first bond 30° off straight down toward the tail, as the reference's (14.5° once stretched), its atoms' side groups
  by the backbone's pendant rule turned with it (the graft's phenyl to the right). Its crossing bonds are stretched
  along the graft (the across component kept); its bars are horizontal, the near one `min_gap_x` (ink to ink) below
  the rest of its unit at least (the backbone's low vertices, a linker), the far one `gap_x` beyond the graft's ink.
  Its subscript sits `label_dx` in from the far bar's right end, `label_drop` + 0.65 x `label_size` below it (the
  reference's 2.36 / 6.89 at 7.5 pt). Pairs share one bracket span as in §17, except that a pair holding a graft
  reaches down to the graft's free end and stops 0.5 above it (the reference's x and y blocks share their top; y's
  bracket ends at 213.50, its free end at 213.57). The graft's free end is in its unit's group, not the graft's
  (the reference's y group holds atom 53; ChemDraw adds it on a re-save where it is left out: gate phase 20, round 1).
- **Crosslinked chains**: each laid out and finished on its own (the link counted as a pendant when choosing which
  way the zigzag faces); the first chain's link points down, the second's up; the second chain is placed with its
  link atom one bond straight below the first's, then lowered while its brackets come within `gap_x` of the first's
  brackets or link branch (or its link branch within `gap_x` of the first's brackets). The link bond counts as its
  chain's ink for the brackets beside it, widened so a bracket keeps `gap_x` from it (its lip clear); the branch
  leading to the link (the reference's DVB ring) is enclosed but stays out of its chain's bracket height.
  With one bracket pair each, the chains' brackets line up, as the reference's (x 238 / 238 and 327 / 327.75): on
  each side the inner bracket slides out along its crossing bond to the outer one's x (the reference's brackets
  cross their 2.0 x bonds 0.57–0.73 along them); where that would bring it within `gap_x` of the ink beyond the
  bond (a bare end's point, an end group), the atoms beyond move out, the bond lengthened with its rise kept.
  Block chains (not in the reference; user 2026-12-18) line up the same way column by column when both have as
  many pairs and the link joins the same column, k to k. Columns go outward from the link's, which stays put (the
  link bond straight down): a bracket facing outward slides out along its crossing bond (at a block junction the
  rest of the chain beyond moves with it, the junction bond lengthened); a bracket facing the link's column moves
  out with its block and everything beyond. Otherwise (different pair counts, block k linked to block j) each
  chain keeps its own brackets.
- **Link atom at the end of an acyclic branch** (user 2026-12-18, MBAm's second amide): made a vertex like the
  rest. The branch's end (the link atom, its groups and the atom before it, P) is turned about the link atom so
  its bonds sit at 120° round the straight link, mirrored across the link if need be so it mirrors the branch's
  start (P on the same side of the link atom as the atom before G is of its own predecessor), and moved to put P
  √3 bonds straight along the link from that atom; the atom between (G) sits beside them at 120°, away from the
  link atom, the bonds either side of it bent to fit. Not when the link atom is in a ring (DVB) or on the
  backbone, the branch has fewer than four atoms before it, or G or P is in a ring.
- **Link branch centered** (user 2026-12-18): when the first chain's bond to its link branch and the link bond
  are both straight down, the branch moves down until the two are as long (the DVB ring, MBAm between block
  chains: about 2 bonds each, where the link alone was 3–4). Not when a lip can't then be kept clear (below):
  the branch stays put. polymer_2_x1.0's random chains have the two bonds about equal already.
- **Lips clear of the link branch**: where the branch's ink (a label, a bond's line) comes within `gap_below`
  plus a stroke of a lip, the pair's end on the link's side (the first chain's bottom, the second's top) stops
  that far short of it, the branch beyond (as the DVB ring is below the reference's bracket); never past the
  pair's own ink.
- **Slashes** (both chains random): `slash_angle` clockwise from a rising bond as §17's; on a falling bond its
  mirror image, as the reference's lower chain (60.5° and −60.5° from horizontal, 75.6° / 104.5° clockwise from
  their bonds), so a slash is never upright.

**Not measured, chosen:** the column rule for crosslinked block chains, the link vertex (120° at G, the end
mirroring the start), the centered link branch, the lips' clearance from the link branch, the 0.5 pt between a graft pair's bracket and its free end, the `gap_x` limit on a bracket sliding along its crossing bond, the graft's direction (down from its stem, toward the tail), the near bracket's
clearance, the 0.65 x label_size graft subscript drop, the chains' `gap_x` separation, the link drawn straight
down, round brackets as the inner default.

### 17.3 CDXML (gate phase 20: `cdxml_gate.py --phase 20`)

As polymer_2_x1.0: an inner repeat's brackets are `<graphic GraphicType="Bracket" BracketType="Round"
LipSize="60">` (square with `shape: square`), the far one first with BracketUsage MultipleGroup and the two
objecttags (PositioningOffset: the label's origin from the BoundingBox's first point), then the near one. Every
bracket's BoundingBox is its bar, first point to second with the content on the left (y down): '[' and '('
bottom to top, ']' and ')' top to bottom, a graft's near bar left to right and its far bar right to left. A nested
repeat's `<bracketedgroup>` sits inside its unit's, after the unit's `<bracketattachment>`s: the 2003 DTD's order
(`bracketattachment+, bracketedgroup*`); ChemDraw's own file writes it before them (`REFERENCE_DTD_GAPS`, user
decision 2026-12-15 to follow the DTD). A graft's group stands on its own, as the reference's (its atoms are also in
the unit's group). Crosslinked chains with one subscript share a group: both chains' atoms and four attachments
(each chain's '[' then ']'); chains with different subscripts get a group each. Block chains lined up in columns
share one group in the link's column, if its subscripts match (its atoms are joined through the link); every other
column has a group per chain, as ChemDraw re-groups a four-bracket group there (gate phase 20, round 3, 2026-12-18:
it kept the DVB and MBAm columns' groups and split the others). Chains not lined up get a group per pair. A crosslinked chain's ratio is a
free caption below its brackets.

Gate (`cdxml_gate.py --phase 20 --diff`): passed 2026-12-15 (ChemDraw 26.1.0.6801 re-saves of m7_polymers_2_x1.0
and polymer_2_step_x1.0 in `reference_renders/resaves/phase20/`; round 1 in `phase20_1/`). ChemDraw keeps every
node in place, the Round and Square brackets, their objecttags (numbers re-formatted, as phase 7), the graft's group
and the crosslinked chains' four-bracket group; it writes the nested group before its parent's attachments (the
expected order difference). Round 1 left the graft's free end out of its unit's group and ChemDraw added it, as the
reference has it: fixed (§17.2). By hand: the round brackets, nesting and subscripts as our SVG.

## 18. Highlighting (source: highlight_x1.0, ChemDraw 26.1.0.6801, coloured with ChemDraw's Color menu)

Colour changes no geometry: highlight_x1.0's atom positions, bond lines, label boxes and curve are those of
the same drawing in black, so there are no style numbers and no preset keys (no probe specimen). The
colours themselves are a user decision (2026-12-02), not measured: Okabe–Ito's eight (`colors.py`: black
#000000, orange #E69F00, sky_blue #56B4E9, bluish_green #009E73, yellow #F0E442, blue #0072B2, vermillion
#D55E00, reddish_purple #CC79A7), any CSS colour name (`red`; user decision 2026-12-02, Pillow's table; a
palette name wins where both have it) or any `#RRGGBB`; vermillion when a highlight names none. Coloured ink
only, no halos.

What highlight_x1.0 shows (ChemDraw's default red and blue on 4-(2-hydroxypropanoyl)cyclohexane
carboxylate):

- `<colortable>`: `<color r g b>` as 0–1 floats. A `color` attribute counts the table's entries from 2
  (white 2, black 3, red 4, yellow 5, green 6, cyan 7, blue 8, magenta 9); `color="0"` (the root's and
  every plain `<s>`'s) is the foreground, black. The SVG export paints the cited entry (#ff0000, #0000ff).
- A coloured bond: `color` after `Z` on its `<b>`. The SVG fills every polygon of that bond in it (both
  lines of the C=O, the wedge). Where a red ring bond meets a black one, each bond's polygon ends on the
  join's bisector: the miter is split between the two colours.
- A coloured labelled atom: `color` on the `<t>` (after `BoundingBox`) and on the element's `<s>`; the
  `<n>` carries it when the atom (not only its text) was coloured (the O⁻, and an unlabelled ring C, which
  shows nothing). ChemDraw leaves the H of OH `color="0"`, and the O⁻'s Minus symbol and its three
  LonePair symbols uncoloured (black).
- A coloured curved arrow: `color` after `Z` on the `<curve>`; the SVG strokes the curve and fills the
  head in it.

Implemented as (user decision 2026-12-02): a coloured atom is coloured **whole**, a deliberate departure
from ChemDraw's default: its label with its H's and H count, a salt in its label, its charge sign (bars,
circle, digits) and its lone-pair and radical dots; in a Lewis structure its own dots, and a coloured
bond's shared pair. A bond is coloured with all its lines (double, triple, wedge, hash, a chair's cut
ends). Where two lines of different colours meet at an unlabelled atom, each stops at the atom and its
half of the miter (between its outer corner, the miter tip and the atom) is a polygon in its colour, as
ChemDraw splits it; a line joins (miter) only lines of its own colour. In the SVG, `fill` / `stroke` take
the colour (black stays `#000`, so an uncoloured drawing is unchanged); a coloured arrowhead is its own
`<marker>` (id suffixed with the hex). In the CDXML (`_Writer.color_id`): each colour not already in the
header's table is appended (r g b with 6 significant digits; one already there, such as #FF0000, is
reused) and cited by its index; `color` on the `<n>` (after Z), its `<t>` (after BoundingBox), every
`<s>` of its label, its charge `<graphic>` or digit `<t>`'s `<s>`, its LonePair / Electron / Oval
graphics (after Z); on a `<b>` and a `<curve>` after Z. Black writes no attribute. Not coloured: reaction
arrows, conditions, numbers, pluses, brackets and polymer marks.

Gate (`cdxml_gate.py --phase 9`, re-saves 2026-12-02 in `reference_renders/resaves/phase9/`): every node,
bond, step and coloured object survives; each `color` attribute is kept, and ChemDraw adds one to the
"+3" digit `<t>` (its `<s>` had it). ChemDraw rewrites the appended table entries through its own colour
precision, 1–2 units low in some channels: blue (0, 114, 178) → (0, 114, 176), vermillion (213, 94, 0) →
(212, 92, 0), bluish green (0, 158, 115) → (0, 157, 114), reddish purple (204, 121, 167) → (204, 120, 166),
orange (230, 159, 0) → (230, 157, 0). Not visible; ours keep the exact values. Known, not highlight's:
the Fe with a "+3" `charge_labels` text loses its `Charge` (§13.4), and a Lewis shared pair stays a free
symbol ("not associated with an atom", §13.4).

## 19. Transition states (source: ts_x1.0, ChemDraw 26.1.0.6801; `measure_refs.py --ts`)

ts_x1.0 holds an SN2 transition state (HO···C···Br, dashed, the carbon's other bonds up, wedged and
hashed) and an E2 one (H–O···H···C=C···Br: ChemDraw's hydrogen bond from O to H, dashed H···C and C···Br, a
partial double bond), each with δ− typed as free text near O and Br, square brackets (LipSize 60, a
`<bracketedgroup>`) and ‡ typed at the right bracket's top right. The dashes, the partial double's lines and
the hydrogen bond are ChemDraw's own drawing of its bond kinds: exact. The atom positions (partial bonds
1.5 x the bond length), the δ and ‡ positions and the brackets were placed by the user: placement.
One reference at x1.0: x0.8 and x0.6 take acs1996's values x k (§16), listed under `derived:`.

| Measured (ts_x1.0) | Value | Class | Preset key |
|---|---|---|---|
| Dashed bond (Display Dash) | an odd number of equal segments, dash = gap, dash first and last, from the clipped end at a label (§2.1) to the atom center at an unlabeled atom; counts 5, 5, 5, 5 on spans 15.50, 15.52, 16.57, 17.30 (segments 3.10, 3.10, 3.31, 3.46) | exact | — |
| Partial double's second line (Order 1.5, Display2 Dash) | placed as any double's second line (§1.1: v = −2.578, 0.18 x its 14.29 bond, i.e. BondSpacing of the bond's own length; inset 1.487 at the end with a substituent on its side, 0 at the other), dashed by the same rule: 3 segments of 4.27 on 12.81; the main line solid | exact | — |
| Dash count rule | the odd count nearest span / t, with t = 1.3 x HashSpacing: the style probes' sweep (2026-12-03; C···C at 0.5–2.5 x the bond length in 0.1 steps, into OH, Br and NH, partial doubles; 41 lines per style) bounds t / HashSpacing to 1.296–1.325 at x1.0, x0.8 and x0.6 and 1.25–1.31 at presentation (HashSpacing 5.67). The count follows the bond-length multiple (3, 5, 7, 9, 11 segments from 0.5, 1.0, 1.4, 1.9, 2.3 x the bond), so the pattern scales with the style; ts_x1.0's five lines hold. Our 2026-12-02 fit (3.75, segment nearest t) was wrong: no segment rule fits the sweep | fit (rule) | `ts.dash_length` 1.3 x HashSpacing: 3.25 / 2.6 / 1.95 / 7.371 |
| Dash joins | the first or last dash at an unlabeled atom joins the next bond like a line (miter with C=C at C42; pointed at the SN2 carbon, degree 5); ours joins it in the chain (§1) | exact | — |
| Hydrogen bond (Display Dash, Display2 DottedHydrogen) | one stroked path, 0.70 wide, stroke-dasharray 1.25 (dash = gap), from the H end; its ends 6.19 from H and 5.50 from O (the §2.1 clip gives 6.11 / 5.42: within 0.08). The style probes (n=4 each): width 0.70 at x0.8 and x0.6, 2.6 at presentation (1.2 x LineWidth on the SVG's 0.05 pt grid); dash 1.0 / 0.75 / 2.85 = 0.5 x HashSpacing | exact | `ts.hbond_width` 0.70 (presentation 2.6), `ts.hbond_dash` 0.5 x HashSpacing |
| Partial double with no substituents (the style probes) | not centered: the solid line on the axis, the dashed line a full BondSpacing to the right of B → E (below, for B left of E), the bond's whole length; at 1.5 and 2.0 x the bond its offset is BondSpacing% of the bond's own length (ACS) or BondSpacingAbs (presentation: 5.67 at every length). The side is the drawer's choice in ChemDraw (dashed on either side with the solid line on the axis, or both lines centered on it; the user, 2026-12-03): this is the default ChemDraw gives Order 1.5, and ours | exact (the default) | — |
| Partial and hydrogen bonds' length | 21.55–21.60 = 1.497–1.500 x the bond length (n=5); the partial double 14.29 (0.99 x) | placement (drawn) | `ts.partial_length` 1.5 |
| Bracket lips | 2.77 on a 38.0 bar, 5.10 on 70.25: 0.0729 / 0.0725 x the bar (LipSize 60) | exact | `polymer.lip_per_height` |
| δ− | free `<t>` "δ−" (U+03B4 U+2212), label font, 10 pt; origins (1.5, −4.2), (3.4, −4.0), (3.8, −2.4), (4.4, −4.2) from the atom | by eye | user decision 2026-12-02: 0.75 x label size (`charge.digit_scale`), the §2.2 digit spots |
| ‡ | free `<t>`, 10 pt; origin 1.75 / 2.00 right of the ']' stroke, baseline 1.75 / 2.25 below its top | by eye | user decision 2026-12-02: `polymer.label_size`, `label_dx`, `label_drop` (the subscript's offsets mirrored to the top) |
| Bracket gaps | by eye (9.4 above the δ ink in the SN2 TS) | by eye | user decision 2026-12-02: `bracket.gap_x` / `gap_above` / `gap_below` |

**Our rules** (`ts.py`, `draw_mol`; unmeasured unless the table says so):
- A partial single bond is dashed; a partial double bond is a double bond (§1.1 placement) whose second line
  is dashed; one that would be centered is drawn as ChemDraw draws Order 1.5, solid on the axis and dashed a full
  spacing to the right of a → b (B → E in the CDXML; ChemDraw leaves the side to the drawer); a hydrogen bond is the dotted stroke. Dashes use
  the clip of §2.1 at labels; a wedge or hash is never partial.
- δ+ / δ− are text at `charge.digit_scale` x label size, placed by the ranked superscript spots of §2.2
  (top right snug first; below the symbol as well), each spot as it is (no stepping out), its ink 1.0 pt
  from its own symbol's ink (DELTA_GAP; digits 0.5) and 1.0 pt from its own atom's bonds
  (user decision 2026-12-02: HO's δ− in the SN2 TS goes over the O, as ts_x1.0, not against the first dash);
  on an unlabeled carbon, the unlabeled-charge rule.
- The brackets enclose the structure and its δ labels; ‡ as the table.
- Layout: an atom with two partial single or hydrogen bonds has them collinear, its other bonds at 90° (one),
  ±90° (two) or 90° / −60° / −120° (three, as ts_x1.0's methyl, wedge and hash; a wedge or hash takes a lower
  slot), each turning its branch; then partial single and hydrogen bonds out of rings are stretched to
  `ts.partial_length` (the smaller side moves). Without `orientation` the first such center with other bonds
  is turned horizontal, its first partial neighbour on the left.

**Settled by the style probes** (`reference_renders/probes/style_probe_{x1.0,x0.8,x0.6,presentation_x1.0}`, 2026-12-03;
the sweep of `presets/probe/dash_sweep.yaml`, §16): the count rule and its scaling, the centered partial double, the
hydrogen bond at other scales and line widths (table above); a hydrogen bond inside one fragment survives (the gate,
§19.2). The centered partial double's side has no ChemDraw rule (the drawer picks it; the user, 2026-12-03), so
nothing is open.

### 19.1 Validation

A TS is no molecule: `ts.parse` checks the SMILES with the partial and hydrogen bonds out (a partial bond
counts half its order, a hydrogen bond nothing, toward each atom's valence; RDKit sanitizes the rest).
Electron bookkeeping never runs on one: a TS in a step with curved arrows, in resonance or in a cycle is
a schema error.

### 19.2 CDXML (gate phase 11: `cdxml_gate.py --phase 11`)

As ts_x1.0: a partial bond `Display="Dash"`; a partial double `Order="1.5" Display2="Dash"`; a hydrogen bond
`Display="Dash" Display2="DottedHydrogen"`. δ and ‡ are free `<t>`s after the fragments (δ with
`InterpretChemically="no"`, as charge digits, §13.4). Per TS the ']' `<graphic GraphicType="Bracket"
BracketType="Square" LipSize="60">` (BoundingBox top first) with an `<objecttag TagType="Unknown"
Name="bracketusage">`, the '[' (bottom first), and after the schemes a `<bracketedgroup BracketedObjectIDs>`
holding every node of the fragment and a `<bracketattachment GraphicID>` per bracket ('[' first), as ChemDraw wrote.

**ChemDraw's DTD deviations in ts_x1.0** (`tests/cdxml_helpers.py`): (1) `Display2="DottedHydrogen"` is not in
the 2003 DTD's enumeration: ChemDraw 26 writes it and it is the only way to say "hydrogen bond", so ours writes
it too and the DTD check accepts that value (DTD_GAPS, as for ChemDraw's two undeclared attributes). (2)
ChemDraw drew the O···H bond between two fragments and kept the `<b>` directly in their `<group>`, which the
DTD's group content forbids; this is accepted for ts_x1.0 only (REFERENCE_DTD_GAPS). **Ours keeps the whole TS
in one fragment**, hydrogen bond included, so the file stays DTD-valid and the scheme's `<step>` cites one
fragment, as for every other species (a group as a step reactant is untested).

Gate (re-saves 2026-12-02 in `reference_renders/resaves/phase11/`): ChemDraw keeps the hydrogen bond inside
one fragment, every partial and partial double bond, the δ / ‡ texts and the brackets; it drops the ']''s
`bracketusage` objecttag (harmless) and flags the TS atoms' valences ("invalid valence", "too many bonds
to this unlabeled Carbon"), as on its own ts_x1.0. Two findings:
- A lone HO⁻ stored as ChemDraw stores a right-justified label ("OH" on the O) was re-laid as OH on open,
  with `LabelDisplay` Right or Left alike; ChemDraw's own HO⁻ (`ho_label_reference.cdxml`, user-drawn) is
  the drawn text "HO", Left, the node on the H's center: §13, now ours for every lone H-first label.
- In m1_hbond_x1.0 ChemDraw draws the carbonyl O (the H-bond's acceptor) 0.65 left and 1.12 up of its node:
  bond_spacing / 2 square to the C=O, toward its second line. The hydrogen bond places the C=O as a side double
  (main line on the axis, second toward the H-bond ring), but doesn't count toward the O's degree, so the O is
  a terminal label centered between the lines, as acetaldehyde's O (§1.1, `Drawer.center_terminal_labels`).
  The same shift, x k, in every style probe's copy. Ours keeps the O on its atom (user decision 2026-12-03:
  it looks better); ChemDraw re-lays the label from the node on opening, so the CDXML is unaffected. Deliberate
  difference, not Open.

## 20. Bracketed charged species (no ChemDraw reference; user decisions 2026-12-03)

`bracket:` on a species draws it in square brackets with its overall charge at the ']' top right:
[NH₄]⁺, [SO₄]²⁻, [C₅H₅]⁻. It generalises the transition state's [ ]‡ (§19): the same brackets, with a charge
where the ‡ goes. There is no ChemDraw reference: the bracket values are §19's (user decisions), and the
charge position is a placement default derived from the ‡ keys, so no number is new. Unmeasured.

- **Brackets**: as §19: bars `bracket.gap_x` beyond the structure's ink, lips `bracket.gap_above` /
  `gap_below`, lip `polymer.lip_per_height` x the bar. They enclose every drawn atom charge and dot.
- **Charge**: by default the net formal charge of the drawn atoms (none drawn when it is 0: brackets only);
  `bracket: {charge: "3+"}` overrides it (display only, as `charge_labels`). Drawn as an atom's charge is
  (§2.2): the bars, digits at `charge.digit_scale` x the label size (2−, 3+), and a ±1 circled when the
  species circles its charges (`charges.circled` / `circled_charges`); digits are never circled.
- **Placement** (`decorations.place_brackets`; placement default): the sign's ink left edge where the ‡'s ink left
  edge would be (‡ origin `(]` bar + `polymer.label_dx`, top lip + `polymer.label_drop)` plus the ‡'s ink box at
  `polymer.label_size`), the sign's ink vertical center on the ‡'s.
- **Atom charges**: hidden inside the bracket ([NH₄]⁺ shows a plain N); `bracket: {atom_charges: true}` draws
  them again. A `charge_labels` text (or a Lewis oxidation state) is always drawn. A hidden charge frees its
  spot for lone pairs (`Drawer.charge_sign` returns None).
- **Allowed** with `lewis`, `chair`, `highlight`, abbreviations, in schemes, mechanisms and cycles. **Refused**
  with `transition_state` (it has its brackets), `polymer` (its own brackets), `salt` (the salt's text would
  land inside the bracket; may come later) and on a resonance contributor (the resonance brackets already
  enclose it).

### 20.1 CDXML (gate phase 12: `cdxml_gate.py --phase 12`)

The brackets, the ']''s `bracketusage` objecttag and the `<bracketedgroup>` exactly as a transition state's
(§19.2). The charge, for the ‡: a free `<t>` ("+", "−", "2−", "+3") with `InterpretChemically="no"` at the
digit size, its ink centered where the drawing centers the sign (`cdxml_writer.sign_text`, shared with charge
digits, §13.4). Even a plain ±1 is text, never a Symbol: ChemDraw binds a free sign symbol to the nearest atom
and resets that atom's charge (§13.4). A circled ±1 is a free CirclePlus / CircleMinus `<graphic>` with no
`<represent>` (it survives: gate below). Hidden atom charges write no symbol; the nodes keep the
SMILES `Charge`.

Gate (re-saves 2026-12-03 in `reference_renders/resaves/phase12/`, ChemDraw 26.1.0.6801): **passed** for the
drawing; the re-saved SVGs match ours.
- The free charge texts ("2−", "−", "2+", "+") stay free texts: no node gains a `Charge` from them.
- The free CirclePlus stays free and unmoved (largest move 0.000), with ChemDraw's warning "Chemical symbol is not
  associated with an atom" (harmless, as for Lewis structures' free LonePairs).
- Each `<bracketedgroup>` still holds every node of its fragment and the brackets don't move; ChemDraw reorders
  the groups and drops the ']''s `bracketusage` objecttag (harmless, as §19.2).
- **Hidden atom charges are lost on open**: a node with `Charge` and no sign symbol opens neutral, as §13.4
  found for Fe2+ (sulfate's two O, Cp's CH, [NH4]⁺'s N, hydroxide's O, pyridinium's N), and ChemDraw then
  warns of invalid valences. The drawing is unchanged; the CDXML is for appearance, not chemistry (§13.4). Atom charges kept with `atom_charges: true` keep their bound symbols and `Charge`.
- In m2_bracket_x1.0 the HCl and Et₂O captions became formula fragments, as every chemical caption does (§13.1).

## 21. Haptic complexes and aromatic circles (source: haptic_x1.0, aromatic_x1.0, ChemDraw 26.1.0.6801; `measure_refs.py --haptic`)

haptic_x1.0 holds η²-propene Pd, η³-allyl Pd, ferrocene, a CpML₃ half-sandwich and an (η⁶-benzene)M(CO)₃
(drawn with Co, element 27, where Cr was meant). The perspective rings, their bold and wedged bonds and the
η³ arc are ChemDraw's own drawing of what the user placed: their widths are exact; positions (ring centers,
ellipses, metals, the η lines' ends) were placed by hand and are centered where they should be (the user,
2026-12-11). aromatic_x1.0 holds benzene, naphthalene and a Cp with ChemDraw's circle (Oval Circle). One
reference set at x1.0: every haptic key is a ratio to the bond length, inradius or MarginWidth, the same in
every preset (`exempt`).

| Measured | Value | Class | Preset key (`haptic.`) |
|---|---|---|---|
| Aromatic circle | radius 9.01 in rings of inradius 12.47 (benzene, naphthalene: three) = 0.7225; centered on the ring; stroke 0.6. The Cp drawn with the Orbital tool 0.7086 | exact (ratio) | `circle_per_inradius` 0.7225 |
| Perspective ring | a regular polygon, its y scaled by 0.573 (Cp above Fe, M), 0.582 (Cp below Fe), 0.587 (benzene): mean 0.58. An odd ring points a vertex at its metal; an even ring has vertices left and right | fit | `foreshortening` 0.58 |
| Front bonds | the front edge Bold (2.0 wide, LineWidth's BoldWidth), the bonds beside it wedges 0.6 → 3.0, wide at the front; every corner mitered (polygon widths match ChemDraw's exactly) | exact | — |
| Ellipse | Cp 7.65 x 3.04 (three) = 0.772 / 0.307 x the flat ring's inradius 9.91; benzene 9.90 x 4.63 = 0.794 / 0.371 x 12.47. ChemDraw's ellipses sat 0.5–0.7 above the ring center (by hand): ours centered | exact (size), centered by rule | `ellipse_a_5`, `ellipse_b_5`, `ellipse_a_6`, `ellipse_b_6` |
| η⁵ / η⁶ line | 18.00 = 1.25 x the bond length (four), ring center to metal | placement | `ring_distance` 1.25 |
| η² metal | 14.38 from the C=C's axis = 1.0 x the bond length, on the perpendicular through the midpoint | placement | `eta2_distance` 1.0 |
| η² line end | 1.60 from the C=C's axis = 1.0 x MarginWidth; the η³ line starts as far beyond the arc's apex (user, 2026-12-11) | placement | `gap_per_margin` 1.0 |
| η³ arc | radius 11.78 = 0.818 x the bond length, AngularSize 90, apex 4.25 = 0.295 x the bond length beyond the central atom, toward the metal; the metal a bond length beyond the apex. ChemDraw's ends are round (an arc arrow's stroke); ours square (butt; the user, 2026-12-11) | exact (arc), placement | `arc_radius`, `arc_sweep`, `arc_apex` |
| Piano-stool legs | 210°, 315° (wedge) and 345° (hash), the ring straight up (both half-sandwiches) | placement | `haptic.PIANO_STOOL` |
| Strokes | 0.6 everywhere (lines, ellipses, arc) | exact | `lengths.line_width` |

**Our rules** (`haptic.py`, `haptic_draw.py`; unmeasured unless the table says so):
- Spec: `haptic: [{metal, atoms | ring}]`, the ligand its own SMILES fragment (`.`); `atoms` in chain order
  (η², η³), `ring` one ring atom's map (η⁵, η⁶: always in perspective). One group per ligand fragment, at most
  two rings per metal. The bound atoms' charges and radicals are hidden (an η³ allyl is drawn with single
  bonds); the metal's charge is drawn as written. `aromatic_circles: true` per species draws every
  all-aromatic ring (RDKit's aromaticity of the SMILES) with single bonds and a circle.
- Layout: the first ring group (else the first group) straight up from its metal. A metal with one η group
  has its other bonds (legs) under it: three legs as PIANO_STOOL for a ring, at 210°, 300° (wedge), 345°
  (hash) when a leg carries a label (the measured 315° crowds L / CO; the user, 2026-12-11); any other count
  spread evenly over the lower half (225° and 315° for two). Legs are a bond length; crowded ones are stretched
  by §25's rule like any bond (2026-12-16; until then `haptic.leg_length` 1.25 on every leg, the user's choice
  of 2026-12-12: the reference's crowd their labels).
- Occlusion (the user, 2026-12-11): a ring above its metal has the η line behind it, cut by the ellipse's
  front arc and the front bold and wedge bonds (each grown by the §14.2 clearance; oblique ends). A ring below
  its metal has the line in front, cutting the ring's back bonds and leaving a gap in the ellipse's back
  arc. ChemDraw draws neither (its ellipse is whole); ours breaks them (the user's request).
- A metal's η bonds count as bonds for centering its label (§2, `centered_label`): Fe between two rings and
  a Pd with an η bond and two legs are centered (gate phase 14).
- A bond whose §2.1 clip ends inside a metal symbol's convex hull, in the gap between letters (Pd's under
  the P's bowl at 300–315°), stops where it leaves the hull, if that is 0.5 pt or more farther out
  (`draw_mol.HULL_GAP_MIN`). ChemDraw draws into the gap; we don't (the user, 2026-12-12). This covers a bond
  coming in under the bowl from any angle (the user, 2026-12-17: (dppe)PdCl₂'s two Pd–Cl stay equal, where
  ChemDraw runs the 240° one up under the P; §25). Not other labels: ChemDraw's own gaps (clearance_x*) are exact.
- A metal's charge sign ignores η-bound atoms when it keeps nearest its own atom (§2.2): the η³ Pd⁺'s sign at
  the upper right (the user, 2026-12-12).

### 21.1 CDXML (gate phase 14: `cdxml_gate.py --phase 14`)

The reference draws each η bond from a dummy carbon in its own fragment. Ours: a `<n NodeType="MultiAttachment"
Attachments="…">` on the bound atoms' nodes, at the drawn line's start (the ring's centroid, or the gap
beyond the C=C or the arc), bonded to the metal. Its Z is below the fragment's other bonds, except the line in
front of a ring below its metal (ChemDraw cuts the lower-Z bond of a crossing). A circle is an `<graphic
GraphicType="Oval" OvalType="Circle">` in the fragment, an ellipse `OvalType=""` (both as the references); ring
bonds under either are `Order="1.5"`; the front edge `Display="Bold"`, the bonds beside it `WedgeBegin` (narrow
at the back). The η³ arc is a headless arc `<arrow>` on the page, as an entering tail (§15.3); its ligand's
bonds single, as the reference's.

Gate (re-saves 2026-12-14 in `reference_renders/resaves/phase14/`, round 2): ChemDraw keeps every
MultiAttachment node with its attachments and position, every oval, the η³ arc and the Pd⁺'s charge
(Analysis C39H35P2Pd+). Round 1 found the η² bond notching the C=C's second line until sent to back: η bonds
now at the back. Round 2: ChemDraw centered Fe and the η² / η³ Pd's labels (LabelAlignment Center: their η
bonds count; ours now as it, §21); it sets two bonds of each Cp ring to single (Order 1.5 dropped, its own
reading of Cp; the reference has the same mix, nothing drawn changes); it reads the CO text labels as
fragments (NodeType Fragment, same drawing). The cycle's scheme steps, captions and numbers change as in
every cycle (§15.3).

## 22. Coordination geometry (source: coord_geom_x1.0, ChemDraw 26.1.0.6801; `measure_refs.py --coord`)

coord_geom_x1.0 holds a T-shaped PhPd(Br)P(t-Bu)₃, cis- and trans-Pt(NH₃)₂Cl₂, (dppe)PdCl₂, tetrahedral
Pd(PPh₃)₄ and Ni(CO)₄, trigonal-bipyramidal Fe(CO)₅, octahedral Mo(CO)₆, trans- and cis-Co(NH₃)₄Cl₂, and
Ru(bpy)₃ flat and as both enantiomers (Δ, Λ). Directions are on a 30° grid (15° for the tetrahedron's front
pair) to 0.05°: ChemDraw's bond tools, placed by the user. Every wedge and hash is narrow at the metal (B the
metal); their shape is §2's (stereo_x\*). One reference set at x1.0: every key is a direction or a ratio to
the bond length, the same in every preset (`exempt`).

| Measured | Value | Class | Preset key (`coordination.`) |
|---|---|---|---|
| T-shaped | 180°, 0° (the trans pair), 90° | placement | `SLOTS` |
| Square planar | 0°, 90°, 180°, 270° (cis- and trans-Pt alike) | placement | `SLOTS` |
| Tetrahedral | 90°, 210°, 285° (wedge), 345° (hash): Pd(PPh₃)₄ and Ni(CO)₄ alike | placement | `SLOTS` |
| Trigonal bipyramidal | 90°, 270° (axial); 180°, 330° (wedge), 30° (hash) | placement | `SLOTS` |
| Octahedral | 90°, 270° (axial); 210°, 330° (wedges), 30°, 150° (hashes): Mo(CO)₆, both Co(NH₃)₄Cl₂ and both stereo Ru(bpy)₃ alike | placement | `SLOTS` |
| Ligand bond, flat shapes (T, square planar) | 1.000 x the bond length (three) | placement | a bond length; §25 stretches crowded ones |
| Ligand bond, wedged shapes | 1.250 x the bond length (four), stretched by hand (the user, 2026-12-16), not ChemDraw's template | placement | a bond length; §25's rule gives 1.25 on all four by itself |
| Rigid chelate (bpy) | each bpy over two adjacent slots 60° apart, Ru–N 2.0 x the bond length: Ru and the two N an equilateral triangle, the N–C–C–N edges a hexagon's. Flat Ru(bpy)₃: the same six directions, no marks. Δ and Λ differ only in which slots each bpy joins (30°+90°, 150°+210°, 270°+330° vs 330°+30°, 90°+150°, 210°+270°) | exact (rings), placement (slots) | — |
| Flexible chelate (dppe) | hand-placed: P–C–C–P three edges of a regular hexagon (bond length 1.0), Pd on its mirror line 0.862 x the bond length below the P's, Pd–P 1.32, bite 98.4°; the two Cl at 240° and 300° (60° apart), 1.0 | placement | — |

**Our rules** (user decisions 2026-12-14; `coordination.py`):
- Spec: `coordination: [{metal, shape, ligands}]` per species, explicit only (no key: 1.0's layout).
  `shape` is `linear`, `T`, `square_planar`, `tetrahedral`, `trigonal_bipyramidal` or `octahedral`; `ligands`
  the donor atoms' maps in the shape's slot order (cis / trans, Δ / Λ are the user's choice). Linear is
  180°, 0° (no reference needed: a straight line). Square pyramidal, seesaw and others are refused (backlog,
  each needs a reference).
- Lengths: flat shapes (linear, T, square planar) 1.0, wedged shapes 1.25 (the reference's split).
- Layout: each monodentate ligand laid out alone by CoordGen with the metal as its substituent and turned
  onto its slot, kept or mirrored about it, whichever crowds the others least (1.0's cross rule). A chelate
  (two donors on one ligand, cis slots) is laid out with its ring closed through max(1, 6 − b) dummies in place
  of the metal (b: atoms on the donor-to-donor path), so a five-membered chelate's backbone is a hexagon's
  three edges (bpy, dppe), and carried rigidly onto its slots at r = d / (2 sin(θ/2)): bpy over 60° is Ru–N
  2.0, as the reference. Tridentate and bridging ligands are refused.
- **Flexible chelates on wedged shapes** (the user, 2026-12-18, M5 r6; no reference): a chelate whose
  donor-to-donor path has no bond in a ring of the ligand (en, dppe, acac) on a tetrahedral, trigonal-bipyramidal
  or octahedral metal has its donors on their slots a bond length out, as a monodentate ligand's, and its
  backbone fitted between them as an arc of bond-length chords bulging away from the metal; what hangs off a
  path atom is carried with it, turned with the ring's outward bisector there. Before, the rigid rule gave an en
  over a 60° pair Co–N 2.0 and one over a 120° pair 1.155, in one complex. Every bond off the metal is now alike,
  and §25 stretches them together. Rigid chelates (bpy, phen) and the square-planar rule above are unchanged.
- A square-planar metal with one chelate and two other ligands is drawn as (dppe)PdCl₂: the others 60° apart
  (`SQUARE_OTHERS`, measured 60.0), the chelate's donors 100° apart (`SQUARE_BITE`, measured 98.4) on the same
  line; round defaults (the user, 2026-12-14: an exact square, turned −45°, leaves the Pd–Cl lines 1.2 pt).
- Not turned by default (the slots are the drawing); `orientation.rotate` turns it. A flip mirrors it and
  swaps every wedge and hash (with the mirror through the page, a C2 turn: the same molecule; Δ stays Δ).
- A charged complex is best bracketed (`bracket: true`, §20): six bonds 60° apart leave the sign no gap.
- **η groups on slots** (backlog C17; the user, 2026-12-18; no reference: composed of §21's measured placements and
  this section's slots). An η² or η³ group (§21) on a coordination metal takes one slot, named in `ligands` by any
  of its bound atoms. Its η line runs along the slot: an η² C=C square to it, its midpoint `haptic.eta2_distance`
  (1.0) bond lengths from the metal; an η³ arc's apex a bond length out (§21). The ligand is placed as §21 places
  it on its stand-in's direction (substituents away from the metal), the mirror choices left to the crowding pick.
  When §25 stretches the metal's bonds, the η line grows by the same factor (the user, 2026-12-18: one of the
  metal's bonds for §25; (η²-C₂H₄)Fe(CO)₄'s CO at 1.25, its C=C's midpoint 1.25 bond lengths out; the η³ line
  measured to the arc's apex). Haptic's own layouts (piano stool, sandwich) keep §21's distances. On a wedge or hash slot the η line is drawn plain. η⁵ / η⁶ rings take no slot (refused: their
  perspective needs straight up or down; haptic's piano stool and sandwich draw them), and a species with
  `coordination` gives every haptic metal an entry.

### 22.1 CDXML (gate phase 15: `cdxml_gate.py --phase 15`)

Ligand bonds are ordinary `<b>`s; wedges and hashes `WedgeBegin` / `WedgedHashBegin` with B the metal.
Gate (re-saves 2026-12-14 in `reference_renders/resaves/phase15/`, ChemDraw 26.1.0.6801): **the drawing passed**.
- The metal bonds are unchanged (13 wedges and 13 hashes, B the metal; 32 plain), and nodes and labels move at most 0.33 pt.
- ChemDraw warns of an invalid valence on every neutral donor bound to a metal (NH₃, bpy's N, PPh₃,
  P(t-Bu)₃), as it does on the same atoms in coord_geom_x1.0 itself. Harmless.
- The bracketed Co⁺ and Ru²⁺ lose their node `Charge` (no sign symbol, §20.1); the "+" and "2+" stay free
  texts at the bracket, as in coord_geom_x1.0, which has no metal `Charge`.
- **Fixed after the gate:** a left-hand CO (drawn "OC", right-justified) was stored as "OC", and ChemDraw,
  reversing a right-justified CO on open, showed "CO" with the bond at the O. It is now stored as "CO", as
  coord_geom_x1.0 stores it (`cdxml_writer.nickname_node`: the stored form is computed from the drawn text).
  The phase 14 haptic case, (arene)Cr(CO)₃, had the same fault. **Confirmed** by round-2 re-saves of phases 14 and
  15 (round 1 in `phase15_1/`): ChemDraw shows "OC", and labels now move at most 0.01 pt (0.33 in round 1).

**η groups on slots, gate phase 24** (`cdxml_gate.py --phase 24`; re-saves 2026-12-18 in
`reference_renders/resaves/phase24/`, ChemDraw 26.1.0.6801): **passed**. m1_coordination_x1.0 (Zeise's anion,
(η²-C₂H₄)Fe(CO)₄ with its η line stretched 1.25x), coordination_haptic_step_x1.0 and _cycle_x1.0.
- Every η line's `MultiAttachment` node and its `<b>` kept (as phase 14), each C=C's `DoublePosition="Right"` kept
  (stage 3's fix: the second line away from the metal), the metal bonds unchanged (Fe's wedge and hash narrow at
  the metal); nodes and labels move at most 0.01 pt. ChemDraw's SVGs draw the complexes as ours (by eye).
- As in earlier gates: the bracketed metals lose their node `Charge` (§20.1), the C₂H₄ captions become formula
  fragments (§13.1), and the cycle's `<scheme>` is rebuilt from the drawing (§15).

## 23. Bridged bicyclic cages (source: bicyclic_x1.0, ChemDraw 26.1.0.6801, redrawn 2026-12-15; `measure_refs.py --bicyclic`)

bicyclic_x1.0 (the user, redrawn 2026-12-15 in the chairs' perspective, §14.1): norbornane, bicyclo[2.2.2]octane,
bicyclo[3.2.1]octane, bicyclo[3.3.1]nonane, tropane, camphor and quinuclidine in perspective; norbornane,
bicyclo[2.2.2]octane and quinuclidine flat ("better aligned with normal skeletal structures"). Method:
`measure_refs.py --bicyclic` (`chemdraw_refs/bicyclic.py`): per fragment the cage (two bridgeheads, three bridges,
longest first), its vertices per bond length from bridgehead A (y down; A, B, then each bridge from A to B), its bond
lengths, the crossing (front by Z), wedges and substituents. One reference set at x1.0: every key is a ratio to the
bond length or an angle, the same in every preset (`exempt`).

| Item | Measured | Class | Preset key (`bicyclic.`) |
|---|---|---|---|
| Perspective frames | bonds 1.000 or 0.750 (foreshortened) x the bond length on the chair's grid (12.47 / 7.20 offsets, §14.1); [3.3.1]'s second three-atom bridge hand-placed (1.076, 0.881) | exact | `b221`, `b222`, `b321`, `b331` (`vertices`) |
| Derived drawings | tropane on [3.2.1], camphor on norbornane, quinuclidine on [2.2.2]: their cages fit the parent's within 0.001 pt (`same_as`) | exact | — |
| Crossings | one per perspective cage: norbornane and [3.2.1] draw bridgehead A's bond into the longest bridge in front; [2.2.2], [3.3.1] and quinuclidine bridgehead B's bond into the second bridge | exact | `front` |
| Flat views | the two longest bridges a regular hexagon (bridgeheads para, 2.0 apart); norbornane's bridge atom at the centre, both bridge bonds `WedgeBegin` (narrow at the bridgehead); [2.2.2]'s inner bridge 0.800 / 0.615 / 0.800, no marks | exact | `b221_flat`, `b222_flat` (`wedges`) |
| Camphor's substituents | bridgehead methyl at 180° (along the axis from the other bridgehead), C=O at 270°, the gem-dimethyl at 45° and 135° (90° apart about 90°) | placement | `geminal_deg` 90 |
| Tropane's N-methyl | 90° (straight up from the bridge N) | placement | — |
| Heteroatom bridgehead | quinuclidine's N on the front bond's bridgehead (B); ChemDraw draws the rear bond through the N (its knockout misses it) | placement | — |

**Our rules** (`bicyclic.py`; user decisions 2026-12-15: automatic, `bicyclic: false` opts out; the perspective
view by default, `bicyclic: flat` for the flat ones):
- Scale (user, 2026-12-15): every perspective template is drawn at 1 / 0.750 = 1.333 of its measured size, so
  norbornane's foreshortened two-atom bridge bond comes out at the bond length and a double bond there
  (norbornene) reads as one (`bicyclic.scale`, from the b221 template). Substituent bonds stay at the bond length;
  the flat views as measured.
- A species whose one bridged ring system is a bicycle with a template ([2.2.1], [2.2.2], [3.2.1], [3.3.1]) is drawn
  on it, whatever its elements. Others (α-pinene's [3.1.1], adamantane, morphine) keep RDKit's layout and validate's
  molfile hint. A molfile keeps its own layout. `rotate` and `flip_v` are refused on a templated cage; `flip_h` draws
  the template's mirror image.
- Placement: every way the cage maps onto the template (bridgeheads swapped, equal bridges exchanged) and its mirror
  image in x. RDKit's 3D embedding (the SMILES stereo kept; of 10 conformers the lowest MMFF energy, as one
  embedding can leave cocaine's piperidine a twist boat) is fitted to each (least squares); the left-out axis is
  the depth. A placement whose depths put the template's front bond behind is dropped (the flat norbornane: its
  bridge atom must be nearer than the bridgeheads), so the drawing shows the molecule, not its mirror image; without
  stereo in the SMILES either mirror image will do. Atom depths (Atom.z) are the fitted ones, so a substituent's
  crossings are decided by the same rule as the cage's (§14.2).
- Substituents: a bridgehead's along the axis from the other bridgehead (its direction in 3D); another cage atom's
  away from its two cage neighbours (the opposite of their unit vectors' sum); both on a 30° grid unless that comes
  within 30° of a cage bond. Two substituents, or one on a stereocenter, take the two slots `geminal_deg` apart about
  that line: exo / endo by which of the other two bridges the bond leans toward in 3D (mean distance to their
  atoms; a lone substituent's partner is its H), the slot leaning toward the same bridge on the page (2-norbornyl:
  endo toward C5–C6, under the cage); a lone one on the bisector instead when its 3D bond projects nearer that
  (endo-2-norborneol at the front vertex: straight down; user, 2026-12-15). Atoms further out: RDKit with these pinned (chair.py's second shell).
- Chair rings (user, 2026-12-15: cocaine): a six-membered cage ring that fits the chair template (turned, scaled,
  mirrored; within 0.15 of its bond length: [3.2.1]'s and both of [3.3.1]'s, not [2.2.2]'s boats) gives the atoms
  of its longer bridges the chair's bonds (§14.1): axial along the template's axial, equatorial along the ring bond
  one removed. Of two substituents the one nearer the 3D ring's normal is axial; one alone is axial when within
  60° of it, else equatorial (cocaine: 2β-CO₂Me axial, 3β-OBz equatorial). A double bond out of the ring (C=O)
  stays on the bisector; the one-atom bridge (tropane's N) keeps its own rule.
- Flat views: a lone substituent on the bisector (120° to both ring bonds), its stereo by a wedge.
  A bridgehead heteroatom's lone pair goes where its substituent would (quinuclidine's N, out along the axis).
- Choice: fewest crossings outside the cage's own, then (a species drawn from another cage: a product from its
  reactant) the reactant's placement unless that crowds more than 0.5 bond length, then the least crowded (to 0.1
  bond length), a heteroatom bridgehead on the front bond's end, substituents nearest the viewer (camphor: both on
  the front bond), the template unmirrored. With these, all ten drawings come back on ChemDraw's positions (0.1 pt)
  with its front bonds (`tests/test_bicyclic.py`).
- The flat views refuse a cage whose shortest bridge (inside the hexagon) carries substituents (camphor); their other
  stereocenters get wedges as usual, the bridgeheads none but the template's.
- A label hides a bond behind it (`draw_mol.label_cut`, any species): a bond farther than the labeled atom (depth),
  or crossed by a bond through it, stops the §2.1 clearance short of the element outline on each side. ChemDraw
  draws quinuclidine's rear bond through the N; the user asked for it hidden (2026-12-15).

### 23.1 CDXML (gate phase 18: `cdxml_gate.py --phase 18`)

The cage is ordinary nodes and bonds; the crossings go in Z order as §14.2 (ChemDraw cuts the lower-Z bond). Like
ChemDraw's own perspective drawings, a perspective cage carries no stereo marks: its stereo is in the geometry, which
ChemDraw doesn't read. The flat norbornane's bridge is two `WedgeBegin` bonds, as in bicyclic_x1.0.

**Gate (phase 18, passed 2026-12-15):** `cdxml_gate.py --phase 18` writes bicyclic_x1.0's templates and
m1_bicyclic_x1.0. ChemDraw's re-saves pair every node (187 in m1_bicyclic) and record the same front bond
(CrossingBonds, by Z) at all 23 crossings. Positions, label and fragment boxes agree within 0.012 pt, once the
fragment box counts the whole miter at a sharp corner (§1 joins; before that, boxes were up to 1.28 pt short at
norbornane's 23° corner, and m1_chair_2's spiro pentagon box 1.1 pt short).

## 24. Atropisomers (source: atrop_x1.0, ChemDraw 26.1.0.6801; `measure_refs.py --atrop`)

atrop_x1.0 (drawn 2026-12-11): (R)- and (S)-BINOL, BINAP (PPh₂ nicknames) and 2,2′-dimethylbiphenyl. Each half of
the biaryl is drawn flat (regular hexagons) and marked as a ring seen in perspective: one ring edge Bold, the two
ring bonds beside it wedges, wide at the bold edge. Method: `measure_refs.py --atrop` (`chemdraw_refs/atrop.py`):
per drawing the axis, each half's marked edge (side of the axis line, distance from it, angle to the axis, whether
it is in the ring through the axis atom), the axis atom's ring neighbour on the marked side, ChemDraw's `AS` and
RDKit's label; the marks' ink from the SVG. The ink is §21's perspective-ring ink, so no new preset key: every
value below is a rule on `lengths.*`, the same in every preset.

| Item | Measured | Class | Source of our value |
|---|---|---|---|
| Halves | both halves marked in all four drawings, their marked edges on **opposite** sides of the axis line (each half a ring tilted about the axis, the two about 90° apart) | exact | rule |
| Marked edge | parallel to the axis (0.00°), the farthest ring edge from the axis line on its side: 0.866 x the bond length in the ring through the axis atom (C2–C3), 2.598 in the fused ring beyond (naphthalene's C6–C7, when the 2-substituent side is behind) | exact | rule |
| Marks | edge Bold, wedges on its two ring neighbours, narrow away from it (ChemDraw writes WedgeBegin / WedgeEnd by drawing direction) | exact | §21 |
| Ink | wedge 0.60 → 3.00 (`line_width` → `wedge_wide_end`), bold 2.00 (`bold_width`), mitered corners as §21 | exact | `lengths.*` |
| Bold double | every bold edge is Order 2: the second line inside the ring at 3.29 from the bond axis = `bond_spacing` + (`bold_width` − `line_width`) / 2 (model 3.292), 0.60 wide, trimmed 1.90 at each end = that offset x tan 30° (model 1.901; §1.1's inner line at a larger offset) | exact (8 lines) | rule |
| Stereo | ChemDraw: AS M on (R)-BINOL, P on (S)-BINOL and BINAP, none on the biphenyl. RDKit 2026.09 reads the same wedges as STEREOATROPCW / CCW and labels all four (biphenyl M) | exact | — |
| Layout | BINOL, BINAP: axis vertical, the halves mirror images across the line through the axis's midpoint (2-substituents syn, both right); biphenyl: axis horizontal, halves related by a 180° turn (methyls anti) | placement | user decision |

**Our rules** (`atrop.py`; user decisions 2026-12-15):
- Spec: `axial: [{axis: "a-b", config: Ra | Sa | P | M, ortho: syn | anti}]`, atom maps of the two axis atoms.
  Ra = M, Sa = P (CIP: Ra's near-1 → near-2 → far-1 runs counter-clockwise exactly when far-1 is clockwise from
  near-1; ChemDraw and RDKit both call the reference's (R)-BINOL M). The configuration is RDKit's: the drawn marks
  are put on one side, the axis atom's bond to its ortho atom on that side is given a wedge in a molblock of the
  whole molecule (abbreviations expanded, so CIP ranks see OMe and PPh₂ as atoms), and RDKit's CIP label of the
  axis decides; the other side when it disagrees (a hash to the other ortho atom when the bond to the forward one
  is a Kekulé double). Worked out on the final coordinates, so it survives `flip_h`, `flip_about`, rotation and
  alignment. RDKit 2026.09 perceives no axis in a ring of fewer than 8 atoms (a BINOL phosphate's 7-ring): then
  the label is read on a copy with that ring cut at its single bond farthest from the axis (the ortho atoms' first
  spheres, where their CIP order is decided, unchanged); ChemDraw's AS checks it in the gate.
- A species whose halves' ortho atoms are equivalent (a 2,6-dimethylphenyl, a para-phenylene) is refused: RDKit
  finds no axis.
- Layout (one axis, not in a ring; user: syn, axis vertical): each half keeps CoordGen's own drawing; half a is
  turned so the axis points down from a, half b so it points up from b, a on top. Each half's ortho atom with the
  higher CIP rank (RDKit's legacy rank on the whole molecule) goes right; `ortho: anti` puts b's left. `rotate`
  and flips apply after (the default `auto` rotation is 0). An axis in a ring (a BINOL phosphate): CoordGen's
  layout turned so the axis is vertical, a on top, mirrored so a's higher-ranked ortho atom is right. Several
  axes keep CoordGen's layout. The rank is a layout choice only (atomic numbers sphere by sphere out from the
  ortho atom, CIP-wise), not the configuration.
- Several axes (a terphenyl): a ring system two axes share is marked once, by the first; a later axis takes its
  side from those marks, and its other half is mirrored across the axis (as `flip_about`) when that side gives
  the wrong configuration.
- Marks (user: both halves): each half's ring system (the rings through its axis atom and those fused to them,
  not a ring holding the axis bond); its marked edge the ring bond (in one ring of it only) within 10° of parallel
  to the axis, farthest on its side; wedges on that edge's ring neighbours in the same ring, wide at the edge. A
  half with no such edge (a five-membered ring) is left flat; an axis with neither half markable is refused.
- Kekulé: unless `kekule:` is given, a Kekulé form with every bold edge double is chosen when one exists (the
  reference's; RDKit's resonance forms), changing only bonds between atoms the SMILES wrote aromatic (a Kekulé
  SMILES keeps its bonds); else the bold edge is drawn single.
- Drawing: a marked ring's bonds are §21's mitered strips; its double bonds keep their second line (the bold
  double's as above).

## 25. Longer bonds in crowded structures (backlog C14, the user, 2026-12-16; no ChemDraw reference)

ChemDraw draws every bond its template length, however little of it shows between two labels. Ours stretches a
crowded bond in steps, a deliberate departure from the template, so the bar is set below every bond ChemDraw
itself draws in the examples.

| Item | Value | Status | Implemented as |
|---|---|---|---|
| Crowded | both ends labeled, visible line (length less both clips, §2.1) under 0.18 x its length | user choice: the examples' lowest organic bond is nitro N–O at 0.194 (m4_nitration); crowded metal bonds 0.03–0.18 (Mo–CO 0.026, Pd–PPh₃ 0.086, Cu–NH₃ 0.165, Pd–Cl 0.170); Pd–PPh₃ in a line (0.21) and arene Cr–CO (0.184) stay | `long_bonds.below` 0.18 |
| Crowded labels | two labels on one atom's neighbours (a metal's donors) closer than 0.07 bond lengths (1.0 pt at ×1.0): their bonds to it count as crowded | placement default (2026-12-18, M5 r6; unmeasured): cis-[CoCl₂(en)₂]⁺'s NH₂ labels overlap by 0.47 pt at 1.25 and clear by 1.77 at 1.5; the closest approved pair is Fe(CO)₅'s and Mo(CO)₆'s CO labels, 2.01 pt (0.14) at 1.25 | `long_bonds.label_gap` 0.07, `stretch.close_labels` |
| Steps | 1 + k x 0.25, at most 1.5 | user choice | `long_bonds.step`, `long_bonds.max` |
| What grows | every bond off the crowded bond's hub (its end with more bonds; both on a tie): acyclic bonds along their direction, the far side moving out; a ring system through the hub scaled about its centroid, what hangs off it carried along | user choice (a metal's ligands stay even; a chelate keeps its shape) | `stretch.stretch` |
| Never scaled | ring systems with an atom of a chair, a bicyclic cage, an η group or an atropisomer's perspective ring; `bond_lengths` and transition-state bonds | — | `stretch._templated` |
| Order | auto rotation first (its own grid turns: 30° steps, quarter turns for a metal cross) when that clears every crowded bond; a species aligned to another keeps its alignment and is stretched | user choice: keep the template's lengths when a normal orientation can | `chem._rotation_without_stubs`, `stretch.long_bonds` |
| Spec | `long_bonds: auto` (default), `off`, or a factor (that step on every bond between two labels) | — | `Species.long_bonds` |

Check: coord_geom_x1.0's hand-stretched wedged complexes (1.250, §22) come out 1.25 by this rule alone. CDXML: the
document's BondLength is unchanged; a stretched bond is its coordinates only.

Gate (`cdxml_gate.py --phase 22`; re-saves 2026-12-16 in `reference_renders/resaves/phase22/`): ChemDraw keeps
every stretched bond, each node where we put it (to 0.01), and the stretched hashed Mn–CO leg's two marks, as
ours. The rest changes as in earlier gates: Cp bonds lose Order 1.5, crossings get CrossingBonds, metal charges
move into the labels, an NH₃ caption becomes a formula fragment (§21.1, §22.1). Two display differences are not
from the stretch: ChemDraw centres bare ethylene's C=C in Zeise's salt (no DoublePosition), so its lower line
meets the η² line; and it draws the dppe Pd–Cl at 240° up under the P of Pd, longer than our clip (2.58 pt
ours vs about 5 in coord_geom_x1.0 at 1.0). The second is not copied: ours keeps the two Pd–Cl equal, the user's
choice of 2026-12-12 (§21; confirmed 2026-12-17, release 1.1 stage 4 dropped). The first is fixed in the writer (release 1.1 stage 3,
2026-12-17): the C=C gets `DoublePosition`, its drawn side (§13). Re-save 2 (`phase22_2/`) showed ChemDraw's Left /
Right are y-up: our first "Left" drew the line below, toward the Pt, still crossing the η² line; the writer now
writes "Right" (above). Re-save 3 (2026-12-17, `phase22/`) confirms it: the second line at y 9.52, as ours, and the
η² line whole from 13.71. ChemDraw still writes CrossingBonds between the C=C and its η² bond, as it does for
η²-propene in phase 14 (drawn right there too): bookkeeping, not a cut.

