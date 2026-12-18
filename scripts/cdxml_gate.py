"""CDXML export gate (style-spec.md §13): what does ChemDraw recompute when it opens our file?

Step 1 (default): write build/cdxml_gate/<case>.cdxml for the gate cases: the M1 references'
templates at ChemDraw's own CDXML coordinates (so a re-save can be compared with the original
reference), and render.py's CDXML output for examples/m1/m1_smiles_x1.0.yaml.

Step 2 (by hand, in ChemDraw): open each file, note any warning, and save it as CDXML and as SVG
(File > Save As, same name) into reference_renders/resaves/phase1/ (local only, like the
references: re-saves can't be regenerated, so they stay out of build/). Then drag a labeled atom (does its
charge follow?) and run Clean Structure on a copy; neither is saved.

Step 3: --diff compares each re-saved file with our export, nodes paired by position:
- the attributes ChemDraw added, removed or rewrote, counted per element and attribute, with the
  largest numeric change (label p, BoundingBox, justification, NeedsClean, charge boxes,
  DoublePosition on bonds, ...);
- for the reference cases with a re-saved SVG, its ink vs the original reference's, both drawn
  by ChemDraw at the same positions (measure_refs): label baselines and anchors, bond ends at
  labels, charge centers. Equal ink means ChemDraw drew our file exactly as its own.

Phase 2 (--phase 2, style-spec.md §13.1; files in build/cdxml_gate/phase2/): the scheme
references' round-trip exports (compare.reference_cdx_scheme) and render.py's CDXML output for
M2 specs. By hand in ChemDraw, besides the
re-saves: select each arrow (do the reaction tools see its reactants and products?), drag a
reactant, and retype a condition (does it stay in the step?). --diff then reports, per file:
1. whether every <scheme> and <step> survived with its ids and citations;
2. the arrow and <graphic> attributes ChemDraw rewrote;
3. caption p, BoundingBox, LineStarts and <s> runs;
4. for the reference cases, the caption glyphs ChemDraw drew in the re-saved SVG against the
   original reference's: line pitch of each stacked caption, and the largest glyph origin shift
   (sub- and superscripts included).

Phase 3 (--phase 3, style-spec.md §13.2; files in build/cdxml_gate/phase3/): mech_basic_x1.0 /
x0.6 round trips (compare.reference_cdx_scheme) and render.py's CDXML output for M3 specs
(two-electron arrows, fishhooks with HalfRight and HalfLeft barbs, an added reactant above its
arrow, an S-shaped tangent arrows: m3_carbonyl_addition step 1 and, a fishhook, m3_radical_propagation step 1). By hand in ChemDraw, besides the re-saves (CDXML and SVG): drag an atom with dots (do they
follow?), move a curve, and run Clean Structure on a copy. --diff reports, besides phase 2's items:
5. the curves: CurveType, ArrowheadHead and CurvePoints kept or rewritten;
6. the LonePair / Electron symbols per atom: boxes and <represent> kept;
7. the re-saved SVG's ink: each curve's stroke end, head tip and barb side against our MechArrow
   (spec cases: tip and head polygon from the layout) or the original reference (reference
   cases), and the drawn dot centers against the centers our symbols declare.

Phase 4a (--phase 4a, style-spec.md §13.3; files in build/cdxml_gate/phase4a/): round trips of
abbrev_x1.0 (templates, as phase 1), resonance_x1.0 and scheme_wrap_x1.0 (as phase 2), and
render.py's CDXML output for m1_abbrev, m4_resonance, m4_wrap, m4_nitration and m2_sequence.
By hand in ChemDraw, besides the re-saves (CDXML and SVG): expand and contract a nickname (Edit >
Expand Label), drag a contributor (do the brackets and ↔ steps hold?), and move a bracket.
--diff reports, besides phase 2's items:
8. the nickname nodes: NodeType, IsNickname, inner atoms kept or moved, label <t> rewrites;
9. the brackets: BoundingBox and LipSize (phase 2's <graphic> diff), and any <bracketedgroup>
   or objecttag ChemDraw adds (new elements in the re-save).

Phase 4c (--phase 4c, style-spec.md §13.3; files in build/cdxml_gate/phase4c/): general
abbreviations. abbrev_2_x1.0 and ligands_x1.0 round trips (templates, as phase 1) and render.py's
CDXML output for m1_abbrev2_x1.0: one of each kind (a reference template, a generated
fragment for a registry group without a reference and for the spec's own group, OTBS composed,
ring NTs with two ExternalConnectionPoints, text labels Ln and dppf with no fragment, italic t-Bu,
N3). By hand in ChemDraw, besides the re-saves (CDXML and SVG): expand and contract each
generated label (Edit > Expand Label: is it the structure?), and note any warning. --diff
reports phase 4a's items, and:
12. the two-bond labels: ExternalConnectionPoints, ConnectionOrder and BondOrdering kept; the
   text labels: NodeType, no inner fragment, <s> faces kept.
And m1_free_anions_x1.0 (TfO⁻, AcO⁻, TsO⁻, MsO⁻; TfO⁻ with its lone pairs): ChemDraw's own form of
a bond-less label (cdxml_writer.free_label, from the free_anion_variants_x1.0 re-save of
2026-11-30, kept in resaves/phase4c/): the displayed text Left, the node on its first glyph, no
Charge on the node, no NeedsClean. Passed 2026-11-30: the sign and dots stay at the O.
And m1_free_ligands_x1.0 (PPh3, PCy3; 2026-12-16): a neutral bond-less label read forward, the
P the node's atom and the rings to its right. By hand: does it show PPh3, and does Expand Label give
triphenylphosphine with the P where the label's P was?
Also label_variants_x1.0 (VARIANT_ROWS): Bpin, IPr and P(o-tol)3 with their bonds to the right in
four candidate CDXML forms, one per row (user 2026-11-03: row B keeps IPr, row C pinB; cdxml_writer
now writes those).

Phase 4b (--phase 4b, style-spec.md §13.4; files in build/cdxml_gate/phase4b/): render.py's
CDXML output for m1_charges (circled signs, 2+ / 2-, +3, triplet CH2), m1_lewis,
m1_lewis_lines and m1_lewis_assigned (oxidation states). Round 2 (2026-12-01; round 1 is in
resaves/phase4b_round1/, and the 2026-10-29 re-saves move from phase4b/ to phase4b_2026-10-29/) adds m1_lewis_geometry and
m1_lewis_geometry_lines (VSEPR shapes): diagonal LonePair boxes, free shared pairs on 30 degree bonds,
5- and 6-coordinate nodes (PCl5, SF6). By hand in ChemDraw, besides the
re-saves (CDXML and SVG): note any warning, drag a Lewis atom and a charged atom (what follows?).
--diff reports, besides phase 2's items:
10. the symbols per type, bound or free, with the largest move, and the free digit texts; node
   Charge / Radical rewrites show in the species attributes.

Draft (--lewis-draft, phase 4b; files in build/cdxml_gate/lewis_draft/): a first draft of the
charges_lewis_x* reference, for the user to edit in ChemDraw and save as the reference, at each
preset. Row 1: the charge structures with their bonds, without charges or unpaired electrons
(ChemDraw's tools place those, so they are measured, not ours read back). Rows 2-4: there is no
ChemDraw Lewis reference to copy (Open 17), so they are our Lewis drawing in ChemDraw's objects:
every atom labeled; shared pairs as dots (bonds kept but Visible="no") and as bond lines (lewis:
{bonds: lines}); formal-charge and oxidation-state views. Each column of two dots is a LonePair
symbol (shared pairs free, assigned and lone pairs bound to their atom), an odd electron an
Electron.

Phase 5 (--phase 5, style-spec.md §14; files in build/cdxml_gate/phase5/): chair_x1.0's templates
(as phase 1, with ChemDraw's front bonds) and render.py's CDXML output for m1_chair_x1.0. We
write each crossing's rear bond with the lower Z (cdxml_writer.z_order) and no CrossingBonds. By
hand in ChemDraw, besides the re-saves (CDXML and SVG): does each crossing show its gap on the
same bond as our SVG, and does moving an atom keep it? --diff reports, besides phase 2's items:
11. every crossing ChemDraw records (CrossingBonds) with the bond it draws in front (higher Z),
   against ours, by node positions.

Phase 6 (--phase 6, style-spec.md §15.1; files in build/cdxml_gate/phase6/): render.py's CDXML
output for the catalytic cycles (m6_suzuki_cycle_x1.0, m6_enamine_cycle_x1.0). Every arrow and
tail is a ChemDraw arc arrow (<arrow> with AngularSize, as arcs_x*); an equilibrium arrow is two
half-headed arcs, an entering tail a headless one (neither is in arcs_x*). By hand in ChemDraw,
besides the re-saves (CDXML and SVG): does each arc draw on our SVG's circle with the same head,
do the equilibrium halves point their barbs outward, are the entering tails plain arcs, and does
dragging an arc's end keep it an arc? --diff reports phase 2's items: the <step>s, and each
<arrow> and <graphic> (paired by Head3D / BoundingBox) with what ChemDraw rewrote.

Phase 7 (--phase 7, style-spec.md §17; files in build/cdxml_gate/phase7/): render.py's CDXML output
for the polymer examples (m7_*). Brackets as polymer_x1.0's: a ']' <graphic> with BracketUsage
MultipleGroup, its repeat count and subscript in objecttags, a '[', and a <bracketedgroup> with the
enclosed atoms and crossing bonds; bare chain ends as carbons, wavy ends as ExternalConnectionPoint
nodes, a random copolymer's slash as a <curve> in its fragment. By hand in ChemDraw, besides the
re-saves (CDXML and SVG): does each bracket pair show its subscript (n, m, x, 10, n−1) where our SVG
has it, does ChemDraw treat the pair as one bracketed group (select one bracket, move an atom inside),
is the 10 a repeat count (Analysis / formula), and is the wavy end drawn as ours? --diff reports
phase 2's items and the bracket objects (polymer_diff).

Phase 8 (--phase 8, style-spec.md §3.7; files in build/cdxml_gate/phase8/): render.py's CDXML output
for salts (m1_salts_x1.0, m2_salt_x1.0). A salt in a label is part of the node's label text: "NH2·HCl";
a Right formula label as drawn, "HCl·H2N" (ChemDraw doesn't reverse a label with a "·": round 1,
2026-12-01, showed a stored "NH2·HCl" unreversed); a Right nickname in CDXML order, "NMe2·TFA"
(shown TFA·Me2N). A salt after the structure is a free caption ("·HCl") beside the fragment. By hand
in ChemDraw, besides the re-saves (CDXML and SVG): do both glycine esters read HCl·H2N, does the
nickname NMe2·TFA keep its NMe2 fragment or turn Unspecified, and does Analysis give the free base's
formula? If a label comes back mangled, the
fallback is the plain label plus a free <t InterpretChemically="no"> (as charge digits). --diff
reports phase 2's items.

Phase 9 (--phase 9, style-spec.md §18; files in build/cdxml_gate/phase9/): render.py's CDXML output
for highlighting (m1_highlight_x1.0, m1_highlight_labels_x1.0, m3_highlight_x1.0). Each colour not in
the header's table is appended to <colortable> as r g b floats (6 significant digits), and cited by
its index, counting from 2 (highlight_x1.0). A coloured atom has color on its <n>, its <t>, every <s>
(the H's too: the whole atom, user decision 2026-12-02), its charge symbol or digit text and its dot
symbols; a coloured bond and a coloured <curve>, color after Z. By hand in ChemDraw, besides the
re-saves (CDXML and SVG): are the colours exactly ours (Okabe-Ito: vermillion 213 94 0, blue 0 114
178; ChemDraw may round or truncate the floats), are the charge signs, lone pairs, the circled
charge, the +3 text and the Lewis shared pair drawn in colour (ChemDraw itself leaves a coloured
atom's symbols black), and is the H of the coloured OH coloured? --diff reports phase 2's items and
the colour table and coloured objects (color_diff).
Phase 10 (--phase 10, style-spec.md §3.8; files in build/cdxml_gate/phase10/): retrosynthetic and
no-reaction arrows. arrows_retro_x1.0 itself (its arrows on ChemDraw's Head3D / Tail3D, as compare.py
draws them) and render.py's CDXML output for m2_retro_x1.0 and m2_retro_x0.6 (⇒ HeadSize 1200 / 600,
crossed and hashed no-reaction arrows HeadSize 1500 / 1000). A ⇒ is <graphic ArrowType="RetroSynthetic">
plus <arrow ArrowheadType="Angle" ArrowShaftSpacing>; a no-reaction arrow a forward one with NoGo="Cross"
or "Hash". By hand in ChemDraw, besides the re-saves (CDXML and SVG): is each ⇒ drawn as ours (two
shafts, the chevron at the tip, its size: open the Arrow palette to see which head it shows), is each
mark a cross or a hash on the arrow's middle, does each <step> keep its reactants and products (the ⇒
step reads target -> precursors), and do the conditions sit clear of the ⇒ shafts and of the marks?
--diff reports phase 2's items.
Phase 11 (--phase 11, style-spec.md §19.2; files in build/cdxml_gate/phase11/): render.py's CDXML output
for the transition states (m2_ts_sn2_x1.0, m2_ts_e2_x1.0) and a hydrogen bond (m1_hbond_x1.0). Partial bonds Display="Dash", a partial double
Order="1.5" Display2="Dash", the hydrogen bond Display="Dash" Display2="DottedHydrogen" inside the one
fragment (ts_x1.0 keeps it between two fragments in a <group>); δ and ‡ free <t>s at 7.5 pt; ']' and '['
LipSize-60 bracket <graphic>s, the ']' with a "bracketusage" objecttag, and a <bracketedgroup> with every node.
By hand in ChemDraw, besides the re-saves (CDXML and SVG): are the partial bonds dashed with ChemDraw's own
count, is the hydrogen bond dotted inside one fragment (or does ChemDraw split it into a group, warn, or
drop it), does the partial double stay solid + dashed, do the brackets move with the structure, and does
Analysis give anything for the TS (it shouldn't matter: the CDXML is for appearance)? --diff reports
phase 2's items, the TS bonds, the δ / ‡ texts and the bracket objects (ts_diff).
Phase 12 (--phase 12, style-spec.md §20.1; files in build/cdxml_gate/phase12/): render.py's CDXML output
for bracketed ions (m1_bracket_charge_x1.0, m1_bracket_lewis_x1.0, m2_bracket_x1.0). The brackets,
bracketusage objecttag and <bracketedgroup> as for a transition state; the charge at the ']' a free <t>
("+", "−", "2−", "2+") with InterpretChemically="no" at the digit size, a circled ±1 a free CirclePlus /
CircleMinus <graphic> with no <represent>; the hidden atom charges write no symbol, their nodes keep Charge.
By hand in ChemDraw, besides the re-saves (CDXML and SVG): does the free "+" / "−" text stay a text or
become an atom's charge, is the free ⊕ rebound to an atom (and that atom's charge changed), do the hidden
atoms keep their Charge (Analysis: [NH4]+ still NH4+), and does the bracketed group hold (the brackets move
with the structure)? --diff reports phase 2's items, the symbols and free texts (symbol_diff) and the
bracket objects (polymer_diff).

Phase 13 (--phase 13; files in build/cdxml_gate/phase13/): render.py's CDXML output for show_h
(m1_show_h_x1.0, m3_sn2_inversion_x1.0): an atom's implicit H's as H atoms (<n Element="1">), a
stereocenter's with its wedge or hash on the C-H bond (Display="WedgeBegin" / "WedgedHashBegin", narrow
end at the center); the center's NumHydrogens drops by the H's shown. The highlighted center's H coloured
(color on the H's <n>, <t>, <s>). By hand in ChemDraw, besides the re-saves (CDXML and SVG): does each
shown H stay an atom with its mark on the C-H bond (not folded into the carbon as an implicit H), does
Analysis give the formulas validate.py prints (C11H20O2, C8H16, C3H6O, C4H10O; C4H9Br, C4H10O), and does
Structure > Show Stereochemistry give (S)-2-bromobutane and (R)-2-butanol? --diff reports phase 2's
items, the curves and dots (mech_diff) and the colours (color_diff).

Phase 14 (--phase 14; files in build/cdxml_gate/phase14/): render.py's CDXML output for haptic complexes
and aromatic circles (m1_haptic_x1.0, m1_aromatic_x1.0, m6_tsuji_trost_cycle_x1.0; style-spec.md §21). Each
η bond is a NodeType="MultiAttachment" node (Attachments: the bound atoms' nodes) at the drawn line's start,
bonded to the metal (haptic_x1.0 itself uses a dummy carbon in its own fragment); a perspective ring's front
edge Display="Bold", its neighbours WedgeBegin; ring bonds under a circle or ellipse Order="1.5"; each circle
an Oval <graphic> OvalType="Circle", each ellipse OvalType=""; an η³ arc a headless arc <arrow>. An η line
behind its ring (Cp above Fe) has a lower Z than the ring's front bonds. By hand in ChemDraw, besides the
re-saves (CDXML and SVG): does each MultiAttachment survive (Analysis: ferrocene C10H10Fe, the cycle's
formulas as validate.py prints them), does it move the line's start (to the ring's centroid, the C=C's
midpoint), does the Cp line show behind the ring's front edge, and do the ovals and the arc stay where they
are? η² and η³ bonds are at the back of their fragment (round 2, 2026-12-12: the η² bond notched the C=C's
second line until sent to back). Does the η³ Pd⁺'s sign, at the upper right and nearer the allyl's terminus
than the Pd, stay the Pd's (Analysis: C39H35P2Pd+)? --diff reports phase 2's items and the Oval / MultiAttachment objects (haptic_diff).
Phase 15 (--phase 15; files in build/cdxml_gate/phase15/): render.py's CDXML output for coordination geometry
(m1_coordination_x1.0; style-spec.md §22): every metal's ligand bonds on coord_geom_x1.0's slots, each wedge
WedgeBegin and each hash WedgedHashBegin with B the metal (narrow there), as the reference; Ru(bpy)3 and the
Co complexes bracketed with their charge. By hand in ChemDraw, besides the re-saves (CDXML and SVG): do the
wedges and hashes keep their ends (narrow at the metal), does Analysis give each formula (Ru(bpy)3:
C30H24N6Ru2+), and does Clean Structure or a re-save move any ligand off its slot? --diff reports phase 2's
items and each metal bond's Display and narrow end (coord_diff).
Phase 16 (--phase 16; files in build/cdxml_gate/phase16/): render.py's CDXML output for interacting
cycles (m6_sonogashira_cycles_x1.0, m6_photoredox_cycles_x1.0; style-spec.md §15.4): each cycle's arcs and
tails as phase 6's, the meshed arcs touching (two arcs on circles that meet at one point), a <scheme> per
cycle, and Ru(bpy)3^2+'s charge a superscript run (<s face="64">, as §13.1's charges). By hand in ChemDraw,
besides the re-saves (CDXML and SVG): do the two touching arcs stay where they are, does ChemDraw rebuild a
<scheme> per cycle or one for both, and does "2+" stay a superscript after the subscript "3" (and *Ru's
asterisk plain)? --diff reports phase 2's items and every sub- and superscript run (script_diff).
Phase 17 (--phase 17, style-spec.md §14.3; files in build/cdxml_gate/phase17/): chair_2_x1.0's templates (as
phase 5) and render.py's CDXML output for m1_chair_2_x1.0: fused and spiro chairs (trans- and cis-decalin, a
spiro pentagon, a second chair on a spiro atom) and two boats, each crossing's rear bond with the lower Z as
phase 5. By hand in ChemDraw, besides the re-saves (CDXML and SVG): does each crossing (the decalins' and
the boat's front bow bond over its back base bond) show its gap on the same bond as our SVG? --diff reports
phase 2's items and the crossings as phase 5.
Phase 18 (--phase 18, style-spec.md §23; files in build/cdxml_gate/phase18/): bicyclic_x1.0's templates (as
phase 5) and render.py's CDXML output for m1_bicyclic_x1.0: the cages in perspective and flat, substituted
ones (cocaine, exo- and endo-norborneol, both camphors, DABCO, cineole), each crossing's rear bond with the
lower Z as phase 5, the flat norbornane's bridge as two wedges. By hand in ChemDraw, besides the re-saves
(CDXML and SVG): does each crossing show its gap on the same bond as our SVG (quinuclidine's rear bond under
the N: ChemDraw draws it through the N, our SVG stops it), and does Structure > Clean Up or the stereo
display keep the drawn exo / endo groups? --diff reports phase 2's items and the crossings as phase 5.
Phase 19 (--phase 19, style-spec.md §24; files in build/cdxml_gate/phase19/): render.py's CDXML output for
m1_atrop_x1.0 (atrop_x1.0's four biaryls, a BINOL phosphoric acid, a terphenyl with two axes) and the step
atrop_step_x1.0 (BINOL to its bis-triflate). Each half's marked ring edge Bold (Order 2 where the Kekulé form has
it), the bonds beside it WedgeBegin narrow away from it. By hand in ChemDraw, besides the re-saves (CDXML and
SVG): does ChemDraw keep the marks, and which axial stereo (AS) does it perceive on each axis atom (Show Stereochemistry):
M for Ra, P for Sa? The phosphoric acid's (its axis in a 7-ring) is the one RDKit can't check. --diff reports
phase 2's items and each axis atom's AS with the marked bonds per fragment.
Phase 20 (--phase 20, style-spec.md §17.2; files in build/cdxml_gate/phase20/): render.py's CDXML output for
m7_polymers_2_x1.0 (polymer_2_x1.0's nested PEG repeat, graft and crosslinked chains) and the step
polymer_2_step_x1.0. Round brackets (BracketType Round) for the inner repeats, the graft's across its branch
(horizontal BoundingBox); a nested <bracketedgroup> inside its parent's after the parent's attachments (the DTD's
order: ChemDraw's own file writes it before them); the graft's group on its own; the crosslinked chains one group
of four attachments. By hand in ChemDraw, besides the re-saves (CDXML and SVG): does ChemDraw draw the round
brackets as our SVG (arc, bulge, size), keep the nesting and the four-bracket group, and show each subscript (m on
the graft at its lower bracket's right end)? --diff reports phase 2's items and the bracket objects as phase 7, with
each group's nesting. Round 3 adds m7_crosslink_block_x1.0 (crosslinked block chains; the link's column one four-bracket
group, the other columns a group per chain: ChemDraw split round 3's four-bracket groups outside the link's column).
Phase 21 (--phase 21, style-spec.md §15.5, §15.6; files in build/cdxml_gate/phase21/): render.py's CDXML output
for m6_heck_precat_cycle_x1.0 (a precatalyst chain entering the cycle, a resting-state equilibrium leaving it at
150°), cycles_branch_x1.0 (branches on interacting cycles, one straight down), m7_raft_main_x1.0 (propagation
loops in a scheme) and loop_species_x1.0 / loop_cycle_x1.0 (a loop on a single species, counterclockwise, and on a
cycle's tail species). Branch arrows are straight <arrow>s at any angle (GraphicType Line), each with a <step> in
the cycle's <scheme>; loops are arc <arrow>s with AngularSize ±300 (the legacy <graphic> 360). By hand in
ChemDraw, besides the re-saves (CDXML and SVG): does ChemDraw keep the slanted arrows and their heads, and an arc
<arrow> past 270° (else loop.sweep falls back to 270), drawn as our SVG? --diff reports phase 2's items (arrows,
arcs, captions).
Phase 22 (--phase 22, style-spec.md §25; files in build/cdxml_gate/phase22/): render.py's CDXML output for
m1_long_bonds_x1.0 (Cu(NH3)4 stretched and not, the dppe chelate scaled whole, cymantrene's 1.5x legs, Zeise's
anion) and long_bonds_step_x1.0 (a forced 1.25 on a spectator in a curved-arrow step). The document's BondLength
is unchanged; a stretched bond is only longer coordinates. By hand in ChemDraw, besides the re-saves (CDXML and
SVG): are the long bonds kept on open (not snapped back to BondLength), and do the hashes on the stretched Mn-CO
leg match our count? Moving a stretched ligand, does ChemDraw keep its length? --diff reports phase 2's items.
Phase 23 (--phase 23, style-spec.md §3 notes, §15; files in build/cdxml_gate/phase23/): render.py's CDXML output
for the 1.1 text items: m6_heck_precat_cycle_x1.0 (a cycle step label on two lines: one centered <t> with
LineStarts), m1_captions_x1.0 (numbers without steps, captions under them: one line Left, two lines one centered
<t> or a <t> per line with a subscript), m3_radical_chain_x1.0 (row labels, Left <t>s, beside curved arrows) and
captions_scheme_x1.0 (a scheme's captions with and without numbers, a two-line row label with bold runs, bold in
conditions). Round 1 (re-saves in phase23_1/): all kept, bold too, but ChemDraw's LineHeight "auto" set the
two-line blocks 10.46 and 10.54 apart (ours 10.05), so a multi-line <t> now carries our pitch as LineHeight;
round 2 adds m2_wrap_conditions_x1.0 (wrapped conditions, the third such <t>) and checks ChemDraw keeps the
pinned pitch: it does, in whole points (10.05 saved and drawn as 10). By hand in ChemDraw, besides the
re-saves (CDXML and SVG): are the bold runs inside regular text kept bold, the centered multi-line captions
and labels centered on their lines as in our SVG, and the row labels left of their rows?
--diff reports phase 2's items (captions).
Phase 24 (--phase 24, style-spec.md §22 "η groups on slots"; files in build/cdxml_gate/phase24/): render.py's
CDXML output for coordination with haptic (backlog C17): m1_coordination_x1.0 (Zeise's anion bracketed, the C=C
on the right square-planar slot; (η²-C2H4)Fe(CO)4, the C=C on the equatorial left slot, its CO bonds 1.25x) and
coordination_haptic_step_x1.0 / coordination_haptic_cycle_x1.0 ([PtCl4]2- to Zeise's anion; the Pd pair in a
cycle). The η line is phase 14's (a <b> to the C=C's midpoint node), the metal bonds phase 15's. By hand in
ChemDraw, besides the re-saves (CDXML and SVG): does the C=C keep its second line on the side away from the
metal (stage 3's DoublePosition), the η line reach the metal, and the wedge and hash on Fe stay narrow there?
--diff reports phase 2's items, the metal bonds (coord_diff) and the η bonds (haptic_diff).
Usage: uv run python scripts/cdxml_gate.py [--phase N]          # write the gate files
       uv run python scripts/cdxml_gate.py --lewis-draft        # the Lewis reference draft
       uv run python scripts/cdxml_gate.py [--phase N] --diff   # after the ChemDraw re-saves
"""

from __future__ import annotations

import argparse
import collections
import sys
from pathlib import Path

from lxml import etree

sys.path.insert(0, str(Path(__file__).resolve().parent))
import measure_refs as mr  # noqa: E402
from compare import preset_for, reference_cdx_scheme, render_reference  # noqa: E402

from chem_svg_cdxml.cdxml_writer import to_cdxml  # noqa: E402
from chem_svg_cdxml.figure import spec_cdxml  # noqa: E402
from chem_svg_cdxml.draw_mol import Drawer  # noqa: E402
from chem_svg_cdxml.geometry import add, dot, length, sub, unit  # noqa: E402
from chem_svg_cdxml.layout import build_scheme  # noqa: E402
from chem_svg_cdxml.spec import load_spec  # noqa: E402
from chem_svg_cdxml.svg_writer import to_svg  # noqa: E402

OUT = mr.REPO / "build" / "cdxml_gate"
RESAVES = mr.REPO / "reference_renders" / "resaves"
REFS = ["labels_x1.0", "m1_set_x1.0", "m1_set_x0.6", "stereo_x1.0", "double_bonds_x1.0", "clearance_x1.0"]
SPECS = ["examples/m1/m1_smiles_x1.0.yaml"]
PHASE2_REFS = ["scheme_basic_x1.0", "scheme_multi_x1.0", "equilibrium_x1.0"]
PHASE2_SPECS = ["examples/m2/m2_scheme_basic_x1.0.yaml", "examples/m2/m2_stages3_x1.0.yaml",
                "examples/m2/m2_equilibrium_x1.0.yaml", "examples/m2/m2_suzuki_x1.0.yaml"]
PHASE3_REFS = ["mech_basic_x1.0", "mech_basic_x0.6"]
PHASE3_SPECS = ["examples/m3/m3_sn2_x1.0.yaml", "examples/m3/m3_radical_initiation_x1.0.yaml",
                "examples/m3/m3_radical_propagation_x1.0.yaml", "examples/m3/m3_carbonyl_addition_x1.0.yaml"]
PHASE4A_REFS = ["abbrev_x1.0", "resonance_x1.0", "scheme_wrap_x1.0"]
PHASE4A_SPECS = ["examples/m1/m1_abbrev_x1.0.yaml", "examples/m4/m4_resonance_x1.0.yaml", "examples/m4/m4_wrap_x1.0.yaml",
                 "examples/m4/m4_nitration_x1.0.yaml", "examples/m2/m2_sequence_x1.0.yaml"]
PHASE4C_REFS = ["abbrev_2_x1.0", "ligands_x1.0"]
PHASE4C_SPECS = ["examples/m1/m1_abbrev2_x1.0.yaml", "examples/m1/m1_free_anions_x1.0.yaml",
                 # 2026-12-16: a neutral free label (PPh3, PCy3)
                 "examples/m1/m1_free_ligands_x1.0.yaml"]
PHASE4B_SPECS = ["examples/m1/m1_charges_x1.0.yaml", "examples/m1/m1_lewis_x1.0.yaml", "examples/m1/m1_lewis_lines_x1.0.yaml",
                 "examples/m1/m1_lewis_assigned_x1.0.yaml",
                 # round 2 (2026-12-01): VSEPR shapes, diagonal LonePairs, 5- and 6-coordinate nodes
                 "examples/m1/m1_lewis_geometry_x1.0.yaml", "examples/m1/m1_lewis_geometry_lines_x1.0.yaml",
                 # Phase C3 (2026-12-02): hypervalent halogens (ClF3, BrF5, IF7, ICl4-)
                 "examples/m1/m1_lewis_interhalogens_x1.0.yaml"]
PHASE5_REFS = ["chair_x1.0"]
PHASE5_SPECS = ["examples/m1/m1_chair_x1.0.yaml"]
PHASE6_SPECS = ["examples/m6/m6_suzuki_cycle_x1.0.yaml", "examples/m6/m6_enamine_cycle_x1.0.yaml"]
PHASE7_SPECS = ["examples/m7/m7_polymers_x1.0.yaml", "examples/m7/m7_chain_end_x1.0.yaml",
                "examples/m7/m7_scheme_x1.0.yaml", "examples/m7/m7_propagation_x1.0.yaml"]
PHASE8_SPECS = ["examples/m1/m1_salts_x1.0.yaml", "examples/m2/m2_salt_x1.0.yaml"]
PHASE9_SPECS = ["examples/m1/m1_highlight_x1.0.yaml", "examples/m1/m1_highlight_labels_x1.0.yaml",
                "examples/m3/m3_highlight_x1.0.yaml"]
PHASE10_REFS = ["arrows_retro_x1.0"]
PHASE10_SPECS = ["examples/m2/m2_retro_x1.0.yaml", "examples/m2/m2_retro_x0.6.yaml"]
PHASE11_SPECS = ["examples/m2/m2_ts_sn2_x1.0.yaml", "examples/m2/m2_ts_e2_x1.0.yaml", "examples/m1/m1_hbond_x1.0.yaml"]
PHASE12_SPECS = ["examples/m1/m1_bracket_charge_x1.0.yaml", "examples/m1/m1_bracket_lewis_x1.0.yaml",
                 "examples/m2/m2_bracket_x1.0.yaml"]
PHASE13_SPECS = ["examples/m1/m1_show_h_x1.0.yaml", "examples/m3/m3_sn2_inversion_x1.0.yaml"]
PHASE14_SPECS = ["examples/m1/m1_haptic_x1.0.yaml", "examples/m1/m1_aromatic_x1.0.yaml",
                 "examples/m6/m6_tsuji_trost_cycle_x1.0.yaml"]
PHASE15_SPECS = ["examples/m1/m1_coordination_x1.0.yaml"]
PHASE16_SPECS = ["examples/m6/m6_sonogashira_cycles_x1.0.yaml", "examples/m6/m6_photoredox_cycles_x1.0.yaml"]
PHASE17_REFS = ["chair_2_x1.0"]
PHASE17_SPECS = ["examples/m1/m1_chair_2_x1.0.yaml"]
PHASE18_REFS = ["bicyclic_x1.0"]
PHASE18_SPECS = ["examples/m1/m1_bicyclic_x1.0.yaml"]
PHASE19_SPECS = ["examples/m1/m1_atrop_x1.0.yaml", "tests/specs/atrop_step_x1.0.yaml"]
PHASE20_SPECS = ["examples/m7/m7_polymers_2_x1.0.yaml", "tests/specs/polymer_2_step_x1.0.yaml",
                 "examples/m7/m7_crosslink_block_x1.0.yaml"]
PHASE21_SPECS = ["examples/m6/m6_heck_precat_cycle_x1.0.yaml", "tests/specs/cycles_branch_x1.0.yaml",
                 "examples/m7/m7_raft_main_x1.0.yaml", "tests/specs/loop_species_x1.0.yaml",
                 "tests/specs/loop_cycle_x1.0.yaml"]
PHASE22_SPECS = ["examples/m1/m1_long_bonds_x1.0.yaml", "tests/specs/long_bonds_step_x1.0.yaml"]
PHASE23_SPECS = ["examples/m6/m6_heck_precat_cycle_x1.0.yaml", "examples/m1/m1_captions_x1.0.yaml",
                 "examples/m3/m3_radical_chain_x1.0.yaml", "tests/specs/captions_scheme_x1.0.yaml",
                 "examples/m2/m2_wrap_conditions_x1.0.yaml"]
PHASE24_SPECS = ["examples/m1/m1_coordination_x1.0.yaml", "tests/specs/coordination_haptic_step_x1.0.yaml",
                 "tests/specs/coordination_haptic_cycle_x1.0.yaml"]
PHASES = {"24": ([], PHASE24_SPECS), "23": ([], PHASE23_SPECS), "22": ([], PHASE22_SPECS), "21": ([], PHASE21_SPECS), "20": ([], PHASE20_SPECS), "19": ([], PHASE19_SPECS), "18": (PHASE18_REFS, PHASE18_SPECS), "17": (PHASE17_REFS, PHASE17_SPECS), "16": ([], PHASE16_SPECS), "15": ([], PHASE15_SPECS), "14": ([], PHASE14_SPECS), "13": ([], PHASE13_SPECS), "12": ([], PHASE12_SPECS), "11": ([], PHASE11_SPECS), "10": (PHASE10_REFS, PHASE10_SPECS), "9": ([], PHASE9_SPECS), "8": ([], PHASE8_SPECS), "7": ([], PHASE7_SPECS), "2": (PHASE2_REFS, PHASE2_SPECS), "3": (PHASE3_REFS, PHASE3_SPECS), "4a": (PHASE4A_REFS, PHASE4A_SPECS),
          "4c": (PHASE4C_REFS, PHASE4C_SPECS), "4b": ([], PHASE4B_SPECS), "5": (PHASE5_REFS, PHASE5_SPECS), "6": ([], PHASE6_SPECS)}
PAIR_TOL = 0.05  # pt: node positions should survive a re-save unchanged
NUM_TOL = 0.005
PARSER = etree.XMLParser(load_dtd=False, no_network=True, remove_blank_text=True)


def out_dir(phase: str) -> Path:
    return OUT if phase == "1" else OUT / f"phase{phase}"


def resaved_dir(phase: str) -> Path:
    """ChemDraw's re-saves of a phase's files (by hand; local only, never in build/)."""
    return RESAVES / f"phase{phase}"


def species_reference(ref: str) -> str:
    """An M1 reference's templates exported at ChemDraw's CDXML coordinates."""
    r = render_reference(ref)
    off = (-r.ref.offset[0], -r.ref.offset[1])  # templates hold its SVG frame: back to CDXML's
    return to_cdxml([(m, Drawer(m, r.preset), off) for m in r.molecules], r.preset.name, f"{ref}.cdxml",
                    warn=lambda m: None)


# Phase 4c label variants (user review 2026-11-03: ChemDraw showed our right-justified pinB as
# Bnip and our left-justified IPr as PrI). One drawing (Bpin, IPr on Pd, P(o-tol)3 on Pd, each
# with its bond to the right) per row, each row one candidate CDXML form of the three labels:
#   A  ours now: Bpin / P(o-tol)3 a Fragment with its inner fragment, Right, the displayed text
#      (pinB, (o-tol)3P); IPr Unspecified, Left, p at the drawn start
#   B  A plus ChemDraw's Warning="ChemDraw can't interpret this label." on each node; IPr Right,
#      stored PrI (ChemDraw reverses I + Pr back to IPr?)
#   C  ChemDraw's own form of a label it can't read: Unspecified + Warning, no inner fragment
#      (no chemistry), Right, the displayed text; IPr the same with IPr
#   D  Fragment with its inner fragment, Right, the key (Bpin, P(o-tol)3); IPr Left without NeedsClean
VARIANT_SPEC = {"preset": "acs1996", "labels": {1: "IPr"}, "species": {
    "bpin": {"smiles": "CC1(C)OB(OC1(C)C)c1ccccc1", "abbreviate": ["Bpin"]},
    "ipr": {"smiles": "[*:1][Pd](Cl)(Cl)Cl"},
    "tol": {"smiles": "Cc1ccccc1P(c1ccccc1C)(c1ccccc1C)[Pd](Cl)(Cl)Cl", "abbreviate": ["P(o-tol)3"]}}}
VARIANT_ROWS = ["A: ours now", "B: + Warning; IPr stored PrI", "C: Unspecified, no fragment",
                "D: key text; IPr no NeedsClean"]
VARIANT_PITCH = 70.0
WARNING = "ChemDraw can't interpret this label."
_ID_ATTRS = ("id", "B", "E", "Z", "BondOrdering", "ConnectionOrder", "BondCircularOrdering", "object")


def _set_text(t, markup: str) -> None:
    from chem_svg_cdxml.cdxml_writer import label_runs
    s0 = t.find("s")
    attrs = dict(s0.attrib)
    for s in list(t):
        t.remove(s)
    for face, run in label_runs(markup, "96"):
        etree.SubElement(t, "s", {**attrs, "face": face}).text = run


def _right(t) -> None:
    """Right-justified with p just right of the text box (ChemDraw's dppf: p.x = box right + 0.17)."""
    box = [float(v) for v in t.get("BoundingBox").split()]
    y = t.get("p").split()[1]
    t.set("p", f"{box[2] + 0.17:.2f} {y}")
    for k in ("LabelJustification", "Justification", "LabelAlignment"):
        t.set(k, "Right")


def _variant(row: int, n, t, key: str) -> None:
    if key == "IPr":
        if row == 1:
            _right(t)
            _set_text(t, "PrI")
        elif row == 2:
            _right(t)
            n.set("Warning", WARNING)
        elif row == 3:
            n.attrib.pop("NeedsClean", None)
        return
    if row in (1, 2):
        n.set("Warning", WARNING)
    if row == 2:
        n.set("NodeType", "Unspecified")
        for f in n.findall("fragment"):
            n.remove(f)
    if row == 3:
        _set_text(t, {"Bpin": "Bpin", "P(o-tol)3": "P(*o*-tol)3"}[key])


def label_variants(out: Path) -> Path:
    return _variant_file(out, "label_variants_x1.0", VARIANT_SPEC, VARIANT_ROWS,
                         {"pinB": "Bpin", "(o-tol)3P": "P(o-tol)3", "IPr": "IPr"}, _variant, VARIANT_PITCH)


def _variant_file(out: Path, name: str, spec: dict, rows: list[str], keys: dict[str, str], variant,
                  pitch: float) -> Path:
    """`spec`'s export copied once per row, each copy's labels (stored text in `keys`) changed by
    variant(row, node, t, key), with the row's caption above it."""
    import os
    import tempfile

    import yaml
    with tempfile.TemporaryDirectory(dir=os.environ.get("TMPDIR")) as d:
        p = Path(d) / f"{name}.yaml"
        p.write_text(yaml.safe_dump(spec))
        root = etree.fromstring(spec_cdxml(p, warn=lambda m: None).encode(), PARSER)
    page = root.find("page")
    base = [c for c in page if c.tag == "fragment"]
    font = next(s.get("font") for s in root.iter("s"))
    for c in base:
        page.remove(c)
    for row, caption in enumerate(rows):
        dy = 14.0 + row * pitch
        off = 100000 * (row + 1)
        cap = etree.SubElement(page, "t", {"id": str(off - 1), "p": f"2.00 {dy - 4:.2f}"})
        etree.SubElement(cap, "s", {"font": font, "size": "10", "color": "0", "face": "0"}).text = caption
        for frag in base:
            c = etree.fromstring(etree.tostring(frag), PARSER)
            for e in c.iter():
                for a in _ID_ATTRS:
                    if e.get(a):
                        e.set(a, " ".join(str(int(v) + off) for v in e.get(a).split()))
                if e.get("p"):
                    x, y = (float(v) for v in e.get("p").split())
                    e.set("p", f"{x:.2f} {y + dy:.2f}")
                if e.get("BoundingBox"):
                    b = [float(v) for v in e.get("BoundingBox").split()]
                    e.set("BoundingBox", f"{b[0]:.2f} {b[1] + dy:.2f} {b[2]:.2f} {b[3] + dy:.2f}")
            for n in c.findall("n"):
                t = n.find("t")
                text = "".join(t.itertext()).strip() if t is not None else ""
                if text in keys:
                    variant(row, n, t, keys[text])
            page.append(c)
    root.attrib.pop("BoundingBox", None)
    path = out / f"{name}.cdxml"
    path.write_text('<?xml version="1.0" encoding="UTF-8"?>\n'
                    '<!DOCTYPE CDXML SYSTEM "https://static.chemistry.revvitycloud.com/cdxml/CDXML.dtd">\n'
                    + etree.tostring(root, encoding="unicode", pretty_print=True))
    return path


def write(phase: str = "1") -> list[Path]:
    out = out_dir(phase)
    out.mkdir(parents=True, exist_ok=True)
    resaved_dir(phase).mkdir(parents=True, exist_ok=True)
    if phase in PHASES:
        refs, specs = PHASES[phase]
        paths = []
        for ref in refs:
            paths.append(out / f"{ref}.cdxml")
            paths[-1].write_text(species_reference(ref) if ref.startswith(("abbrev_", "ligands_", "chair_", "bicyclic_")) else
                                 to_cdxml(reference_cdx_scheme(ref), preset_for(ref), f"{ref}.cdxml", warn=lambda m: None))
        for s in specs:
            paths.append(out / f"{Path(s).stem}.cdxml")
            paths[-1].write_text(spec_cdxml(mr.REPO / s, warn=lambda m: None))
        if phase == "4c":
            paths.append(label_variants(out))
        return paths
    paths = []
    for ref in REFS:
        paths.append(OUT / f"{ref}.cdxml")
        paths[-1].write_text(species_reference(ref))
    for s in SPECS:
        paths.append(OUT / f"{Path(s).stem}.cdxml")
        paths[-1].write_text(spec_cdxml(mr.REPO / s))
    return paths


LEWIS_SHARED = {"methanol": "CO", "co2": "O=C=O", "nitrate": "[O-][N+](=O)[O-]", "hcn": "C#N",
                "ccl4": "ClC(Cl)(Cl)Cl"}
LEWIS_ASSIGNED = {"co2_formal": ("O=C=O", "formal_charge"), "hcn_formal": ("C#N", "formal_charge"),
                  "methanol_ox": ("CO", "oxidation_state"), "water_ox": ("O", "oxidation_state")}
# the charge items, each written without its charge and radicals: the user places them with
# ChemDraw's tools (circled signs, 2+ / 2-, a "+3" text, two unpaired electrons)
DRAFT_CHARGES = {"nitromethane": "C[N+](=O)[O-]", "isopropyl": "C[CH+]C",
                 "enolate": "C=C[O-:1]", "iron_ii": "[Fe+2]", "oxide": "[O-2]", "iron_iii": "[Fe]",
                 "methylene": "[CH2]"}
LEWIS_ROW_GAP = 20.0  # draft layout only, not a style value
LEWIS_PRESETS = {"x1.0": "acs1996", "x0.8": "acs1996_x0.8", "x0.6": "acs1996_x0.6"}


def lewis_draft(out: Path = OUT / "lewis_draft") -> list[Path]:
    """The charges_lewis draft files (module docstring), one per preset. Never overwrites: the
    user saved the reference over the first draft (2026-10-28)."""
    from chem_svg_cdxml.placed import m1_placed
    (out / "specs").mkdir(parents=True, exist_ok=True)
    rows_species = (
        ("charges", {k: f'smiles: "{v}"' + (", show_lone_pairs: [1]" if ":1]" in v else "")
                     for k, v in DRAFT_CHARGES.items()}),
        ("shared", {k: f'smiles: "{v}", lewis: {{geometry: lattice}}' for k, v in LEWIS_SHARED.items()}),
        ("lines", {k: f'smiles: "{v}", lewis: {{bonds: lines, geometry: lattice}}' for k, v in LEWIS_SHARED.items()}),
        ("assigned", {k: f'smiles: "{v}", lewis: {{electrons: {m}, geometry: lattice}}' for k, (v, m) in LEWIS_ASSIGNED.items()}))
    paths = []
    for scale, preset in LEWIS_PRESETS.items():
        species, charges, y = [], [], 0.0
        for row, items in rows_species:
            spec = out / "specs" / f"{row}_{scale}.yaml"
            spec.write_text(f"preset: {preset}\nspecies:\n" + "".join(f"  {k}: {{{v}}}\n" for k, v in items.items()))
            placed = m1_placed(load_spec(spec), spec.parent)
            boxes = [p.group.bbox() for p in placed]
            top, bottom = min(b[1] for b in boxes), max(b[3] for b in boxes)
            off = (LEWIS_ROW_GAP - min(b[0] for b in boxes), y + LEWIS_ROW_GAP - top)
            for p in placed:
                if row == "charges":
                    charges.append(len(species))
                species.append((p.mol, p.drawer, add(p.offset, off)))
            y += LEWIS_ROW_GAP + bottom - top
        root = etree.fromstring(to_cdxml(species, preset, f"charges_lewis_draft_{scale}.cdxml", warn=lambda m: None).encode())
        frags = root.find("page").findall("fragment")
        for i in charges:  # left for the user: charges and unpaired electrons
            for n in frags[i].findall("n"):
                n.attrib.pop("Charge", None)
                n.attrib.pop("Radical", None)
            for g in frags[i].findall("graphic"):
                if g.get("SymbolType") in ("Plus", "Minus", "Electron"):
                    frags[i].remove(g)
        paths.append(out / f"charges_lewis_draft_{scale}.cdxml")
        if paths[-1].exists():
            raise SystemExit(f"{paths[-1].relative_to(mr.REPO)} exists; not overwritten")
        paths[-1].write_bytes(etree.tostring(root.getroottree(), xml_declaration=True, encoding="UTF-8",
                                             doctype=root.getroottree().docinfo.doctype, pretty_print=True))
    return paths


# --------------------------------------------------------------------------- attribute diff


def _floats(v: str | None):
    try:
        return [float(x) for x in v.split()] if v else None
    except ValueError:
        return None


class Changes:
    """(where, attribute) -> counts of added / removed / changed, and the largest numeric change."""

    def __init__(self):
        self.counts = collections.defaultdict(collections.Counter)
        self.delta = collections.defaultdict(float)
        self.examples = {}

    def compare(self, where: str, ours, theirs, skip=()) -> None:
        for k in sorted(set(ours.attrib) | set(theirs.attrib)):
            if k in skip:
                continue
            a, b = ours.get(k), theirs.get(k)
            if a == b:
                continue
            fa, fb = _floats(a), _floats(b)
            if fa and fb and len(fa) == len(fb):
                d = max(abs(x - y) for x, y in zip(fa, fb))
                if d <= NUM_TOL:
                    continue
                self.delta[(where, k)] = max(self.delta[(where, k)], d)
            kind = "added" if a is None else "removed" if b is None else "changed"
            self.counts[(where, k)][kind] += 1
            self.examples.setdefault((where, k), f"ours {a!r} -> ChemDraw {b!r}")

    def report(self) -> list[str]:
        out = []
        for key in sorted(self.counts):
            c = self.counts[key]
            d = f", max |delta| {self.delta[key]:.3f}" if key in self.delta else ""
            out.append(f"  {key[0]:9} {key[1]:20} " + ", ".join(f"{n} {k}" for k, n in sorted(c.items()))
                       + f"{d}" + (f"  (e.g. {self.examples[key]})" if key in self.examples else ""))
        return out or ["  no attribute changes"]


def _top_nodes(root):
    return [n for f in root.iter("fragment") if f.getparent().tag == "page" for n in f.findall("n")]


def _p(el):
    return tuple(_floats(el.get("p"))[:2])


_XY_PAIRS = ("p", "BoundingBox", "CurvePoints")  # x y [x y ...]
_XYZ = ("Center3D", "MajorAxisEnd3D", "MinorAxisEnd3D", "Head3D", "Tail3D")  # x y z


def canvas_shift(ours_root, theirs_root) -> tuple[float, float]:
    """The translation from our file to the re-save, when the layout moved as a whole since it was saved.

    A render that changed only its canvas (the exact ink box, 2026-12-03: mechanisms moved by up to
    ~20 pt) moves every object by one offset; the re-saves keep the old positions. Every node pair's
    offset under 30 pt votes in a 0.01 pt bin, counted with its neighbours (both files round to 0.01).
    When the best bin holds two thirds of our nodes, the mean offset there, else (0, 0).
    """
    on, tn = _top_nodes(ours_root), _top_nodes(theirs_root)
    bins = collections.defaultdict(list)
    for o in on:
        for t in tn:
            d = sub(_p(t), _p(o))
            if length(d) < 30.0:
                bins[(round(d[0] * 100), round(d[1] * 100))].append(d)

    def near(k):
        return [d for i in (-1, 0, 1) for j in (-1, 0, 1) for d in bins.get((k[0] + i, k[1] + j), ())]

    best = max((near(k) for k in bins), key=len, default=[])
    if not on or len(best) < 2 * len(on) / 3:
        return (0.0, 0.0)
    shift = (sum(e[0] for e in best) / len(best), sum(e[1] for e in best) / len(best))
    return (0.0, 0.0) if length(shift) < 0.01 else shift


def shift_root(root, shift: tuple[float, float]) -> None:
    """Translate every coordinate attribute of a CDXML tree in place."""
    dx, dy = shift

    def fmt(vals):
        # as the writer formats (2 decimals) when the shifted value allows it, so string comparisons hold
        return " ".join(f"{v:.2f}" if abs(v - round(v, 2)) < 1e-6 else f"{v:.4f}" for v in vals)

    for el in root.iter():
        for key in _XY_PAIRS:
            v = _floats(el.get(key))
            if v and len(v) % 2 == 0:
                el.set(key, fmt(x + (dy if i % 2 else dx) for i, x in enumerate(v)))
        for key in _XYZ:
            v = _floats(el.get(key))
            if v and len(v) == 3:  # z as written
                el.set(key, f"{fmt((v[0] + dx, v[1] + dy))} {el.get(key).split()[2]}")


def attribute_diff(ours_root, theirs_root) -> list[str]:
    ch, lines = Changes(), []
    ch.compare("CDXML", ours_root, theirs_root, skip=("Name",))
    on, tn = _top_nodes(ours_root), _top_nodes(theirs_root)
    pair = {}
    for o in on:
        m = [t for t in tn if length(sub(_p(t), _p(o))) < PAIR_TOL]
        if len(m) == 1:
            pair[o.get("id")] = m[0]
        else:
            lines.append(f"  node {o.get('id')} at {_p(o)}: {len(m)} nodes in the re-save (moved?)")
    lines.append(f"  nodes: {len(on)} ours, {len(tn)} re-saved, {len(pair)} paired")
    for o in on:
        t = pair.get(o.get("id"))
        if t is None:
            continue
        el = o.get("Element", "6")
        ch.compare(f"n[{el}]", o, t, skip=("id", "Z"))
        ot, tt = o.find("t"), t.find("t")
        if (ot is None) != (tt is None):
            ch.counts[(f"n[{el}]", "<t>")]["added" if ot is None else "removed"] += 1
        elif ot is not None:
            ch.compare("t", ot, tt)
            os_, ts_ = ot.findall("s"), tt.findall("s")
            if [s.text for s in os_] != [s.text for s in ts_]:
                ch.counts[("s", "text")]["changed"] += 1
                ch.examples.setdefault(("s", "text"), f"ours {[s.text for s in os_]} -> {[s.text for s in ts_]}")
            for a, b in zip(os_, ts_):
                ch.compare("s", a, b)
    tid = {t.get("id"): o_id for o_id, t in pair.items()}
    tb = {frozenset((tid.get(b.get("B")), tid.get(b.get("E")))): b for b in theirs_root.iter("b")}
    for b in ours_root.iter("b"):
        if b.getparent().getparent().tag == "n":
            continue  # a nickname's inner bond: nickname_diff
        t = tb.get(frozenset((b.get("B"), b.get("E"))))
        if t is None:
            # a wedge whose ends ChemDraw swapped (WedgeEnd) shows up here
            ch.counts[("b", "<b> unpaired")]["removed"] += 1
            ch.examples.setdefault(("b", "<b> unpaired"), f"ours B={b.get('B')} E={b.get('E')}")
            continue
        ch.compare("b", b, t, skip=("id", "Z", "B", "E"))
        if t.get("B") != pair[b.get("B")].get("id"):
            ch.counts[("b", "B/E swapped")]["changed"] += 1
    tg = {}
    for g in theirs_root.iter("graphic"):
        if g.get("SymbolType") in DOTS:
            continue
        r = g.find("represent")
        tg[tid.get(r.get("object")) if r is not None else None] = g
    for g in ours_root.iter("graphic"):
        if g.find("represent") is None or g.get("SymbolType") in DOTS:
            continue  # an arrow's legacy <graphic>, ovals: scheme_diff / symbol_diff; dots: mech_diff
        t = tg.get(g.find("represent").get("object"))
        if t is None:
            ch.counts[("graphic", "<graphic>")]["removed"] += 1
            ch.examples.setdefault(("graphic", "<graphic>"), f"{g.get('SymbolType')} on node {g.find('represent').get('object')}")
            continue
        ch.compare("graphic", g, t, skip=("id", "Z"))
    of = [f for f in ours_root.iter("fragment") if f.getparent().tag == "page"]
    tf = {f: f for f in theirs_root.iter("fragment") if f.getparent().tag == "page"}
    for f in of:
        n = pair.get(f.find("n").get("id"))
        if n is not None and n.getparent() in tf:
            ch.compare("fragment", f, n.getparent(), skip=("id", "Z"))
    extra = collections.Counter(el.tag for el in theirs_root.find("page").iter()
                                if el.tag not in ("page", "fragment", "n", "t", "s", "b", "graphic", "represent")
                                and el.tag not in [x.tag for x in ours_root.find("page").iter()])
    if extra:
        lines.append(f"  new elements in the re-save: {dict(extra)}")
    return lines + ch.report()


# --------------------------------------------------------------------------- phase 4a: nicknames


def nickname_diff(ours_root, theirs_root) -> list[str]:
    """What ChemDraw's re-save did to the nickname nodes (module docstring, item 8): each of ours
    paired by p; NodeType and IsNickname kept, its inner fragment's atoms (by Element and
    position) and bonds, and the largest inner atom move."""
    lines, ch = [], Changes()
    theirs = [n for n in _top_nodes(theirs_root)]
    worst, kept = 0.0, 0
    ours = [n for n in _top_nodes(ours_root) if n.find("fragment") is not None]
    for o in ours:
        m = [t for t in theirs if length(sub(_p(t), _p(o))) < PAIR_TOL]
        if len(m) != 1:
            lines.append(f"  nickname {_text(o.find('t'))} at {_p(o)}: {len(m)} nodes in the re-save")
            continue
        t = m[0]
        key = f"nickname[{o.get('NodeType')}]"
        for attr in ("NodeType", "Element", "NeedsClean"):
            if o.get(attr) != t.get(attr):
                ch.counts[(key, attr)]["changed"] += 1
                ch.examples.setdefault((key, attr), f"{_text(o.find('t'))}: {o.get(attr)} -> {t.get(attr)}")
        if (o.find("t") is None) == (t.find("t") is None) and o.find("t").get("IsNickname") != t.find("t").get("IsNickname"):
            ch.counts[(key, "IsNickname")]["changed"] += 1
        fi, ti = o.find("fragment"), t.find("fragment")
        if ti is None:
            ch.counts[(key, "inner <fragment>")]["removed"] += 1
            continue
        on_, tn_ = fi.findall("n"), ti.findall("n")
        if sorted(n.get("Element", "6") for n in on_) != sorted(n.get("Element", "6") for n in tn_) or \
                len(fi.findall("b")) != len(ti.findall("b")):
            ch.counts[(key, "inner atoms or bonds")]["changed"] += 1
            ch.examples.setdefault((key, "inner atoms or bonds"), _text(o.find("t")))
            continue
        kept += 1
        for n in on_:
            worst = max(worst, min(length(sub(_p(n), _p(x))) for x in tn_ if x.get("Element", "6") == n.get("Element", "6")))
    lines.append(f"  nicknames: {len(ours)} ours, {kept} with the same inner atoms and bonds; "
                 f"largest inner atom move {worst:.3f}")
    return lines + ch.report()


def label_kind_diff(ours_root, theirs_root) -> list[str]:
    """Item 12: each of our nodes with two or more ExternalConnectionPoints (ring NTs) or none and
    NodeType Unspecified (text labels), paired by p: what the re-save kept."""
    lines = []
    theirs = list(_top_nodes(theirs_root))
    for o in _top_nodes(ours_root):
        t_el = o.find("t")
        if t_el is None or o.get("NodeType") is None:
            continue
        frag = o.find("fragment")
        ecps = [] if frag is None else [m for m in frag.findall("n") if m.get("NodeType") == "ExternalConnectionPoint"]
        if not (len(ecps) > 1 or (frag is None and o.get("NodeType") == "Unspecified")):
            continue
        m = [t for t in theirs if length(sub(_p(t), _p(o))) < PAIR_TOL]
        name = _text(t_el)
        if len(m) != 1:
            lines.append(f"  {name} at {_p(o)}: {len(m)} nodes in the re-save")
            continue
        t = m[0]
        tf = t.find("fragment")
        t_ecps = [] if tf is None else [x for x in tf.findall("n") if x.get("NodeType") == "ExternalConnectionPoint"]
        faces = lambda n: [(x.text, x.get("face")) for x in n.find("t").iter("s")]  # noqa: E731
        lines.append(f"  {name}: NodeType {o.get('NodeType')} -> {t.get('NodeType')}; inner fragment "
                     f"{'none' if frag is None else len(frag.findall('n'))} -> {'none' if tf is None else len(tf.findall('n'))}; "
                     f"ECPs {len(ecps)} -> {len(t_ecps)}; BondOrdering {'kept' if bool(t.get('BondOrdering')) == bool(o.get('BondOrdering')) else 'changed'}; "
                     f"runs {faces(o)} -> {faces(t)}")
    return lines


# --------------------------------------------------------------------------- phase 2: schemes


def _text(t) -> str:
    return "".join(x.text or "" for x in t.iter("s"))


def _anchors(page) -> dict[str, tuple]:
    """id -> a position that survives ChemDraw's renumbering: a fragment's first node, a <t>'s
    p (a formula fragment ChemDraw made from a caption: its label's p), a <graphic>'s Head3D.
    Stand-in for ids, which ChemDraw renumbers on every re-save."""
    out = {}
    species = {i for st in page.iter("step") for k in ("ReactionStepReactants", "ReactionStepProducts")
               for i in (st.get(k) or "").split()}
    for f in page.findall("fragment"):
        n = f.find("n")
        t = n.find("t") if n is not None else None
        # one labeled node that no step has as a species: a formula ChemDraw made from a caption
        # (K2CO3; H3O+ became hydronium), keyed by its label's p, as our <t>
        caption_like = n is not None and len(f.findall("n")) == 1 and t is not None and f.get("id") not in species
        out[f.get("id")] = ("t", *_floats(t.get("p"))[:2]) if caption_like else ("f", *_floats(n.get("p"))[:2])
    for t in page.findall("t"):
        out[t.get("id")] = ("t", *_floats(t.get("p"))[:2])
    for g in page.iter("graphic"):
        if g.get("SupersededBy"):
            out[g.get("id")] = ("a", *_floats(g.get("BoundingBox"))[:2])
    return out


def _step_sets(page) -> list[tuple]:
    """Each <scheme>'s steps as (kind, rounded position) sets per citation attribute."""
    anchors = _anchors(page)

    def key(i):
        a = anchors.get(i)
        return (a[0], round(a[1], 1), round(a[2], 1)) if a else ("?", i)
    attrs = ("ReactionStepReactants", "ReactionStepProducts", "ReactionStepArrows", "ReactionStepObjectsAboveArrow",
             "ReactionStepObjectsBelowArrow")
    return [frozenset(tuple(tuple(sorted(key(i) for i in (st.get(k) or "").split())) for k in attrs)
                      for st in sch.findall("step")) for sch in page.iter("scheme")]


def scheme_diff(ours_root, theirs_root) -> list[str]:
    """What ChemDraw's re-save did to the scheme objects (module docstring, items 1-3). Ids are
    renumbered on re-save, so steps are compared by what they cite, each object by position."""
    lines, ch = [], Changes()
    op, tp = ours_root.find("page"), theirs_root.find("page")
    ours_steps, their_steps = _step_sets(op), _step_sets(tp)
    same = sorted(map(sorted, ours_steps)) == sorted(map(sorted, their_steps))
    lines.append("  steps and schemes: " + ("the same objects in each step and scheme" if same else
                 f"CHANGED: ours {[len(x) for x in ours_steps]} steps per scheme, re-save {[len(x) for x in their_steps]}"))
    if not same:
        theirs = {st for sch in their_steps for st in sch}
        for sch in ours_steps:
            for st in sorted(sch, key=repr):
                if st not in theirs:
                    lines.append(f"  step not in the re-save: {st}")
    for tag, key in (("arrow", "Head3D"), ("graphic", "BoundingBox")):
        for el in op.iter(tag):
            if el.get("GraphicType") == "Oval":
                continue  # ChemDraw rewrites an oval's BoundingBox: symbol_diff pairs them by Center3D
            t = next((x for x in tp.iter(tag) if x.get(key) and max(
                abs(u - v) for u, v in zip(_floats(x.get(key)), _floats(el.get(key)))) < PAIR_TOL), None)
            if t is None:
                ch.counts[(tag, f"<{tag}>")]["removed"] += 1
                ch.examples.setdefault((tag, f"<{tag}>"), f"ours at {el.get(key)}")
                continue
            ch.compare(tag, el, t, skip=("id", "Z", "SupersededBy"))
    their_anchors = _anchors(tp)
    for el in op.findall("t"):
        p = _floats(el.get("p"))
        tid = next((i for i, a in their_anchors.items() if a[0] == "t" and max(abs(a[1] - p[0]), abs(a[2] - p[1])) < 0.02),
                   None)
        t = next((x for x in tp.iter() if x.get("id") == tid), None) if tid else None
        if t is None:
            ch.counts[("caption", "<t>")]["removed"] += 1
            ch.examples.setdefault(("caption", "<t>"), f"ours {_text(el)!r}")
            continue
        if t.tag == "fragment":  # ChemDraw read the caption as a formula (K2CO3)
            ch.counts[("caption", "became a formula fragment")]["changed"] += 1
            ch.examples.setdefault(("caption", "became a formula fragment"), f"ours {_text(el)!r}")
            continue
        ch.compare("caption", el, t, skip=("id", "Z"))
        os_, ts_ = el.findall("s"), t.findall("s")
        if [(x.text, x.get("face"), x.get("font")) for x in os_] != [(x.text, x.get("face"), x.get("font")) for x in ts_]:
            ch.counts[("caption s", "runs")]["changed"] += 1
            ch.examples.setdefault(("caption s", "runs"),
                                   f"ours {[(x.text, x.get('face')) for x in os_]} -> {[(x.text, x.get('face')) for x in ts_]}")
    return lines + ch.report()


def caption_ink_diff(ref: str, resaved: Path) -> list[str]:
    """Caption glyphs in the re-saved SVG against the original reference's (item 4)."""
    a, b = mr.load(ref), mr.load(ref, resaved)
    out = []
    worst = 0.0
    for cap in a.captions:
        ga = mr._caption_glyphs(a, cap)
        if not ga:
            continue
        p = (cap["p"][0] - a.offset[0], cap["p"][1] - a.offset[1])
        cb = min(b.captions, key=lambda c: length(sub((c["p"][0] - b.offset[0], c["p"][1] - b.offset[1]), p)))
        gb = mr._caption_glyphs(b, cb)
        if len(ga) != len(gb):
            out.append(f"  {cap['text']!r}: {len(ga)} glyphs, re-save {len(gb)}")
            continue
        shift = max(length(sub((x.x - a.offset[0], x.base - a.offset[1]), (y.x - b.offset[0], y.base - b.offset[1])))
                    for x, y in zip(sorted(ga, key=lambda g: (round(g.base), g.x)), sorted(gb, key=lambda g: (round(g.base), g.x))))
        sizes = sorted({round(g.size, 2) for g in ga}), sorted({round(g.size, 2) for g in gb})
        worst = max(worst, shift)
        la, lb = mr.text_lines(ga), mr.text_lines(gb)
        pitch = ""
        if len(la) > 1:
            pa = [round(y["base"] - x["base"], 3) for x, y in zip(la, la[1:])]
            pb = [round(y["base"] - x["base"], 3) for x, y in zip(lb, lb[1:])]
            pitch = f", line pitch {pa} -> {pb}"
        if shift > NUM_TOL or pitch or sizes[0] != sizes[1]:
            out.append(f"  {cap['text']!r}: largest glyph shift {shift:.3f}{pitch}"
                       + (f", sizes {sizes[0]} -> {sizes[1]}" if sizes[0] != sizes[1] else ""))
    return out + [f"  largest caption glyph shift {worst:.3f}"]


# --------------------------------------------------------------------------- phase 3: mechanisms

DOTS = ("LonePair", "Electron")


def _curves(root) -> list:
    return list(root.iter("curve"))


def _dot_boxes(root) -> list[tuple]:
    """(SymbolType, node p, BoundingBox) per dot symbol; nodes by position (ids are renumbered)."""
    nodes = {n.get("id"): _p(n) for n in root.iter("n")}
    return [(g.get("SymbolType"), nodes.get(g.find("represent").get("object")) if g.find("represent") is not None else None,
             _floats(g.get("BoundingBox"))) for g in root.iter("graphic") if g.get("SymbolType") in DOTS]


def mech_diff(ours_root, theirs_root) -> list[str]:
    """Items 5 and 6: curves paired by first anchor, dot symbols by atom and first point."""
    lines, ch = [], Changes()
    tc = _curves(theirs_root)
    oc = _curves(ours_root)
    lines.append(f"  curves: {len(oc)} ours, {len(tc)} re-saved")
    for c in oc:
        p = _floats(c.get("CurvePoints"))
        t = next((x for x in tc if max(abs(u - v) for u, v in zip(_floats(x.get("CurvePoints"))[2:4], p[2:4])) < PAIR_TOL),
                 None)
        if t is None:
            ch.counts[("curve", "<curve>")]["removed"] += 1
            ch.examples.setdefault(("curve", "<curve>"), f"ours from {p[2:4]}")
            continue
        ch.compare("curve", c, t, skip=("id", "Z"))
    od, td = _dot_boxes(ours_root), _dot_boxes(theirs_root)
    lines.append(f"  dot symbols: {len(od)} ours, {len(td)} re-saved")
    for kind, node, box in od:
        m = [b for k, n, b in td if k == kind and n and node and length(sub(n, node)) < PAIR_TOL
             and max(abs(u - v) for u, v in zip(b[:2], box[:2])) < PAIR_TOL]
        if not m:
            ch.counts[(kind, "moved or removed")]["changed"] += 1
            ch.examples.setdefault((kind, "moved or removed"), f"ours {box} on the atom at {node}")
            continue
        d = max(abs(u - v) for u, v in zip(m[0], box))
        if d > NUM_TOL:
            ch.counts[(kind, "BoundingBox")]["changed"] += 1
            ch.delta[(kind, "BoundingBox")] = max(ch.delta[(kind, "BoundingBox")], d)
            ch.examples.setdefault((kind, "BoundingBox"), f"ours {box} -> ChemDraw {m[0]}")
    reps = collections.Counter(r.get("attribute") for g in theirs_root.iter("graphic") if g.get("SymbolType") in DOTS
                               for r in g.findall("represent"))
    lines.append(f"  re-saved dot <represent> attributes: {dict(reps)}")
    return lines + ch.report()


def _head_record(tip, p_end, tangent, pts) -> dict:
    n = (-tangent[1], tangent[0])
    loc = [(dot(sub(q, tip), tangent), dot(sub(q, tip), n)) for q in pts]
    left, right = max(v for _, v in loc), -min(v for _, v in loc)
    return {"tip": tip, "end": p_end, "side": "-" if abs(left - right) < 0.05 else "left" if left > right else "right",
            "local": sorted((round(u, 2), round(v, 2)) for u, v in loc)}


def _drawn_heads(doc) -> list[dict]:
    """ChemDraw's drawn curves (measure_refs), CDXML frame: stroke end, tip, barb side, head shape."""
    out = []
    off = doc.offset
    for c in mr.measure(doc)["curved_arrows"]:
        if "head" not in c:
            continue
        end = c["svg_path_pts"][3]
        tip = add(end, c["head"]["tip_minus_stroke_end"])
        tangent = unit(sub(tip, end)) if c["head"]["n_vertices"] == 4 else None
        h = c["head"]
        side = "-" if abs(h["extent_left"] - h["extent_right"]) < 0.05 else (
            "left" if h["extent_left"] > h["extent_right"] else "right")
        out.append({"tip": sub(tip, off), "end": sub(end, off), "side": side,
                    "local": sorted((round(u, 2), round(v, 2)) for u, v in h["pts_local"]), "tangent": tangent})
    return out


def _our_heads(spec_path: Path, shift=(0.0, 0.0)) -> list[dict]:
    """Our MechArrows in the exported file's frame (to_svg's offset, as spec_cdxml writes it), plus `shift`."""
    spec = load_spec(spec_path)
    lay = build_scheme(spec, spec_path.parent, spec_path.stem)
    off = add(to_svg(lay.root)[1], shift)
    out = []
    for m in lay.curved:
        t = unit(sub(m.p3, m.c2 if length(sub(m.p3, m.c2)) > 1e-6 else m.c1))
        out.append(_head_record(add(m.tip, off), add(m.p3, off), t, [add(q, off) for q in m.head]))
    return out


def mech_ink_diff(name: str, resaved: Path, ours_root, shift=(0.0, 0.0)) -> list[str]:
    """Item 7."""
    b = mr.load(name, resaved)
    drawn = _drawn_heads(b)
    if name in PHASE3_REFS:
        want, what = _drawn_heads(mr.load(name)), "original reference"
    else:
        want, what = _our_heads(mr.REPO / next(s for s in PHASE3_SPECS if Path(s).stem == name), shift), "our layout"
    lines = [f"  {len(want)} heads ({what}), {len(drawn)} drawn in the re-save"]
    worst = collections.defaultdict(float)
    for w in want:
        d = min(drawn, key=lambda x: length(sub(x["end"], w["end"])), default=None)
        if d is None:
            continue
        worst["stroke end"] = max(worst["stroke end"], length(sub(d["end"], w["end"])))
        worst["head tip"] = max(worst["head tip"], length(sub(d["tip"], w["tip"])))
        if d["side"] != w["side"]:
            lines.append(f"  barb side at {tuple(round(v, 2) for v in w['end'])}: {what} {w['side']}, re-save {d['side']}")
        if len(d["local"]) == len(w["local"]):
            worst["head shape (local)"] = max(worst["head shape (local)"], max(
                length(sub(p, q)) for p, q in zip(d["local"], w["local"])))
        else:
            lines.append(f"  head at {tuple(round(v, 2) for v in w['end'])}: {len(w['local'])} vertices, re-save {len(d['local'])}")
    declared = [tuple(bb[:2]) for _, _, bb in _dot_boxes(ours_root)]
    declared += [tuple(bb[2:]) for k, _, bb in _dot_boxes(ours_root) if k == "LonePair"]
    circles = [sub(c.center, b.offset) for c in b.shapes if c.kind == "circle"]
    lines.append(f"  dots: {len(declared)} declared, {len(circles)} drawn")
    for c in declared:
        if circles:
            worst["dot center (declared -> drawn)"] = max(worst["dot center (declared -> drawn)"],
                                                          min(length(sub(c, q)) for q in circles))
    return lines + [f"  {k:45} {v:.3f}" for k, v in worst.items()]


# --------------------------------------------------------------------------- ink diff


def _cdxml_xy(doc, p):
    return (round(p[0] - doc.offset[0], 2), round(p[1] - doc.offset[1], 2))


def ink_diff(ref: str) -> list[str]:
    """The re-saved SVG vs the original reference, both drawn by ChemDraw at the same positions."""
    a, b = mr.load(ref), mr.load(ref, resaved_dir("1"))
    ma, mb = mr.measure(a), mr.measure(b)
    pos_b = {_cdxml_xy(b, at.p): at.id for at in b.atoms.values()}
    a_to_b = {}
    for at in a.atoms.values():
        q = _cdxml_xy(a, at.p)
        m = [i for p, i in pos_b.items() if abs(p[0] - q[0]) < PAIR_TOL and abs(p[1] - q[1]) < PAIR_TOL]
        if m:
            a_to_b[at.id] = m[0]
    worst = collections.defaultdict(float)
    lb = {e["atom"]: e for e in mb["labels"]}
    for e in ma["labels"]:
        o = lb.get(a_to_b.get(e["atom"]))
        if o is None or "error" in e or "error" in o:
            continue
        if e["glyph_run"] != o["glyph_run"]:
            worst[f"label text {e['glyph_run']} -> {o['glyph_run']}"] += 1
        for k in ("baseline_minus_atom_y", "anchor_advance_center_x_minus_atom"):
            worst[f"label {k}"] = max(worst[f"label {k}"], abs(e[k] - o[k]))
        ends_a = sorted(x["end_dist_from_atom"] for x in e.get("bonds", []))
        ends_b = sorted(x["end_dist_from_atom"] for x in o.get("bonds", []))
        if len(ends_a) == len(ends_b):
            for x, y in zip(ends_a, ends_b):
                worst["bond end at label"] = max(worst["bond end at label"], abs(x - y))
        else:
            worst["bond ends at label: count differs"] += 1
    ca = [_cdxml_xy(a, c["center"]) for c in ma["charges"]]
    cb = [_cdxml_xy(b, c["center"]) for c in mb["charges"]]
    if len(ca) != len(cb):
        worst[f"charge count {len(ca)} -> {len(cb)}"] += 1
    for c in ca:
        if cb:
            worst["charge center"] = max(worst["charge center"], min(length(sub(c, d)) for d in cb))
    sa, sb = mr.summarize(ma), mr.summarize(mb)
    for k in sa:
        if isinstance(sa[k], (int, float)) and isinstance(sb.get(k), (int, float)) and abs(sa[k] - sb[k]) > 0.01:
            worst[f"summary {k} ({sa[k]} -> {sb[k]})"] = abs(sa[k] - sb[k])
    return [f"  {k:45} {v:.3f}" for k, v in worst.items()] or ["  ink identical"]


def symbol_diff(ours_root, theirs_root) -> list[str]:
    """Phase 4b (module docstring, item 10): the symbols per (SymbolType, bound or free) in ours
    and the re-save, the largest move of a box's first point (paired by type), and the free
    <t> texts (charge digits)."""
    def syms(root):
        out = collections.defaultdict(list)
        for g in root.iter("graphic"):
            if g.get("GraphicType") == "Symbol":
                out[(g.get("SymbolType"), "bound" if g.find("represent") is not None else "free")].append(
                    _floats(g.get("BoundingBox"))[:2])
        return out
    a, b = syms(ours_root), syms(theirs_root)
    lines = []
    for k in sorted(set(a) | set(b)):
        move = max((min(length(sub(p, q)) for q in b[k]) for p in a[k]), default=0.0) if b[k] else float("nan")
        lines.append(f"  {k[0]:12} {k[1]:5} ours {len(a[k]):3}  re-save {len(b[k]):3}  largest move {move:.3f}")

    def texts(root):
        return sorted("".join(x.text or "" for x in t.iter("s")) for t in root.find("page").findall("t"))
    def ovals(root):  # ChemDraw rewrites an oval's BoundingBox and OvalType: pair by Center3D
        return [_floats(g.get("Center3D"))[:2] for g in root.iter("graphic") if g.get("GraphicType") == "Oval"]
    oa, ob = ovals(ours_root), ovals(theirs_root)
    if oa or ob:
        move = max((min(length(sub(p, q)) for q in ob) for p in oa), default=0.0) if ob else float("nan")
        lines.append(f"  {'Oval':12} {'':5} ours {len(oa):3}  re-save {len(ob):3}  largest move {move:.3f}")
    ta, tb = texts(ours_root), texts(theirs_root)
    lines.append(f"  free texts: {'the same' if ta == tb else f'{ta} -> {tb}'}")
    return lines


def _crossings(root) -> dict[frozenset, tuple]:
    """{the two bonds' node-id pairs: front bond's node ids} for every crossing: the CrossingBonds
    ChemDraw records, else (our files: none recorded) every pair of bonds whose axes cross, the front
    one by Z. Keyed by node ids, which a re-save keeps: positions rounded after undoing a translation
    can fall either side of a rounding edge."""
    pos = {n.get("id"): tuple(round(v, 1) for v in _floats(n.get("p"))) for n in root.iter("n") if n.get("p")}
    bonds = {b.get("id"): b for b in root.iter("b") if b.getparent().getparent().tag != "n"}

    def key(b):
        return frozenset((b.get("B"), b.get("E")))
    pairs = {frozenset((b.get("id"), c)) for b in bonds.values() for c in (b.get("CrossingBonds") or "").split()
             if c in bonds}
    if not pairs:
        from chem_svg_cdxml.geometry import segments_cross
        items = list(bonds.values())
        for i, b in enumerate(items):
            for c in items[i + 1:]:
                ends = [pos[b.get("B")], pos[b.get("E")], pos[c.get("B")], pos[c.get("E")]]
                if len(set(ends)) == 4 and segments_cross(*ends):
                    pairs.add(frozenset((b.get("id"), c.get("id"))))
    out = {}
    for p in pairs:
        b, c = (bonds[i] for i in p)
        front = b if int(b.get("Z")) > int(c.get("Z")) else c
        out[frozenset((key(b), key(c)))] = key(front)
    return out


def crossing_diff(ours_root, theirs_root) -> list[str]:
    ours, theirs = _crossings(ours_root), _crossings(theirs_root)
    pos = {n.get("id"): tuple(round(v, 1) for v in _floats(n.get("p"))) for n in ours_root.iter("n") if n.get("p")}

    def at(bond):
        return sorted(pos[i] for i in bond) if bond else None
    lines = [f"  {len(ours)} crossings ours, {len(theirs)} recorded by ChemDraw"]
    for k in sorted(set(ours) | set(theirs), key=lambda k: sorted(at(x) for x in k)):
        o, t = ours.get(k), theirs.get(k)
        if o != t:
            lines.append(f"  crossing {sorted(at(x) for x in k)}: front ours {at(o)}, ChemDraw {at(t)}")
    if len(lines) == 1:
        lines.append("  every crossing has the same front bond")
    return lines


def coord_diff(ours, theirs) -> list[str]:
    """Each bond to a metal: (Display, which end is the metal) per fragment, ours vs the re-save's
    (style-spec.md §22): a wedge or hash must stay narrow at the metal."""
    metals = {"21", "22", "23", "24", "25", "26", "27", "28", "29", "30", "39", "40", "41", "42", "43", "44", "45",
              "46", "47", "48", "72", "73", "74", "75", "76", "77", "78", "79", "80"}

    def marks(root):
        res = []
        for f in root.iter("fragment"):
            el = {n.get("id"): n.get("Element", "6") for n in f.findall("n")}
            for b in f.findall("b"):
                end = "B" if el.get(b.get("B")) in metals else "E" if el.get(b.get("E")) in metals else None
                if end:
                    res.append((b.get("Display") or "plain", end))
        return collections.Counter(res)

    a, b = marks(ours), marks(theirs)
    if a == b:
        return [f"  metal bonds unchanged: {dict(sorted(a.items()))}"]
    return [f"  metal bonds: ours {dict(sorted(a.items()))} -> ChemDraw {dict(sorted(b.items()))}"]


def atrop_diff(ours, theirs) -> list[str]:
    """Per fragment (left to right): the axial stereo ChemDraw perceives (nodes with AS P / M, by position) and the
    marked bonds (Display, Order) in ours and in the re-save (style-spec.md §24)."""
    def frags(root):
        res = []
        for f in root.iter("fragment"):
            if f.getparent().tag != "page":
                continue
            ps = [float(n.get("p").split()[0]) for n in f.findall("n") if n.get("p")]
            AS = sorted((n.get("p"), n.get("AS")) for n in f.iter("n") if n.get("AS") in ("P", "M"))
            marks = collections.Counter((b.get("Display"), b.get("Order", "1")) for b in f.findall("b")
                                        if b.get("Display") in ("Bold", "WedgeBegin", "WedgeEnd"))
            ys = [float(n.get("p").split()[1]) for n in f.findall("n") if n.get("p")]
            res.append(((min(ps), min(ys)) if ps else (0.0, 0.0), AS, dict(sorted(marks.items()))))
        return sorted(res)
    # pair each of ours with the re-save's nearest fragment: ChemDraw adds fragments of its own (a caption it
    # reads as a formula, Tf2O)
    def near(a, pool):
        return min(pool, key=lambda r: (r[0][0] - a[0][0]) ** 2 + (r[0][1] - a[0][1]) ** 2)
    theirs_f = frags(theirs)
    out = []
    for k, a in enumerate(frags(ours)):
        a, b = a[1:], near(a, theirs_f)[1:]
        out.append(f"  fragment {k + 1}: ChemDraw AS {[x[1] for x in b[0]] or 'none'}; marks "
                   + ("unchanged " + str(a[1]) if a[1] == b[1] else f"ours {a[1]} -> ChemDraw {b[1]}"))
    return out


def haptic_diff(ours, theirs) -> list[str]:
    """Oval <graphic>s, MultiAttachment nodes (position, Attachments by index) with their bonds' Z rank
    among the fragment's bonds, Bold / Wedge ring bonds, Order 1.5 bonds and headless arc <arrow>s: what
    ChemDraw's re-save changed (style-spec.md §21)."""
    out = []
    keys = ("GraphicType", "OvalType", "Center3D", "MajorAxisEnd3D", "MinorAxisEnd3D")

    def ovals(root):
        return [tuple(g.get(k) for k in keys) for g in root.iter("graphic") if g.get("GraphicType") == "Oval"]

    def multi(root):
        res = []
        for f in root.iter("fragment"):
            order = {n.get("id"): k for k, n in enumerate(f.findall("n"))}
            zs = sorted(int(b.get("Z")) for b in f.findall("b") if b.get("Z"))  # a nickname's inner bonds have none
            for n in f.findall("n"):
                if n.get("NodeType") == "MultiAttachment":
                    b = next((b for b in f.findall("b") if n.get("id") in (b.get("B"), b.get("E"))), None)
                    rank = zs.index(int(b.get("Z"))) if b is not None and b.get("Z") else None
                    res.append((n.get("p"), [order.get(i) for i in n.get("Attachments", "").split()], rank))
        return res

    def bonds(root):
        return collections.Counter((b.get("Order"), b.get("Display")) for b in root.iter("b")
                                   if b.get("Order") == "1.5" or b.get("Display") in ("Bold", "WedgeBegin", "WedgeEnd"))

    def arcs(root):
        return [(a.get("Center3D"), a.get("AngularSize"), a.get("Tail3D"), a.get("Head3D")) for a in root.iter("arrow")
                if a.get("ArrowheadHead") is None and a.get("ArrowheadTail") is None and a.get("AngularSize")]
    for name, f in (("ovals", ovals), ("MultiAttachment nodes (p, attachments, bond Z rank)", multi),
                    ("ring bonds (Order, Display)", bonds), ("headless arcs", arcs)):
        a, b = f(ours), f(theirs)
        if a != b:
            out.append(f"  {name}: {a} -> {b}")
    return out


def ts_diff(ours, theirs) -> list[str]:
    """Partial and hydrogen bonds (Display, Display2, Order; in order), the free δ and ‡ texts, the bracket
    objects (polymer_diff): what ChemDraw's re-save changed (style-spec.md §19.2)."""
    out = []

    def ts_bonds(root):
        return [(b.getparent().tag, b.get("Order"), b.get("Display"), b.get("Display2")) for b in root.iter("b")
                if "Dash" in (b.get("Display"), b.get("Display2"))]

    def texts(root):
        return [("".join(s.text or "" for s in t.iter("s")), t.get("p"), [s.get("size") for s in t.iter("s")])
                for t in root.iter("t") if t.getparent().tag == "page"
                and "".join(s.text or "" for s in t.iter("s"))[:1] in ("δ", "\u2021")]
    a, b = ts_bonds(ours), ts_bonds(theirs)
    if a != b:
        out.append(f"  partial / hydrogen bonds: {a} -> {b}")
    a, b = texts(ours), texts(theirs)
    if a != b:
        out.append(f"  δ / ‡ texts: {a} -> {b}")
    return out + polymer_diff(ours, theirs)


def polymer_diff(ours, theirs) -> list[str]:
    """Bracket <graphic>s (in order) with their objecttags, <bracketedgroup>s with their attachments,
    and wavy ExternalConnectionPoint nodes: what ChemDraw's re-save changed (style-spec.md §17)."""
    out = []

    def brackets(root):
        return [g for g in root.iter("graphic") if g.get("GraphicType") == "Bracket"]

    def tags(g):
        return {t.get("Name"): ({k: v for k, v in t.attrib.items() if k != "id"},
                                {k: v for k, v in t.find("t").attrib.items()} if t.find("t") is not None else {},
                                [(s.text, s.get("font"), s.get("face"), s.get("size")) for s in t.iter("s")])
                for t in g.findall("objecttag")}
    a, b = brackets(ours), brackets(theirs)
    if len(a) != len(b):
        out.append(f"  bracket graphics: {len(a)} -> {len(b)}")
    for k, (g, h) in enumerate(zip(a, b)):
        for key in sorted(set(g.keys()) | set(h.keys()) - {"id", "Z"}):
            if key not in ("id", "Z") and g.get(key) != h.get(key):
                out.append(f"  bracket {k}: {key} {g.get(key)} -> {h.get(key)}")
        if tags(g) != tags(h):
            out.append(f"  bracket {k}: objecttags {tags(g)} -> {tags(h)}")
    ga, gb = list(ours.iter("bracketedgroup")), list(theirs.iter("bracketedgroup"))
    if len(ga) != len(gb):
        out.append(f"  bracketedgroups: {len(ga)} -> {len(gb)}")
    for k, (g, h) in enumerate(zip(ga, gb)):
        for key in ("BracketUsage", "RepeatCount"):
            if g.get(key) != h.get(key):
                out.append(f"  bracketedgroup {k}: {key} {g.get(key)} -> {h.get(key)}")
        na, nb = len(g.get("BracketedObjectIDs", "").split()), len(h.get("BracketedObjectIDs", "").split())
        if na != nb:
            out.append(f"  bracketedgroup {k}: {na} -> {nb} enclosed objects")
        da, db = g.getparent().tag == "bracketedgroup", h.getparent().tag == "bracketedgroup"
        if da != db:
            out.append(f"  bracketedgroup {k}: nested {da} -> {db}")
        if da and db and list(g.getparent()).index(g) != list(h.getparent()).index(h):
            out.append(f"  bracketedgroup {k}: place in its parent {list(g.getparent()).index(g)} -> "
                       f"{list(h.getparent()).index(h)}")
        if len(g.findall("bracketattachment")) != len(h.findall("bracketattachment")):
            out.append(f"  bracketedgroup {k}: attachments {len(g.findall('bracketattachment'))} -> "
                       f"{len(h.findall('bracketattachment'))}")
    wa = [(n.get("NodeType"), n.get("ExternalConnectionType")) for n in ours.iter("n") if n.get("ExternalConnectionType")]
    wb = [(n.get("NodeType"), n.get("ExternalConnectionType")) for n in theirs.iter("n") if n.get("ExternalConnectionType")]
    if wa != wb:
        out.append(f"  chain-end nodes: {wa} -> {wb}")
    return out or ["  (no change)"]


def color_diff(ours, theirs) -> list[str]:
    """The colour table (as 0-255 values) and each coloured object's colour, in document order per
    tag: what ChemDraw's re-save changed (style-spec.md §18)."""
    out = []

    def table(root):
        return [tuple(round(float(c.get(ch)) * 255, 2) for ch in "rgb") for c in root.find("colortable")]

    def colored(root):
        return [(el.tag, el.get("SymbolType") or el.get("GraphicType") or "", el.get("color"))
                for el in root.iter("n", "t", "s", "b", "graphic", "curve") if el.get("color") not in (None, "0")]
    if table(ours) != table(theirs):
        out.append(f"  colortable: {table(ours)} -> {table(theirs)}")
    a, b = colored(ours), colored(theirs)
    if a != b:
        out.append(f"  coloured objects: {len(a)} -> {len(b)}")
        for k in sorted(set(a) | set(b), key=str):
            if a.count(k) != b.count(k):
                out.append(f"    {k}: {a.count(k)} -> {b.count(k)}")
    return out or ["  (no change)"]


def script_diff(ours_root, theirs_root) -> list[str]:
    """Every sub- (face bit 32) and superscript (64) run: (text before, run, face) in
    ours and ChemDraw's, in document order; a run whose face or neighbour changed is reported."""
    def runs(root) -> list[tuple[str, str, int]]:
        out = []
        for t in root.iter("t"):
            ss = t.findall("s")
            for k, el in enumerate(ss):
                face = int(el.get("face", "0"))
                if face & 96 in (32, 64):  # 96 is the formula face (a label), not a script run
                    out.append((ss[k - 1].text or "" if k else "", el.text or "", face))
        return out
    a, b = runs(ours_root), runs(theirs_root)
    lines = [f"  {len(a)} runs ours, {len(b)} ChemDraw's"]
    for x, y in zip(a, b):
        if x != y:
            lines.append(f"  {x[0]!r}+{x[1]!r} face {x[2]} -> {y[0]!r}+{y[1]!r} face {y[2]}")
    for x in a[len(b):]:
        lines.append(f"  {x[0]!r}+{x[1]!r} face {x[2]}: gone")
    for y in b[len(a):]:
        lines.append(f"  new: {y[0]!r}+{y[1]!r} face {y[2]}")
    if len(lines) == 1:
        lines.append("  all kept")
    return lines


def diff(phase: str = "1") -> int:
    found = False
    out = out_dir(phase)
    resaved = resaved_dir(phase)
    for path in sorted(out.glob("*.cdxml")):
        saved = resaved / path.name
        if not saved.exists():
            print(f"{path.stem}: no re-save in {resaved.relative_to(mr.REPO)}")
            continue
        found = True
        if phase in PHASES:
            ours, theirs = (etree.parse(str(f), PARSER).getroot() for f in (path, saved))
            shift = canvas_shift(ours, theirs)
            if shift != (0.0, 0.0):
                shift_root(ours, shift)
                print(f"{path.stem}: ours moved by ({shift[0]:+.2f}, {shift[1]:+.2f}) pt since the re-save "
                      "(canvas); compared after that translation")
            print(f"{path.stem}: scheme objects (ours -> ChemDraw's re-save)")
            for line in scheme_diff(ours, theirs):
                print(line)
            print(f"{path.stem}: species attributes")
            for line in attribute_diff(ours, theirs):
                print(line)
            if phase == "4b":
                print(f"{path.stem}: symbols and charge digits")
                for line in symbol_diff(ours, theirs):
                    print(line)
            if phase in ("4a", "4c"):
                print(f"{path.stem}: nicknames")
                for line in nickname_diff(ours, theirs):
                    print(line)
            if phase == "4c":
                print(f"{path.stem}: two-bond and text labels")
                for line in label_kind_diff(ours, theirs):
                    print(line)
            if phase == "9":
                print(f"{path.stem}: colours (ours -> ChemDraw's re-save)")
                for line in color_diff(ours, theirs):
                    print(line)
            if phase in ("7", "20"):
                print(f"{path.stem}: bracket objects (ours -> ChemDraw's re-save)")
                for line in polymer_diff(ours, theirs):
                    print(line)
            if phase == "11":
                print(f"{path.stem}: transition-state bonds, texts and brackets (ours -> ChemDraw's re-save)")
                for line in ts_diff(ours, theirs):
                    print(line)
            if phase == "19":
                print(f"{path.stem}: axial stereo and marks (ours -> ChemDraw's re-save)")
                for line in atrop_diff(ours, theirs):
                    print(line)
            if phase == "16":
                print(f"{path.stem}: sub- and superscript runs (ours -> ChemDraw's re-save)")
                for line in script_diff(ours, theirs):
                    print(line)
            if phase in ("15", "24"):
                print(f"{path.stem}: metal bonds (ours -> ChemDraw's re-save)")
                for line in coord_diff(ours, theirs):
                    print(line)
            if phase in ("14", "24"):
                print(f"{path.stem}: ovals, η bonds and arcs (ours -> ChemDraw's re-save)")
                for line in haptic_diff(ours, theirs):
                    print(line)
            if phase == "13":
                print(f"{path.stem}: curves and dots, colours (ours -> ChemDraw's re-save)")
                for line in mech_diff(ours, theirs) + color_diff(ours, theirs):
                    print(line)
            if phase == "12":
                print(f"{path.stem}: charge symbols, free texts and brackets (ours -> ChemDraw's re-save)")
                for line in symbol_diff(ours, theirs) + polymer_diff(ours, theirs):
                    print(line)
            if phase in ("5", "17", "18"):
                print(f"{path.stem}: crossings (front bond by Z; ours -> ChemDraw's re-save)")
                for line in crossing_diff(ours, theirs):
                    print(line)
            if phase == "3":
                print(f"{path.stem}: curves and dots")
                for line in mech_diff(ours, theirs):
                    print(line)
                if (resaved / f"{path.stem}.svg").exists():
                    print(f"{path.stem}: drawn heads and dots (re-saved SVG)")
                    for line in mech_ink_diff(path.stem, resaved, ours, shift):
                        print(line)
            if path.stem in PHASE2_REFS and (resaved / f"{path.stem}.svg").exists():
                print(f"{path.stem}: caption ink (original reference -> re-save)")
                for line in caption_ink_diff(path.stem, resaved):
                    print(line)
            continue
        print(f"{path.stem}: attributes (ours -> ChemDraw's re-save)")
        ours, theirs = (etree.parse(str(f), PARSER).getroot() for f in (path, saved))
        shift = canvas_shift(ours, theirs)
        if shift != (0.0, 0.0):
            shift_root(ours, shift)
            print(f"  ours moved by ({shift[0]:+.2f}, {shift[1]:+.2f}) pt since the re-save (canvas); compared after that translation")
        for line in attribute_diff(ours, theirs):
            print(line)
        if path.stem in REFS and (resaved / f"{path.stem}.svg").exists():
            print(f"{path.stem}: ink (original reference -> re-save)")
            for line in ink_diff(path.stem):
                print(line)
    return 0 if found else 1


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--diff", action="store_true", help="compare ChemDraw's re-saves with our exports")
    ap.add_argument("--lewis-draft", action="store_true", help="write the Lewis reference draft (phase 4b)")
    ap.add_argument("--phase", choices=("1", "2", "3", "4a", "4b", "4c", "5", "6", "7", "8", "9", "10", "11", "12", "13", "14", "15", "16", "17", "18", "19", "20", "21", "22", "23", "24"), default="1",
                    help="1: M1 species; 2: M2 schemes; 3: M3 mechanisms; 4a: abbreviations, resonance, wrap; "
                         "4c: general abbreviations; "
                         "4b: charges, Lewis; 5: chairs; 6: catalytic cycles; 7: polymers; 8: salts; 9: highlighting; "
                         "10: retrosynthetic and no-reaction arrows; 11: transition states; 12: bracketed ions; "
                         "13-19: see the module docstring; 20: polymers with several segments; "
                         "21: cycle branches and propagation loops")
    args = ap.parse_args(argv)
    if args.lewis_draft:
        for p in lewis_draft():
            print(p.relative_to(mr.REPO))
        return 0
    if args.diff:
        return diff(args.phase)
    for p in write(args.phase):
        print(p.relative_to(mr.REPO))
    resaved = resaved_dir(args.phase).relative_to(mr.REPO)
    print(f"Open each in ChemDraw; save as CDXML and SVG into {resaved}/, same names.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
