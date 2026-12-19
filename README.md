# chem-svg-cdxml

A [Claude Code](https://code.claude.com) skill that draws chemical structures, reaction
schemes, arrow-pushing mechanisms, and catalytic cycles in the style of ChemDraw's *ACS Document 1996*
setting (or a larger style for slides) as editable **SVG**, with a **CDXML** copy to open in ChemDraw. (Not affiliated with or
endorsed by the American Chemical Society or by Revvity, which makes ChemDraw; "ACS Document 1996"
is the name of a ChemDraw style, and ChemDraw is a trademark of Revvity.)

Ask in plain language:

> Draw MacMillan's photoredox α-alkylation of octanal with diethyl bromomalonate as two
> interacting catalytic cycles: the imidazolidinone enamine cycle and the Ru(bpy)3 photocycle,
> meshing at the single-electron transfer to the α-amino radical.

and Claude writes a short YAML spec, validates the chemistry and the electron bookkeeping,
renders it, looks at the rendered image, fixes what it sees, and hands back `.svg`, `.cdxml`,
`.yaml` and `.png` files:

![Photoredox α-alkylation of octanal: the enamine cycle and the Ru(bpy)3 photocycle meshing at the SET step, with reagents and products on tails](docs/images/photoredox_cycles.png)

![Radical chain bromination of isobutane: initiation, propagation and termination rows labeled at the left, with fishhook arrows and lone pairs](docs/images/radical_chain.png)

## What it draws

- **Structures** from SMILES: rings, double and triple bonds, wedges and hashes, heteroatom
  labels with H counts and charges. Validation prints each stereocentre's CIP label (R / S, E / Z)
  to check against the compound's name.
- **Abbreviations:** groups (Ph, Bn, Boc, Ts, TBS, …), formulas (OMe, CO₂Me, NO₂, Bpin, …),
  ligands (PPh₃, PCy₃, …; other ligand text such as dppf as a label) and your own definitions.
  Labels reverse when the bond leaves to the right (MeO, MeO₂C). Free anions such as TfO⁻,
  AcO⁻, TsO⁻ and MsO⁻ are one charged label. Generic atoms (X, R, Z) export to ChemDraw as
  generic labels.
- **Salts:** "·HCl" (·2HCl, ·TFA, ·HCl·H₂O) after a structure or inside an amine's label
  (NH₂·HCl, HCl·H₂N). It is display only: the SMILES stays the free base.
- **Chairs:** a cyclohexane, pyranose or piperidine ring drawn as a chair, with axial and
  equatorial groups from the SMILES stereo and the bulkier groups equatorial; where bonds
  cross, the rear one gets a gap, as in ChemDraw. Fused pairs (cis- and trans-decalin) and spiro
  pairs are drawn as two chairs, and a ring can be drawn as a boat.
- **Bridged bicyclic cages:** norbornanes, bicyclo[2.2.2]octanes, [3.2.1] and [3.3.1] cages
  (tropanes, camphor, quinuclidine) drawn in perspective automatically, with the SMILES stereo
  (exo / endo, the enantiomer). Diels–Alder adducts (a ring fused onto the cage) and flat views on request.
- **Atropisomers:** biaryls such as BINOL, BINAP and BINOL phosphoric acids drawn with ChemDraw's perspective
  marks for a given Ra / Sa (or P / M) configuration.

  ![(Ra)-BINOL, (1R)-camphor in perspective, the exo furan–maleic anhydride Diels–Alder adduct, and a 5α steroid A/B ring pair as two chairs, each with a caption](docs/images/stereo.png)
- **Lewis structures** of small acyclic molecules: every atom labeled, all lone pairs drawn,
  and bonds as lines, as shared dot pairs, or as electrons assigned to atoms by formal charge or
  oxidation state. Each center takes its VSEPR shape (linear, trigonal, bent, square planar,
  trigonal bipyramidal, octahedral, pentagonal bipyramidal for IF₇), which you can override per atom.
- **Schemes:** reaction and equilibrium arrows (balanced or favoring one side), retrosynthetic
  (⇒) and no-reaction arrows, with conditions
  above and below (true subscripts and superscripts, italics, bold), multistep arrows, plus signs,
  bold compound numbers with captions under them ("(*R*<sub>a</sub>)", a yield), products aligned to
  their reactants, rows wrapped to a page width, and row labels ("Initiation", "Propagation") at the left.
- **Mechanisms:** two-electron and fishhook curved arrows, lone pairs, radicals, carbenes and
  nitrenes (singlet by default, triplet on request), charges (plain or circled ⊕/⊖, multiple
  charges such as 2+, display texts such as +3), and resonance structures in brackets joined
  by ↔.
- **Transition states** in [ ]‡ with partial (dashed) and hydrogen (dotted) bonds and δ+ / δ−,
  and **bracketed ions** ([NH₄]⁺, [SO₄]²⁻) with the overall charge at the bracket.
- **Haptic complexes:** η²-alkene and η³-allyl metals, and η⁵ / η⁶ rings in perspective (ferrocene,
  half-sandwich piano stools); **aromatic circles** in any aromatic ring on request.
- **Coordination geometry:** square-planar, tetrahedral, trigonal-bipyramidal and octahedral metals (and
  linear, T-shaped) with wedged ligands, cis / trans and Δ / Λ isomers, chelates such as bpy, en and dppe,
  and η² / η³ ligands on a slot (Zeise's salt). Bonds between two labels that would show as a short dash
  (Cu–NH₃, Pd–Cl, Mn–CO) are drawn longer, every bond off the metal alike.

  ![Ferrocene, Zeise's anion, cis-[CoCl2(en)2]+ and Δ-[Ru(bpy)3]2+](docs/images/metals.png)
- **Highlighting:** atoms, bonds and curved arrows in colour (a colour-blind-safe palette by
  default, or any CSS colour or hex value).
- **Catalytic cycles:** species around a circle joined by arc arrows (reaction or equilibrium),
  with reagents and products entering and leaving on tails, step labels and center text.
  Two-step cycles (such as fueled activation and deactivation) work too, the start can sit at any
  clock position, and one position can hold several species joined by "+" (in a row at 12 or
  6 o'clock, a column at 3 or 9). Off-cycle branches (precatalyst activation, resting states,
  deactivation) leave or join the circle on straight arrows, and two or more interacting cycles
  (Sonogashira's Pd and Cu, dual photoredox catalysis) touch where one step is shared. Step labels
  can run to several lines.

  ![Heck reaction as a catalytic cycle, with the Pd(OAc)2 precatalyst activated into the cycle on a branch and Pd(PPh3)3 as an off-cycle resting state](docs/images/heck_cycle.png)
- **Polymers:** repeat units in brackets with a subscript (n, x, 10, n−1), end groups or bare
  chain ends, random copolymers (slashed bond, ratio) and block copolymers (with bracketless
  linking units between blocks, as in a RAFT adduct), repeats nested inside a unit, grafts and
  crosslinked chains (with ChemDraw's round brackets for the inner repeats), wavy chain ends,
  "n monomer" coefficients in schemes, and propagation loops (the small circular arrow on Pn•
  marked + M, *k*<sub>p</sub>); exported to ChemDraw as bracketed groups.

  ![The RAFT main equilibrium: propagating radicals with propagation loops adding methyl acrylate, wavy chain ends, and the intermediate radical](docs/images/raft.png)
- **Four styles:** ACS Document 1996 at 100 %, 80 % and 60 %, and a presentation style for
  slides (thicker lines, 18 pt labels, rows wrapped at 900 pt). Bond lengths, line widths,
  double-bond spacing and label clearance are measured from ChemDraw files.

The SVG has real, editable text (Helvetica) and named groups, so it opens cleanly in a vector editor
(checked in Inkscape) for final touches. Arrowheads are SVG markers, so a head follows its arrow
when you edit the curve. Affinity needs a different encoding: render with `--affinity`, which
writes the heads as separate shapes (Affinity drops markers on import) and names the bold and
italic faces the way Affinity reads them (Inkscape and Chrome can't).

Each render also writes a `.cdxml` that opens in ChemDraw. It is built to look the same there,
which takes priority over ChemDraw's chemical reading of the labels: for example, ChemDraw reads
IPr as iodopropyl and drops a charge written as text (2+, +3). Check formulas and masses before
relying on them.

Validation prints each species' molecular formula, so a SMILES written wrong shows up against the
named compound (an optional `formula:` on a species is checked against it). It checks that every
step's curved arrows turn its reactants into its products exactly;
it does not check that the mechanism is the right one. Review research-level mechanisms yourself.

## Installation

### In claude.ai chat

Works in any chat on claude.ai (web, desktop or mobile app); nothing to install on your computer.

1. Download `chem-svg-cdxml-<version>.zip` from the latest
   [release](https://github.com/scotthartley/chem-svg-cdxml/releases). Don't unzip it.
2. In Settings > Capabilities, turn on "Code execution and file creation" (called "Create and
   edit files" in newer layouts).
3. In Settings > Plugins, choose "Browse plugins", then "Add/Upload plugin", and upload the zip.
4. Start a new chat and ask for a drawing. You get the `.svg`, `.png`, `.cdxml` and `.yaml` as
   downloads.

On a Team or Enterprise plan, an owner may first need to allow network access to package
managers (Organization settings > Capabilities). To update, upload the zip of a newer release.

### As a Claude Code plugin

The quickest way in Claude Code. It needs [Claude Code](https://code.claude.com) and
[uv](https://docs.astral.sh/uv/) (which installs Python 3.12+ and the dependencies, including
RDKit). In Claude Code:

```
/plugin marketplace add scotthartley/chem-svg-cdxml
/plugin install chem-svg-cdxml@chem-svg-cdxml
```

The skill is then available in every project. The first drawing takes a minute or two longer
while uv installs the packages. `/plugin` shows updates when a new version is released.

The plugin is a build of the latest release (the repository's `plugin` branch).

### From a clone, linked into project folders

Use this to follow `main` between releases, or to work on the skill. The usual setup is one copy of the repository shared by any number of project folders, each
of which links to it. The skill is then available to every Claude Code session started in
those folders, and updating the repository updates all of them.

**Requirements:** [Claude Code](https://code.claude.com), [uv](https://docs.astral.sh/uv/)
(it installs Python 3.12+ and the dependencies, including RDKit), git. Developed on macOS; Linux should work with the bundled fallback font.

1. **Clone the repository** once, anywhere you like (here `~/tools`):

   ```bash
   git clone https://github.com/scotthartley/chem-svg-cdxml.git ~/tools/chem-svg-cdxml
   uv sync --project ~/tools/chem-svg-cdxml
   ```

   `uv sync` is optional (the first use does it too), but it gets the download out of the way.

2. **Link it into your project folder** (the folder you start Claude Code in):

   ```bash
   cd ~/path/to/my-project
   mkdir -p .claude/skills
   ln -sfn ~/tools/chem-svg-cdxml .claude/skills/chem-svg-cdxml
   ```

   Use `-sfn`: rerunning a plain `ln -s` on an existing link creates a stray link inside the
   repository. Repeat this step for every project folder that should have the skill.

3. **Start Claude Code** in the project folder and ask for a drawing. The skill loads on its
   own when the request is about structures, schemes or mechanisms; you can also invoke it
   with `/chem-svg-cdxml`.

To update, `git -C ~/tools/chem-svg-cdxml pull`. To stay on a release instead of `main`, check
out its tag (`git -C ~/tools/chem-svg-cdxml checkout v1.1.0`; the tags are listed under
[releases](https://github.com/scotthartley/chem-svg-cdxml/releases)).

Don't link the skill into the repository itself (a link back to the repo makes test
collection loop); development sessions there don't need it.

**Fonts.** On macOS, text is measured with the system Helvetica. Without it, the system Arial
is used (Windows, Linux with the Microsoft core fonts), else the bundled TeX Gyre Heros (a
Helvetica clone, `fonts/`), and Claude tells you which. The SVG asks for Helvetica, then Arial,
so a viewer without Helvetica draws the Arial the layout was measured with.

## Using it

Ask for what you want as you would ask a colleague. Name the style if you want something
other than ACS at full size ("at 80 %", "at 60 %", "in the presentation style"), and give the
conditions you want on the arrows; Claude uses only the conditions you name. Some starting points:

- "Draw the SN2 mechanism for hydroxide reacting with bromomethane, with curved arrows."
- "Draw the radical bromination of isobutane with Br2 and light: initiation and both
  propagation steps, with fishhook arrows."
- "Draw a three-step synthesis scheme: methyl 4-hydroxybenzoate is benzylated with BnBr and
  K2CO3 in acetone, reduced with LiAlH4 in THF, and oxidized with PCC to the aldehyde; number
  the compounds."

Claude saves the files in your project folder. To change a drawing, ask for the change
("flip the benzene ring", "turn the ester side chain over", "put the wedge on the ring bond",
"use the 80 % size", "make it fit 3.25 in"); Claude edits
the `.yaml` spec and re-renders, so keep the `.yaml` next to the `.svg`. The spec format is
documented in [`references/schema/`](references/schema/index.md), one file per feature, if you want to
write or edit specs yourself; `examples/` has a spec for every kind of drawing.

When something goes wrong, Claude appends a note to `issues/inbox.md` in the repository
(local, not tracked by git). If it turns up a bug, please open a GitHub issue with the note.

## Adding a style

The ACS presets (`acs1996`, `acs1996_x0.8`, `acs1996_x0.6`) are measured from full sets of ChemDraw references. Another style needs only
one ChemDraw file; the presentation style (`presentation_x1.0`) was made this way:

```bash
uv run python scripts/new_preset.py probe     # writes build/style_probe/style_probe.cdxml
# In ChemDraw: open it and apply your style's settings to the whole drawing.
# Delete every charge sign, lone pair and radical dot, then add a few fresh ones with ChemDraw's tools
# (applying a style rewrites their sizes). Tidy nothing else. Save as CDXML and as SVG.
uv run python scripts/new_preset.py build --name mystyle --probe path/to/style_probe.cdxml
```

Settings and specimens are measured; placement defaults and drawing rules are carried over from ACS, and abbreviations use generated
fragments. So a generated preset is a close starting point, not the 0.1 pt match the ACS presets meet. The preset's comments say where each
value came from, and the build's report shows how far each is from ACS. It works with Helvetica only so far.
A generated preset covers the specimens the probe had when you saved it, and records the probe's version
(`probe_version`). A release can outdate it in two ways, and every render and validation then prints a
warning:

- it adds something to presets (1.0 added ⇒, no-reaction arrows, dashed and partial bonds and the hydrogen
  bond): the missing values are derived from ACS by the rules `build` uses for unmeasured values, and the
  warning says how many are missing, by section;
- it adds a specimen to the probe that measures a value your preset carried over from ACS: the warning
  names those values.

Drawings that use them may then not match your style. To fix it, re-save the probe:

1. `uv run python scripts/new_preset.py probe` writes the current probe (it prints its version).
2. In ChemDraw, open it and apply your style's settings to the whole drawing, as the first time:
   delete every charge sign, lone pair and radical dot and add fresh ones, tidy nothing else, and save
   as CDXML and SVG. Your old saved probe can't be reused: it lacks the new specimens, and `build`
   refuses it.
3. Run `build` again with the same name and options (`--wrap-width`, `--default-head`, `--number-weight`,
   `--out-dir`), which overwrites the preset. Keep the new saved probe in place of the old one.
See [`docs/style-spec.md`](docs/style-spec.md) §16, which also lists the checks for a new style after the build.

## Your own resources in a project

Anything you reuse across figures can live in the project folder, next to your specs, instead of
in the skill's repository. It is then yours alone, and updating the skill (`git pull`) leaves it
alone:

```
my-project/
  .claude/skills/chem-svg-cdxml   # the link from the installation
  groups.yaml                     # your abbreviations
  structures/core.mol             # structures drawn in ChemDraw, saved as molfiles
  styles/mystyle.yaml             # your own style (CDXML header in styles/cdxml/)
  scripts/make_series.py          # your own scripts
  figures/fig1.yaml               # specs
```

- **Abbreviations:** `abbreviations: ../groups.yaml` in a spec (or a list of files). The
  entries add to the built-in groups, or replace the ones with the same name.
- **Structures:** `molfile: ../structures/core.mol` as a species. The layout and wedges are kept,
  scaled to the preset's bond length.
- **Styles:** `preset: ../styles/mystyle.yaml`. `new_preset.py build --out-dir styles` writes one
  there (see "Adding a style").
- **Scripts:** for example, one that writes and renders a spec for every compound in a series. It
  runs in the skill's environment with `uv run --project ~/tools/chem-svg-cdxml python
  scripts/make_series.py` and uses the skill's public Python calls (`build_figure`, `to_svg`,
  `rasterize`, `Figure.cdxml`).

Paths in a spec are relative to the spec's own folder. You can ask Claude to set these up ("save
these abbreviations for the project", "write a script that draws the whole ester series"). The
details, with a sample script, are in [`references/extending.md`](references/extending.md).

## Compatibility

A spec that works on 1.0 keeps working on every 1.x release. A 1.x release may correct a style
value against a new ChemDraw measurement (so a drawing can move slightly), add keys, and refuse
with an error a combination that used to draw wrongly. It won't rename or remove a key (that
waits for 2.0, and the old key first keeps working with a `deprecated:` warning from the
validator), and it won't change a default that moves a drawing without saying so in
[`CHANGELOG.md`](CHANGELOG.md). A spec may say which format it was written for with `schema: 1`
at the top; a newer version than the skill knows is an error that says to upgrade. The full rule
is in [`references/schema/index.md`](references/schema/index.md).

## Limits

These raise an error rather than draw something wrong. The full table of which feature works
where: [`references/feature-matrix.md`](references/feature-matrix.md).

- `lewis`: a single species only, not in a scheme step, mechanism, resonance or cycle. SMILES
  only; not with `kekule`, `abbreviate`, `show_carbons` or `show_lone_pairs`; `orientation.rotate`
  a multiple of 90. No rings, no more than seven electron domains.
- `chair`: not as a resonance contributor. SMILES only; not with `lewis`, `molfile` or
  `orientation`. One ring, or a fused or spiro pair (six with six, or a spiro five); no hydrindanes,
  bridged rings or three fused rings, no sp² ring atoms. `boat` not with `flip`, `axial`, `equatorial`
  or `rings`.
- `bicyclic` (bridged cages, automatic): only [2.2.1], [2.2.2], [3.2.1] and [3.3.1] cages (others, and
  polycycles such as morphine: a molfile); not with `orientation.rotate` or `flip_v`. `flat` only for
  [2.2.1] and [2.2.2], without substituents on the bridge inside the hexagon.
- `polymer`: not in a mechanism (curved arrows: use `chain_ends` on a SMILES species instead) or
  as a resonance contributor. Not with `kekule`, `orientation`, `lewis`, `chair` or `align_to`.
- `long_bonds`: a forced factor (1.25, 1.5) not with `lewis`, `polymer` or `transition_state`.
- `arrow_type: equilibrium`: not in resonance (↔ only).
- `arrow_type: retro`: (likewise `no_reaction` and `no_reaction_hash`) not on a mechanism step (curved
  arrows), in resonance (↔ only) or in a cycle (no arc form).
- `salt`: not with `lewis`, `chair` or `polymer`; `{atom}` needs an uncharged labeled atom whose
  label runs horizontally.
- `transition_state`: a single species or a scheme step only, not in a mechanism (curved arrows),
  resonance or a cycle. SMILES only; not with `molfile`, `polymer`, `lewis`, `chair`,
  `chain_ends`, `salt`, `align_to` or `triplet`.
- `bracket`: not as a resonance contributor (the resonance brackets already enclose it); not with
  `transition_state`, `polymer` or `salt`.
- `haptic`: not in a mechanism (curved arrows) or as a resonance contributor. SMILES only; not with
  `lewis`, `chair`, `polymer`, `transition_state` or `align_to`; each ligand its own SMILES fragment, at
  most two rings per metal.
- `aromatic_circles`: not in a mechanism (curved arrows) or as a resonance contributor. SMILES only; not
  with `lewis`, `chair`, `polymer` or `transition_state`.
- `coordination`: not as a resonance contributor, and with `haptic` not in a mechanism (curved arrows).
  SMILES only; not with `lewis`, `chair`, `polymer`, `transition_state` or `align_to`; chelates on cis
  slots only, at most two donors per ligand, no bridging ligands; an η² / η³ group takes one slot, no
  η⁵ / η⁶ ring; no square pyramidal or seesaw shape yet.
- `axial`: atropisomers, SMILES only; not with `lewis`, `chair`, `polymer`, `transition_state`, `haptic`,
  `aromatic_circles` or `coordination`. Each axis a single bond between two aryl ring atoms whose ortho atoms
  differ (no 2,6-dimethylphenyl), with a six-membered ring edge to mark.
- `loop`: a propagation loop, not on a mechanism step's species (curved arrows) or as a resonance contributor.
- `kekule`: the pairs must give every aromatic ring its double bonds.
- `formula`: not on a species with generic atoms (X, R, `*`) or on a random or block copolymer.
- `flip_about`: not with `lewis`, `chair` or `polymer`.
- `wedge_on`: not with `lewis`.
- `show_h`: not with `lewis`, `polymer` or `molfile`.
- `label`: a scheme row's label, only on the first step or a `new_row` step, not on a resonance step; a row
  the scheme wraps onto has none.
- `cycle`: at least 2 steps.
- `branches`: a cycle's off-cycle chains, not in a mechanism (no curved arrows on a branch step) and no `retro`
  arrow; exactly one end on the circle (one species), and on a meshed species of `cycles:` only with an `angle`.
- `cycles`: interacting cycles, at least 2, without `start_at`; each species on one circle; the meshes join
  every cycle in a chain or tree, one mesh per step.
- Not yet supported: explicit CH₂/CH labels on internal carbons, condensed labels that aren't
  abbreviations (CH₃Cl as text), and drawn isotope mass numbers (an [¹⁸O] label is tracked through a
  mechanism but not drawn).
- Curved-arrow placement is automatic with a few semantic overrides (bow side, approach side, bulge);
  crowded mechanisms can need a nudge in a vector editor.

## Documentation

| File | Contents |
|---|---|
| [`SKILL.md`](SKILL.md) | What Claude reads when it uses the skill |
| [`references/schema/`](references/schema/index.md) | The YAML spec format, one file per feature |
| [`references/workflow.md`](references/workflow.md) | Worked example: from a request to a mechanism |
| [`references/feature-matrix.md`](references/feature-matrix.md) | Which features work together, with an example of each |
| [`references/extending.md`](references/extending.md) | Your own styles, groups, structures and scripts in a project folder |
| [`docs/style-spec.md`](docs/style-spec.md) | The measured style (ChemDraw ACS Document 1996), with the ChemDraw reference behind each number |
| [`docs/design.md`](docs/design.md) | Design brief: architecture, validation, milestones |
| [`CHANGELOG.md`](CHANGELOG.md) | Changes in each release |
| [`CLAUDE.md`](CLAUDE.md) | Rules for development sessions in this repository |

## Development

Open Claude Code in the repository itself to work on the renderer. `CLAUDE.md` holds the
rules (every style number traces to a ChemDraw reference; tests and the regression gallery
run before each commit). Tests: `uv run pytest`. To build the claude.ai chat zip from a clone,
`uv run python scripts/chat_skill.py` (it writes `build/chat_skill/chem-svg-cdxml-<version>.zip`).

The ChemDraw reference exports that the style numbers were measured from (`reference_renders/`)
are not in the public repository; the tests that compare against them skip without them.

## License

MIT (`LICENSE`). The bundled TeX Gyre Heros fonts are under the GUST Font License
(`fonts/GUST-FONT-LICENSE.txt`).
