# Changelog

User-visible changes to chem-svg-cdxml. Each release is a `## <version> (<YYYY-MM-DD>)` section;
changes not yet released go under "Unreleased". The release workflow refuses a tag whose version
has no dated section here (`scripts/check_changelog.py`).

## Unreleased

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

## 1.0.0 (unreleased)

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
- **Salts:** "·HCl" and similar after a structure or inside an amine's label (display only).
- **Charges:** plain or circled signs, multiple charges (2+), display texts (+3), oxidation states.
- **Lewis structures** of small acyclic molecules: bonds as lines, shared pairs or assigned
  electrons, with VSEPR shapes.
- **Chairs:** single six-membered rings as chairs, axial/equatorial from the SMILES stereo;
  ChemDraw-style gaps where bonds cross.
- **Schemes (M2):** reaction, equilibrium and multistep arrows, conditions with sub- and
  superscripts, plus signs, bold compound numbers, aligned products, rows wrapped to a width.
- **Mechanisms (M3):** two-electron and fishhook curved arrows, lone pairs, radicals, carbenes and
  nitrenes (singlet or triplet), with electron bookkeeping checked by `validate.py`.
- **Resonance (M4):** structures in brackets joined by ↔ arrows, in multi-row mechanisms.
- **Catalytic cycles (M6):** species around a circle joined by arc arrows, with tails for
  reagents and products, step labels, center text, two-step cycles, any start position and
  several species at one position.
- **Polymers (M7):** repeat units in brackets with a subscript, end groups or bare ends, random
  and block copolymers, wavy chain ends and "n monomer" coefficients.
- **Layout edits:** `flip_about` and `wedge_on` species options; curved-arrow overrides (bow side,
  curvature, shape).

### Output

- Editable SVG with real Helvetica text and named groups; arrowheads as markers, or as separate
  shapes with `--affinity`.
- **CDXML export** of every spec kind (species, schemes, mechanisms, abbreviations, resonance,
  charges and Lewis structures, chairs, cycles, polymers, salts), each checked against ChemDraw
  re-saves.
- PNG previews through resvg, and zoomed crops (`render.py --crops`) for inspection.

### Workflow and installation

- Natural-language workflow (M5): Claude writes a YAML spec, validates it, renders it and reviews
  the image; benchmark prompts in `examples/benchmarks/`.
- Install as a **claude.ai chat skill** (zip on each GitHub release), as a **Claude Code plugin**
  (this repo's marketplace) or linked into a project folder from a clone.
- New styles from one ChemDraw file (`scripts/new_preset.py`); project-local presets,
  abbreviation files and molfiles.
