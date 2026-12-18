# Extending from a project folder

A project that has the skill linked in (`.claude/skills/chem-svg-cdxml`) can add its own style,
groups, structures and scripts without touching the skill repo (`<repo>`: the symlink's target,
`~/tools/chem-svg-cdxml` in the README's installation). Everything below lives in the
project; the repo's `src/`, `scripts/`, `presets/` and `references/` stay as they are.

## Layout

```
my-project/
  styles/
    mystyle.yaml               # a preset (copied from presets/ or written by new_preset.py)
    cdxml/
      mystyle.xml              # its CDXML header (root attributes, fonts, colors, page)
      mystyle.nicknames.xml    # its nickname templates (may be empty: generated fragments)
  groups.yaml                  # shared abbreviations
  structures/
    taxol_core.mol             # structures drawn in ChemDraw, saved as molfiles
  figures/
    fig1.yaml                  # specs
  scripts/
    make_figures.py            # optional: batch rendering
```

Paths in a spec are relative to the spec's own folder (`../styles/...` from `figures/`).

## Your own style: `preset:` as a path

```yaml
preset: ../styles/mystyle.yaml
```

A value ending in `.yaml` (or `.yml`) is a file; anything else is a name in the repo's `presets/`.
The CDXML export reads the header and nicknames from `cdxml/<stem>.xml` and
`cdxml/<stem>.nicknames.xml` next to the preset file. If a file is missing, the error gives the path
it looked for. The SVG and PNG don't need either file.

Two ways to make one:

- **From ChemDraw** (recommended): the style probe (README, "Adding a style"), written into the project:

  ```bash
  uv run --project <repo> python <repo>/scripts/new_preset.py probe --out probe
  # open probe/style_probe.cdxml in ChemDraw, apply your style, redo signs and dots, save as CDXML + SVG
  uv run --project <repo> python <repo>/scripts/new_preset.py \
      build --name mystyle --probe probe/style_probe.cdxml --out-dir styles
  ```

  This writes `styles/mystyle.yaml`, `styles/cdxml/mystyle.xml` and an empty
  `styles/cdxml/mystyle.nicknames.xml`. The preset records the probe's version; when a later release
  measures more of the style from a newer probe, renders warn, and you re-save the new probe and rebuild
  (README, "Adding a style").
- **By hand**: copy `presets/acs1996.yaml` and `presets/cdxml/acs1996.xml` / `.nicknames.xml`
  (renamed to the new stem) and edit them. Keep the header's `BondLength`, `LineWidth` and label
  settings in step with the preset, or ChemDraw will show other settings than the drawing uses.
  Changing one length does not rescale the others: for a smaller or larger style, use the probe.

## Shared groups: `abbreviations:` from files

```yaml
abbreviations: ../groups.yaml                     # one file
abbreviations: [../groups.yaml, {Xy: {kind: text}}]  # files and inline entries, merged in order
```

Each file has the same shape as the inline block (`references/schema/schemes.md`, Abbreviations):

```yaml
OCy:  {smiles: "*OC1CCCCC1"}
TBDMS: {smiles: "*[Si](C)(C)C(C)(C)C", kind: group, text: "TBDMS"}
dtbpy: {kind: text}
```

Later entries replace earlier ones with the same key, and every entry adds to or replaces the
built-in registry (`src/chem_svg_cdxml/data/abbreviations.yaml`).

## Reusable structures: `molfile:`

```yaml
species:
  core: {molfile: ../structures/taxol_core.mol}
```

Molfiles resolve against the spec's folder first, then the repo. The layout is kept and scaled to
the preset's bond length; wedges and atom aliases naming abbreviations are kept
(`references/schema/species.md`, `molfile`).

## Scripts

A project script runs in the skill's environment:

```bash
uv run --project <repo> python scripts/make_figures.py
```

```python
from pathlib import Path

from chem_svg_cdxml import build_figure, rasterize, to_svg

for spec in sorted(Path("figures").glob("*.yaml")):
    fig = build_figure(spec)                 # validates and lays out the spec
    svg, offset = to_svg(fig.root)
    spec.with_suffix(".svg").write_text(svg)
    spec.with_suffix(".png").write_bytes(rasterize(svg, px_per_pt=4))
    spec.with_suffix(".cdxml").write_text(fig.cdxml(offset))  # CdxmlUnsupported if it can't
```

The public API is what `chem_svg_cdxml` exports (`__all__`): `build_figure`, `Figure` (its `root`
and `cdxml`), `to_svg`, `rasterize` and `load_spec`. These are stable across 1.x: they are removed or
changed incompatibly only in 2.0. Import them from `chem_svg_cdxml`, not from the modules that define
them. Everything else in the package, other modules and names included, is internal and may change in
any release.

`Figure.cdxml` raises `CdxmlUnsupported` for a figure it can't write to CDXML (the SVG is still good).
That class is internal; it subclasses `ValueError`, so a script that should go on without the CDXML
catches `ValueError`. For the electron and geometry checks, run `scripts/validate.py` on the spec first.
