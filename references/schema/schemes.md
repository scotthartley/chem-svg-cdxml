# Schemes

One row of species joined by reaction arrows, with conditions over and under each arrow and bold
compound numbers. Curved arrows: `mechanisms.md`. Several rows, resonance: `rows.md`. Every
species key (orientation, molfiles, charges, …): `species.md`.

```yaml
preset: acs1996            # acs1996 (default) | acs1996_x0.8 | acs1996_x0.6 | path/to/own.yaml
species:
  ester:    {smiles: "COC(=O)c1ccc(O)cc1", abbreviate: [OMe], orientation: {rotate: 120}}
  bnbr:     {smiles: "BrCc1ccccc1", orientation: {rotate: 0}}   # drawn and numbered: only when the user asks (else "BnBr" over the arrow)
  ether:    {smiles: "COC(=O)c1ccc(OCc2ccccc2)cc1", abbreviate: [OMe, OBn]}
  alcohol:  {smiles: "OCc1ccc(OCc2ccccc2)cc1", abbreviate: [OBn]}
  benzene:  {smiles: "c1ccccc1", align: false}
steps:
  - {from: [ester, bnbr], to: ether, above: K2CO3, below: "acetone, reflux"}
  - {to: alcohol, above: LiAlH4, below: ["THF, 0 °C", "2 h"]}      # from: the previous `to`
  - {to: benzene, stages: ["*n*-BuLi, THF, −78 °C", "H3O+"]}       # "1. …" above, "2. …" below
numbers: {ester: 1, bnbr: 2, ether: 3, alcohol: "4a"}
align: auto                # or false: every species on its own layout
```

Examples: `examples/m2/m2_sequence_x1.0.yaml`, `examples/m2/m2_equilibrium_x1.0.yaml`.

| Key | Type | Meaning |
|---|---|---|
| `steps[].from` | name or list | Reactants. Required in the first step; later steps default to the previous step's `to`. It starts with the previous step's first drawn product (then any more of its drawn products, in order). Further names are added reactants (`[alcohol, X]` draws "+ X" before the arrow; above the arrow in a mechanism step). A product the next step doesn't take should be omitted (`omit`), not left drawn. |
| `steps[].to` | name or list | Products (a list gets plus signs). |
| `steps[].omit` | list of names | Products of `to` that the electron bookkeeping uses but the drawing leaves out (water lost, the conjugate acid/base of a reagent drawn over the arrow, the acid/base regenerated in the last step). At least one product stays drawn; no `numbers:` on them. See "Omitted products" below. |
| `steps[].above` / `below` | string or list | Conditions, one string per line, centered on the arrow. A line too wide for the row wraps (`rows.md`, Wrapped conditions). |
| `steps[].stages` | list of ≥ 1 strings | Numbered stages, left-justified: the first ⌈n/2⌉ above, the rest below (2 → "1." / "2."; 3 → "1.", "2." / "3."). Exclusive with above/below. |
| `steps[].arrow_type` | `forward` (default) \| `equilibrium` \| `equilibrium_products` \| `equilibrium_reactants` \| `retro` \| `no_reaction` \| `no_reaction_hash` | The step's arrow: → , balanced ⇌, or unbalanced ⇌ with the long shaft pointing to the favored side (products: right; reactants: left). Equilibrium conditions sit above and below the outer shafts, centered on the arrow. Not on resonance steps. Works with `stages` and curved `arrows` (a reversible proton transfer). Retro and no-reaction: below. |
| `arrow_head` | `standard` \| `large` | Head of every reaction, equilibrium and ↔ arrow. Default: the preset's (`large` at ×1.0, `standard` at ×0.8 and ×0.6). `standard` at ×1.0 matches ChemDraw's default head. Curved arrows are unaffected. |
| `steps[].coefficients` | map: reactant → text | Drawn before that reactant, centered on the arrow axis (`{styrene: n}` for *n* styrene → polystyrene; letters italic, digits regular; richtext markup such as `"*n*"` is kept as written). |
| `numbers.<name>` | int or string | Bold compound number under the species, on one shared baseline. |
| `captions.<name>` | string \| list | Text under the species, after its number (`captions.md`). |
| `species.<name>.abbreviate` | list | Collapse these terminal groups to labels (Abbreviations, below). |
| `abbreviations` | map: key → `{smiles, kind, text, reversed, nickname}`, or a path / list of paths and maps | The spec's own abbreviations (below). |
| `species.<name>.align` | bool (default true) | Products take the orientation of the species they come from (Alignment, below). `false` = own layout, auto-oriented. |
| `species.<name>.align_to` | name | Align to this species instead (it must be drawn earlier). |
| `align` | `auto` \| `false` | `false` turns alignment off for the whole scheme. |
| `labels` | map number → symbol | Generic atoms and text labels (below). |

## Abbreviations

`abbreviate:` takes any key of the registry or of the spec's `abbreviations:`:

- **Groups:** Me, Et, *i*-Pr, *t*-Bu, Ph, Bn, Cy, Mes, Ac, Bz, Piv, Boc, Cbz, Fmoc, Ts, Ms, Tf,
  TMS, TES, TBS, TIPS, TBDPS, MOM, MEM, SEM, THP, PMB, …
- **Formulas:** OMe, OEt, OAc, OTf, OTs, OTBS (a group on O can be named either way: `[TBS]` or
  `[OTBS]`), NHBoc, NMe2, N3, NO2, CO2Me, CO2Et, CO2*t*-Bu, CHO, CF3, CN, B(OH)2, Bpin, SnBu3, …
- **Ligands:** PPh3, PMe3, PCy3, P(*t*-Bu)3, P(*o*-tol)3 (keys without the italics: `abbreviate: [P(t-Bu)3]`), bonded to the metal (`<-` included), or
  free: `P(c1ccccc1)(c1ccccc1)c1ccccc1` with `abbreviate: [PPh3]` is one label, PPh₃ (`examples/m1/m1_free_ligands_x1.0.yaml`).

A group whose bond leaves to the right is set right-justified in reversed text (MeO, MeO₂C, TfO,
BocHN, (HO)₂B, Me₃P; one-token names such as Boc, *t*-Bu, N₃ keep their text). A group collapsed on
a heteroatom merges into its label (TBS on O → OTBS, Ts on a ring N → NTs, Bu ×3 on Sn → SnBu₃); a
d-block metal keeps its groups. A free anion is one charged label, right-justified:
`[O-]S(=O)(=O)C(F)(F)F` with `[OTf]` (or `[Tf]`) → TfO⁻, likewise AcO⁻, TsO⁻, MsO⁻; its O stays an
arrow end (`lp(k)`, `atom(k)`). An arrow can't start or end inside an abbreviation.
A group not in the registry is defined in the spec, with its reversed text if the rule can't
guess it: `abbreviations: {MgBr: {smiles: "*[Mg]Br", kind: group, reversed: BrMg}}` (PhMgBr;
on an alkoxide it merges into OMgBr, BrMgO when right-justified).

**Your own** (`abbreviations:`): a map of key → `{smiles, kind, text, reversed, nickname}`, or a
path to a YAML file of the same map (relative to the spec: a project's shared groups), or a list of paths and maps merged in order. A key the registry has is
replaced.

- `smiles` has one `*` (the bond to the rest); none for a text label.
- `kind`: `group` (merges into a heteroatom's label: O + Xyz → OXyz), `formula` (default with
  smiles) or `text` (default without).
- `text`: richtext markup (`*t*-Bu`, `L_*n*`). `reversed`: the right-justified text, where the
  token rule gets it wrong (required when a part of the key is neither a group nor an element).
- `nickname: true` writes it to the CDXML as a ChemDraw Nickname.

Example: `examples/m1/m1_abbrev2_x1.0.yaml`. Condensed labels that are not abbreviations or
compositions of them (CH₃Cl as text) are not drawn: define them here.

## Generic atoms and text labels (`labels`)

`labels: {9: X}` draws the atom with map 9 as X (or R, Nu, R′ written `R'`) in every species. Write
a real element with the same bonds, H count and electrons as its stand-in in the SMILES (`[Cl:9]`
for a radical X·, `[H:6][Cl:9]` for HX); the electron bookkeeping uses the stand-in. Each map
number must be on some atom. A registry **text** label (L, Ln → Lₙ, dppf, XPhos, IPr, Ar; or one
the spec defines without SMILES) on an atom without H is drawn as an abbreviation with no
chemistry: `[*:1][Pd]...` with `labels: {1: dppf}`. A charge on a whole text label goes after it
with `^`: `Ru(bpy)3^2+`.

## Alignment

A product takes the orientation of the species it is drawn from (of several sources, the one it
shares the largest unchanged part with), matched by atom maps (≥ 2 common maps), else by the
largest common substructure. Shared atoms keep the reference's coordinates where that doesn't
bend an sp atom, stretch a bond or crowd a chain; otherwise the product gets its own layout,
turned the way its shared atoms point in the reference. So orient only the first species of each
sequence (and separate reactants). An aligned species can't also set `orientation`: set
`align: false` to orient it yourself. Molfile species keep their layout unless `align_to` is set.

## Retrosynthesis and failed reactions

`arrow_type: retro` draws ⇒: write the step from the target to its precursors
(`{from: target, to: [synthon_a, synthon_b], arrow_type: retro}`); its conditions (a disconnection
label, "FGI") sit above and below, clear of the chevron. `no_reaction` draws → crossed out (×),
`no_reaction_hash` → with two slashes (//); their conditions keep clear of the mark. A no-reaction
step's `to` is the product that does not form, drawn after the crossed arrow; leave it out of
`numbers:`. Not with curved `arrows`, and not in a cycle. Example: `examples/m2/m2_retro_x1.0.yaml`.

## Omitted products

Write a loss on the arrow yourself if it matters (`above: "−H2O"`; `below: "−AcO−"` under a →
arrow with a reagent drawn above it), never below an equilibrium arrow, where it reads as the
reverse direction (the validator notes it). The conjugate of an `over` reagent needs no text:
reagents over the arrow aren't balanced. A later step that names an omitted product adds it as a
reactant (drawn there for the first time). A species named again is drawn again as a copy
(`rows.md`, repeated names).

## Conditions text

| Input | Drawn |
|---|---|
| `K2CO3`, `Pd(PPh3)4`, `CH2Cl2`, `C12H25` | digits after a letter or `)` are subscripts |
| `H3O+`, `Cl−` (U+2212) | a trailing `+` / `−` after a formula is a superscript; a `-` or `–` there (`Br-`, `Br–`) is an error: type `−` (or `'Br\-'` for a dash) |
| `*n*-BuLi`, `from **3**` | `*…*` is italic, `**…**` bold (not both at once) |
| `hν`, `hν, ISC` (ν is Greek nu, U+03BD) | light is always italic, with no markup (`'\hν'` keeps it upright) |
| `'SN\2'`, `'\*'` (YAML single quotes), `"\\*Ru(bpy)3^2+"` (double quotes) | `\` escapes the next character (set plain): a leading `*` that isn't italics |
| `*k*_p`, `L_*n*`, `*k*_{act}`, `Ru(bpy)3^2+`, `Fe^3+` | `_` makes the next character a subscript, `_{…}` everything up to the `}`; `^` makes the digits and sign after it a superscript (a charge on a whole label) |
| `0 °C`, `−78 °C`, `(4:1)`, `1,4-dioxane`, `12 h`, `n-BuLi` | unchanged (ASCII `-` is a hyphen) |

## Layout (automatic)

Structures sit on the arrow axis by their ring centers when every structure in the row has a
ring, else by their ink centers (also a structure whose rings are stacked across its middle).
Arrows grow to fit their widest line; numbers share a baseline. `validate.py` checks the schema,
the chemistry and overlaps.
