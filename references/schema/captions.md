# Numbers and captions under species (`numbers`, `captions`)

Text under a species: its bold compound number, then a caption in regular text: a descriptor
("(*R*a)"), a yield, a name, a note that cites another compound.

```yaml
species:
  r_binol: {smiles: "O[c:3]1ccc2ccccc2[c:1]1-[c:2]1[c:4](O)ccc2ccccc12", axial: [{axis: "1-2", config: Ra}]}
  ether:   {smiles: "CO[c:3]1ccc2ccccc2[c:1]1-[c:2]1[c:4](OC)ccc2ccccc12", axial: [{axis: "1-2", config: Ra}]}
numbers: {r_binol: 1}
captions:
  r_binol: "(*R*_a)"                                       # one line
  ether: ["(*R*_a)-dimethyl ether", "from **1** (MeI, K2CO3)"]   # a list: one line each
```

Example: `examples/m1/m1_captions_x1.0.yaml`.

| Key | Type | Meaning |
|---|---|---|
| `numbers.<name>` | int or string | Bold compound number under the species. |
| `captions.<name>` | string \| list of strings | Caption under the species (after its number), one line per item. |

- **Markup:** as conditions text (`schemes.md`, "Conditions text"): `*…*` italic, `**…**` bold (a
  compound number cited in the caption), `_` subscript, digits after a letter subscripted (K2CO3).
  Bold italic is an error. The same `**…**` works in conditions and cycle labels.
- **Placement:** each line centered under the species' ink; the number first, the caption's lines
  below it at the conditions' line pitch. The first lines of a row share one baseline, below the
  row's lowest structure (a species with only a caption puts its first line there).
- **Where:** species side by side (a spec without `steps`: a caption wider than its species widens
  its place in the row), scheme rows, mechanisms, resonance rows, cycles (on the circle, on tails
  and on branches) and interacting cycles.
- **Refused:** a caption on an omitted product (`omit:`, not drawn), an empty line, an unknown
  species.
- A long caption under a scheme species can reach an arrow's conditions: `validate.py` reports the
  overlap; break it into lines.
