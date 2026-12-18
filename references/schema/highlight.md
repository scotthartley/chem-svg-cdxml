# Highlighting (`highlight`)

Colour atoms, bonds and curved arrows. Display only.

```yaml
highlight:                                   # spec-wide: wherever these maps are (every species)
  - {atoms: [1], color: blue}
  - {bonds: ["1-4"], color: blue}            # the new bond, in each product that has it
species:
  acetone:
    smiles: "[CH3:3][C:4](=[O:5])[CH3:6]"
    highlight: {bonds: ["4-5"]}              # this species only; default colour vermillion
  acid:
    smiles: "[O-:1][C:2](=O)C[OH:3]"
    highlight:                               # several colours: a list of groups
      - {atoms: [1, 2], color: blue}
      - {atoms: [3], color: "#CC79A7"}       # hex: quote it (# starts a YAML comment)
steps:
  - from: [cyanide, acetone]
    to: alkoxide
    arrows:
      - {from: "lp(1)", to: "between(1,4)", color: blue}      # a coloured curved arrow
```

Examples: `examples/m1/m1_highlight_x1.0.yaml`, `examples/m1/m1_highlight_labels_x1.0.yaml`,
`examples/m3/m3_highlight_x1.0.yaml`.

- `color`: a palette name, `black`, `orange`, `sky_blue`, `bluish_green`, `yellow`, `blue`,
  `vermillion`, `reddish_purple` (Okabe–Ito, distinct under colour-blindness; prefer these), any CSS
  colour name (`red`, `forestgreen`), or `'#RRGGBB'`. Default `vermillion`. Where both have a name
  (`blue`, `orange`, `yellow`) the palette's colour is used; write `'#0000FF'` for CSS blue. `black`
  is uncoloured: a species' own `{atoms: [1], color: black}` takes atom 1 out of a spec-wide
  highlight.
- An atom is coloured whole: its label with its H's (and a salt in it), its H's drawn as atoms when
  unmapped (`show_h`, `[H]`; the bond to one isn't coloured; not on a d-block metal, where an H is a
  hydride ligand: colour it with its own map), its charge sign or `charge_labels` text, its lone
  pairs and radical dots. An unlabelled carbon shows only its charge and dots; colour its bonds to
  show it. An abbreviation is coloured by its own atom's map (the O of OMe); a map inside one is an
  error. A bond is coloured with all its lines (double, wedge, hash).
- Species-level: every map and bond must be drawn in that species (else an error naming the
  species and the key). Spec-level: applied wherever the atoms are; each map and bond must be in at
  least one species. Atom maps are scheme-wide, so the spec-level form follows atoms through a
  mechanism. There is no step-level form: a species drawn in two steps is one drawing. A species'
  own colour wins over the spec's; one atom or bond given two colours at the same level is an error.
- `steps[].arrows[].color` (and in resonance lists): the curved arrow's stroke and head.
- Works with every feature and context: abbreviations, Lewis structures (an atom's dots, a bond's
  shared pair), chairs, polymers, resonance, cycles. Reaction arrows, conditions, numbers and
  brackets stay black. The CDXML carries the colours on the charges, dots and H's too.
